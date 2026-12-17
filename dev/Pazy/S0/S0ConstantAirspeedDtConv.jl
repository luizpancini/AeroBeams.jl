using AeroBeams, Random

# Root pitch angle [rad]
θ = deg2rad(5)

# Nominal (constant) airspeed [m/s]
Unom = 45

# Final time [s]
tf = 30

# Time steps to evaluate [s]
ΔtRange = [2.5e-5, 5e-5, 1e-4, 2.5e-4]

# Airspeed profile: constant at Unom, with a small random noise to induce flutter. The noise is generated on the finest time grid, so that all time steps are subjected to the same airspeed history
ΔtRef = minimum(ΔtRange)
σn = 1e-3 * Unom
rng = Xoshiro(1234)
smoothingWindow = 2*round(Int, 0.25/ΔtRef)  # 0.5 s moving average window (even number of samples)
noiseRaw = σn .* randn(rng, round(Int, tf/ΔtRef) + 1)
noise = moving_average(noiseRaw, smoothingWindow)
U = t -> Unom + noise[clamp(round(Int, t/ΔtRef) + 1, 1, length(noise))]

# Time integration method for the dynamic solver
integrationMethod = GeneralizedAlpha(ρ∞=0.8)

# Mesh: :nominal or :refined
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Structural damping coefficients for the wing and wingtip rod
μWing = 0e-6
μRod = 0e-5

# Aerodynamic solver
aeroSolver = Indicial()

# Geometric properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(mesh=mesh)

# Set system solver options for dynamic problem
systemSolver = aeroSolver isa DynamicStallSolver ?
               create_NewtonRaphson(absTol=1e-7,displayStatus=false,parallel=true) :
               create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x3SG = 2.25e-3/2     # x3-position: on top

# Strain gauge used in the comparisons, and the element whose midpoint (where strains are computed) is closest to it: g7 (element 4, 24.3% of the semispan) for the :nominal mesh, g2 (element 3, 8.7%) for the :refined mesh
SGelem,SGpos = mesh == :refined ? (3,"Near root") : (4,"1/4-span")

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Case ID
idString = string("Theta", round(rad2deg(θ),digits=1), "_U", Unom, "_", aeroSolver.name, "_" , String(mesh), "_mesh")

# Set paths
relPath = "/dev/Pazy/S0/outputs/S0ConstantAirspeedDtConv"
absPath = string(pwd(),relPath)
mkpath(absPath)

## --- Solve dynamic problems ---
# Solve the dynamic problem for a given time step, keeping only the results of interest
function solve_dynamic_case(Δt)
    # Frequency of probed time steps, so that the solution is stored at approximately the same time interval
    probesFrequency = clamp(round(Int,2e-4/Δt), 1, 5)
    # Quantities saved at each probed time step
    probes = (
        tipAoA = elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
        tipOOP = elements -> -elements[nElem].state.nodal.u2[1],
        ϵ11SG = elements -> elements[SGelem].state.midpoint.γ[1],
        κ2SG = elements -> elements[SGelem].state.midpoint.κ[2],
        κ3SG = elements -> elements[SGelem].state.midpoint.κ[3],
    )
    # Model
    dynModel,_ = create_Pazy(aeroSolver=aeroSolver,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,pitchAngle=θ,airspeed=U,tipLossFunctionIsAirspeedDependent=true,μWing=μWing,μRod=μRod)
    # Create and solve steady problem for initial airspeed
    steadyProblem = create_SteadyProblem(model=dynModel)
    solve!(steadyProblem)
    # Create and solve dynamic problem
    dynamicProblem = create_DynamicProblem(model=dynModel,integrationMethod=integrationMethod,finalTime=tf,Δt=Δt,systemSolver=systemSolver,x0=steadyProblem.systemArrays.x,trackingTimeSteps=false,probes=probes,probesFrequency=probesFrequency)
    solve!(dynamicProblem)
    # Unpack the solution
    sol = dynamicProblem.solutionHistory
    t = sol.tProbes
    tipAoA = sol.probes[:tipAoA]
    tipOOP = sol.probes[:tipOOP]
    ϵ11SG = sol.probes[:ϵ11SG]
    κ2SG = sol.probes[:κ2SG]
    κ3SG = sol.probes[:κ3SG]
    eps_SGLE = ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_LE
    # Last time before the solution becomes NaN (or final time)
    tValid = isnothing(findfirst(isnan, tipAoA)) ? tf : t[findfirst(isnan, tipAoA)] - 1
    return (Δt=Δt, t=t, tipOOP=tipOOP, tipAoA=tipAoA, eps_SGLE=eps_SGLE, tValid=tValid)
end

println("Solving dynamic problems")
cases = Vector{NamedTuple}(undef, length(ΔtRange))
for (k,Δt) in enumerate(ΔtRange)
    println("Solving Δt = $(Δt) s")
    cases[k] = solve_dynamic_case(Δt)
end

## --- Plots ---
# Plot configurations
saveFigs = true
colors = cgrad(:rainbow, length(ΔtRange), categorical=true)
labels = [string("Δt = ", Δt, " s") for Δt in ΔtRange]
ts = 10
fs = 16
lfs = 8
lw = 2
alpha = 0.5
fftOverlap = 0.5
psdWindowDuration = 2^14*2e-4  # [s] PSD window duration, the same for all time steps
gr()

# Time interval for the PSDs [s], common to all time steps (must be within [0,tf])
tPSDStart = 12
tPSDEnd = minimum(c.tValid for c in cases)
@assert 0 <= tPSDStart < tPSDEnd <= tf "Invalid PSD time interval"

# Welch PSD (dB) of a signal over the PSD time interval
function psd_case(c,y)
    iPSD = findall(ti -> tPSDStart <= ti <= tPSDEnd, c.t)
    # Window length in samples: power of two (required by the spectrogram) closest to the desired duration
    window = 2^round(Int, log2(psdWindowDuration/(c.t[2]-c.t[1])))
    @assert length(iPSD) >= window "PSD time interval is too short for the chosen window"
    yPSD = y[iPSD] .- sum(y[iPSD])/length(iPSD)
    f,_,S = spectrogram(c.t[iPSD], yPSD; window=window, overlap=fftOverlap, average=true, db=true)
    return f, vec(S)
end

# Quantities of interest: file tag, signal, time-series label and PSD label
quantities = [
    (tag="tipOOP", signal=c->c.tipOOP./L*100, ylabel="Tip OOP disp. [% semispan]", psdLabel="Tip OOP PSD [dB]"),
    (tag="tipAoA", signal=c->rad2deg.(c.tipAoA), ylabel="Tip angle of attack [deg]", psdLabel="Tip AoA PSD [dB]"),
    (tag="eps_SGLE", signal=c->c.eps_SGLE*1e6, ylabel="LE strains (\$\\mu\\epsilon\$)", psdLabel="LE strains PSD [dB]"),
]

for q in quantities
    plt_ts = plot(xlabel="Time [s]", ylabel=q.ylabel, xlims=[0,tf], tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
    plt_psd = plot(xlabel="Frequency [Hz]", ylabel=q.psdLabel, xlims=[0,100], tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
    for (k,c) in enumerate(cases)
        y = q.signal(c)
        plot!(plt_ts, c.t, y, lw=lw, alpha=alpha, c=colors[k], label=labels[k])
        f,psd = psd_case(c,y)
        fMask = 0 .< f .<= 100
        plot!(plt_psd, f[fMask], psd[fMask], lw=lw, alpha=alpha, c=colors[k], label=labels[k])
        iDominant = argmax(psd[fMask])
        println("Dominant $(q.tag) frequency in [$(tPSDStart), $(tPSDEnd)] s, $(labels[k]): $(round(f[fMask][iDominant],digits=1)) Hz")
    end
    display(plt_ts)
    saveFigs && savefig(plt_ts,string(absPath,"/S0$(rodModel)ConstantAirspeedDt_",idString,"_",q.tag,".pdf"))
    display(plt_psd)
    saveFigs && savefig(plt_psd,string(absPath,"/S0$(rodModel)ConstantAirspeedDt_",idString,"_",q.tag,"_PSD.pdf"))
end

println("Finished S0ConstantAirspeedDtConv.jl")