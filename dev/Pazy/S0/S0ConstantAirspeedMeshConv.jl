using AeroBeams, Random

# Root pitch angle [rad]
θ = deg2rad(5)

# Nominal (constant) airspeed [m/s]
Unom = 45

# Final time [s]
tf = 30

# Fixed time step [s]
Δt = 1e-4

# Airspeed profile: constant at Unom, with a small random noise to induce flutter
σn = 1e-3 * Unom
rng = Xoshiro(1234)
smoothingWindow = 2*round(Int, 0.25/Δt)  # 0.5 s moving average window (even number of samples)
noiseRaw = σn .* randn(rng, round(Int, tf/Δt) + 1)
noise = moving_average(noiseRaw, smoothingWindow)
U = t -> Unom + noise[clamp(round(Int, t/Δt) + 1, 1, length(noise))]

# Time integration method for the dynamic solver
integrationMethod = GeneralizedAlpha(ρ∞=0.8)

# Main wing meshes to evaluate
meshRange = [:nominal, :refined]

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam to evaluate (the inertia rod has no discretization, so a single case is run)
nElementsWingtipRodRange = beamWingtipRod ? [16, 24] : [16]

# Structural damping coefficients for the wing and wingtip rod
μWing = 0e-6
μRod = 0e-5

# Aerodynamic solver
aeroSolver = Indicial()

# Set system solver options for dynamic problem
systemSolver = create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x3SG = 2.25e-3/2     # x3-position: on top

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Case ID, built from the swept mesh and wingtip rod discretization
idString = string("Theta", round(rad2deg(θ),digits=1), "_U", Unom, "_", aeroSolver.name, "_mesh", join(string.(meshRange), "-"), "_nElemRod", join(nElementsWingtipRodRange, "-"))

# Set paths
relPath = "/dev/Pazy/S0/outputs/S0ConstantAirspeedMeshConv"
absPath = string(pwd(),relPath)
mkpath(absPath)

## --- Solve dynamic problems ---
# Solve the dynamic problem for a given mesh and wingtip rod discretization, keeping only the results of interest
function solve_dynamic_case(mesh,nElementsWingtipRod)
    # Geometric properties and element for reference strain gauge
    nElem,L,_,_,_ = geometrical_properties_Pazy(mesh=mesh)
    SGelem = 1
    # Frequency of probed time steps, so that the solution is stored at approximately the same time interval
    probesFrequency = 1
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
    label = beamWingtipRod ? string("mesh = ", mesh, ", rod elements = ", nElementsWingtipRod) : string("mesh = ", mesh)
    println("Finished $(label)")
    return (label=label, L=L, t=t, tipOOP=tipOOP, tipAoA=tipAoA, eps_SGLE=eps_SGLE, tValid=tValid)
end

println("Solving dynamic problems")
cases = [solve_dynamic_case(mesh,nElementsWingtipRod) for mesh in meshRange for nElementsWingtipRod in nElementsWingtipRodRange]

## --- Plots ---
# Plot configurations
saveFigs = true
colors = cgrad(:rainbow, length(cases), categorical=true)
ts = 10
fs = 16
lfs = 8
lw = 2
alpha = 0.5
fftOverlap = 0.5
psdWindowDuration = 2^14*2e-4  # [s] PSD window duration, the same for all cases
gr()

# Time interval for the PSDs [s], common to all cases (must be within [0,tf])
tPSDStart = 15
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
    (tag="tipOOP", signal=c->c.tipOOP./c.L*100, ylabel="Tip OOP disp. [% semispan]", psdLabel=nothing),
    (tag="tipAoA", signal=c->rad2deg.(c.tipAoA), ylabel="Tip angle of attack [deg]", psdLabel=nothing),
    (tag="eps_SGLE", signal=c->c.eps_SGLE*1e6, ylabel="Near root LE strains (\$\\mu\\epsilon\$)", psdLabel="Near root LE strains PSD [dB]"),
]

for q in quantities
    plt_ts = plot(xlabel="Time [s]", ylabel=q.ylabel, xlims=[0,tf], tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
    !isnothing(q.psdLabel) && (plt_psd = plot(xlabel="Frequency [Hz]", ylabel=q.psdLabel, xlims=[0,100], tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs))
    for (k,c) in enumerate(cases)
        y = q.signal(c)
        plot!(plt_ts, c.t, y, lw=lw, alpha=alpha, c=colors[k], label=c.label)
        f,psd = psd_case(c,y)
        fMask = 0 .< f .<= 100
        !isnothing(q.psdLabel) && plot!(plt_psd, f[fMask], psd[fMask], lw=lw, alpha=alpha, c=colors[k], label=c.label)
        iDominant = argmax(psd[fMask])
        println("Dominant $(q.tag) frequency in [$(tPSDStart), $(tPSDEnd)] s, $(c.label): $(round(f[fMask][iDominant],digits=1)) Hz")
    end
    display(plt_ts)
    saveFigs && savefig(plt_ts, string(absPath,"/S0$(rodModel)ConstantAirspeedMesh_",idString,"_",q.tag,".pdf"))
    !isnothing(q.psdLabel) && begin
        display(plt_psd)
        saveFigs && savefig(plt_psd, string(absPath,"/S0$(rodModel)ConstantAirspeedMesh_",idString,"_",q.tag,"_PSD.pdf"))
    end
end

println("Finished S0ConstantAirspeedMeshConv.jl")