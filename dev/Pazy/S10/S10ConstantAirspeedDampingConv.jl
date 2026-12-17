using AeroBeams, Random

# Angle of sweep [rad]
Λ = deg2rad(10)

# Tip mass configuration (:LE or :TE) and flutter protection system setting
tipMassConfig = :LE
fps = :none

# Root pitch angle [rad]
θ = deg2rad(10)

# Nominal (constant) airspeed [m/s]
Unom = 42.3

# Final time [s]
tf = 20

# Time step [s]
Δt = 1e-4
probesFrequency = clamp(round(Int,2e-4/Δt), 1, 5)

# Airspeed profile: constant at Unom, with a small random noise to induce flutter
σn = 1e-3 * Unom
rng = Xoshiro(1234)
smoothingWindow = Int(1e4)
noiseRaw = σn .* randn(rng, round(Int, tf/Δt) + 1)
noise = moving_average(noiseRaw, smoothingWindow)
U = t -> Unom + noise[clamp(round(Int, t/Δt) + 1, 1, length(noise))]

# Time integration method for the dynamic solver
integrationMethod = GeneralizedAlpha(ρ∞=0.8)

# Mesh: :nominal or :refined
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Structural damping coefficients for the wing and wingtip rod to evaluate. All combinations (grid) are simulated
μWingRange = [0,5]*1e-6
μRodRange = [0,5]*1e-5

# Aerodynamic solver
aeroSolver = Indicial()

# Geometric properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(Λ=Λ,mesh=mesh)

# Get tip masses and inertias for the current configuration
tipMasses, ηtipMasses, tipMassesInertias = pazy_fixed_tip_inertias(Λ=Λ, tipMassConfig=tipMassConfig, fps=fps, beamWingtipRod=beamWingtipRod)

# Set system solver options for dynamic problem
systemSolver = aeroSolver isa DynamicStallSolver ?
               create_NewtonRaphson(absTol=1e-7,displayStatus=false,parallel=true) :
               create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x3SG = 2.25e-3/2     # x3-position: on top

# Element whose midpoint (where strains are computed) is closest to the strain gauge g7 (≈40% of the semispan), located at 225 mm from the root along the reference axis
tMid = (nodalPositions[1:end-1] .+ nodalPositions[2:end])/2 * L
SGelem,SGpos = mesh == :refined ? (argmin(abs.(tMid .- 0.225)),"40% span") : (argmin(abs.(tMid .- 0.330)),"60% span")

# Case ID
idString = string(tipMassConfig, "_FPS", fps, "_Theta", round(rad2deg(θ),digits=1), "_U", Unom, "_tf", tf, "_", aeroSolver.name, "_" , String(mesh), "_mesh")

# Set paths
relPath = "/dev/Pazy/S10/outputs/S10ConstantAirspeedDampingConv"
absPath = string(pwd(),relPath)
mkpath(absPath)

## --- Solve dynamic problems ---
# Solve the dynamic problem for a given pair of damping coefficients, keeping only the results of interest
function solve_dynamic_case(μWing,μRod)
    println("Solving μWing = $(μWing), μRod = $(μRod)")
    # Model
    dynModel,_ = create_Pazy(aeroSolver=aeroSolver,sweepAngle=Λ,mesh=mesh,tipMassConfig=tipMassConfig,fps=fps,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias,pitchAngle=θ,airspeed=U,tipLossFunctionIsAirspeedDependent=true,μWing=μWing,μRod=μRod)
    # Create and solve steady problem for initial airspeed
    steadyProblem = create_SteadyProblem(model=dynModel)
    solve!(steadyProblem)
    # Quantities saved at each probed time step
    probes = (
        tipAoA = elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
        ϵ11SG = elements -> elements[SGelem].state.midpoint.γ[1],
        κ2SG = elements -> elements[SGelem].state.midpoint.κ[2],
        κ3SG = elements -> elements[SGelem].state.midpoint.κ[3],
    )
    # Create and solve dynamic problem
    dynamicProblem = create_DynamicProblem(model=dynModel,integrationMethod=integrationMethod,finalTime=tf,Δt=Δt,systemSolver=systemSolver,x0=steadyProblem.systemArrays.x,trackingTimeSteps=false,probes=probes,probesFrequency=probesFrequency)
    solve!(dynamicProblem)
    # Unpack the solution
    sol = dynamicProblem.solutionHistory
    t = sol.tProbes
    tipAoA = sol.probes[:tipAoA]
    ϵ11SG = sol.probes[:ϵ11SG]
    κ2SG = sol.probes[:κ2SG]
    κ3SG = sol.probes[:κ3SG]
    eps_SGLE = ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_LE
    # Last time before the solution becomes NaN (or final time)
    tValid = isnothing(findfirst(isnan, tipAoA)) ? tf : t[findfirst(isnan, tipAoA)] - 1
    return (μWing=μWing, μRod=μRod, t=t, eps_SGLE=eps_SGLE, tValid=tValid)
end

println("Solving dynamic problems")
cases = [solve_dynamic_case(μWing,μRod) for μWing in μWingRange for μRod in μRodRange]

## --- Plots ---
# Plot configurations
saveFigs = true
colors = cgrad(:rainbow, length(cases), categorical=true)
labels = [string("μW = ", round(c.μWing,sigdigits=1), ", μR = ", round(c.μRod,sigdigits=1)) for c in cases]
ts = 10
fs = 16
lfs = 8
lw = 2
alpha = 0.5
fftOverlap = 0.5
psdWindowDuration = 2^14*2e-4  # [s] PSD window duration, the same for all cases
gr()

# Time interval for the PSDs [s], common to all cases (must be within [0,tf])
tPSDStart = 10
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

# PSDs of the LE strains of all cases
psdCases = [psd_case(c, c.eps_SGLE*1e6) for c in cases]
fMask = 0 .< psdCases[1][1] .<= 100

# All cases together
plt_all = plot(xlabel="Frequency [Hz]", ylabel="LE strains PSD [dB]", xlims=[0,100], title="LE strains PSD at $(SGpos), $(tPSDStart)-$(tPSDEnd) s", tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
for (k,c) in enumerate(cases)
    f,psd = psdCases[k]
    plot!(plt_all, f[fMask], psd[fMask], lw=lw, alpha=alpha, c=colors[k], label=labels[k])
    iDominant = argmax(psd[fMask])
    println("Dominant LE strain frequency, $(labels[k]): $(round(f[fMask][iDominant],digits=1)) Hz")
end
display(plt_all)
saveFigs && savefig(plt_all,string(absPath,"/S10ConstantAirspeedDampingConv_",idString,"_SGPSD_allCases.pdf"))

# Each case separately
for (k,c) in enumerate(cases)
    f,psd = psdCases[k]
    plt_case = plot(xlabel="Frequency [Hz]", ylabel="LE strains PSD [dB]", xlims=[0,100], title=string("LE strains @ ", SGpos, ", ", labels[k]), tickfont=font(ts), guidefont=font(fs))
    plot!(plt_case, f[fMask], psd[fMask], lw=lw, c=colors[k], label=false)
    display(plt_case)
    saveFigs && savefig(plt_case,string(absPath,"/S10ConstantAirspeedDampingConv_",idString,"_SGPSD_muWing",c.μWing,"_muRod",c.μRod,".pdf"))
end

println("Finished S10ConstantAirspeedDampingConv.jl")