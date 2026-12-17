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

# Time variables [s]
tf = 30
Δt = 1e-4
probesFrequency = clamp(round(Int,5e-4/Δt), 1, 5)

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
beamWingtipRod = false

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Structural damping coefficients for the wing and wingtip rod
μWing = 0e-6
μRod = 0e-5

# Aerodynamic solver
aeroSolver = Indicial()

# Geometric properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(Λ=Λ,mesh=mesh)

# Get tip masses and inertias for the current configuration
tipMasses, ηtipMasses, tipMassesInertias = pazy_fixed_tip_inertias(Λ=Λ, tipMassConfig=tipMassConfig, fps=fps, beamWingtipRod=beamWingtipRod)

# Airspeed range for flutter problem [m/s]
URange = collect(0.5:0.5:85)

# Number of modes for flutter computation
nModes = 3

# Eigensolver method and minimum number of eigenvalues to be computed in flutter problem
eigenmethod = aeroSolver isa DynamicStallSolver ? :fulldecomp : :krylovkit
nev = 70

# Set system solver options for dynamic problem
systemSolver = aeroSolver isa DynamicStallSolver ?
               create_NewtonRaphson(absTol=1e-7,displayStatus=false,parallel=true) :
               create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x2SG_TE = -50e-3/2   # x2-position: on TE
x3SG = 2.25e-3/2     # x3-position: on top

# Elements whose midpoints (where strains are computed) are closest to the strain gauges g7 (≈40% of the semispan) and g10 (≈60%), located at 225 and 330 mm from the root along the reference axis
tMid = (nodalPositions[1:end-1] .+ nodalPositions[2:end])/2 * L
gaugeElems = (g7 = argmin(abs.(tMid .- 0.225)), g10 = argmin(abs.(tMid .- 0.330)))

# Strain gauge used in the comparisons: g7 for the :refined mesh, g10 for the :nominal mesh
SGelem,SGpos = mesh == :refined ? (gaugeElems.g7,"40% semispan") : (gaugeElems.g10,"60% semispan")

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Case ID
idString = string(tipMassConfig, "_FPS", fps, "_Theta", round(rad2deg(θ),digits=1), "_U", Unom, "_tf", tf, "_", aeroSolver.name, "_" , String(mesh), "_mesh", "_μWing", μWing, "_μRod", μRod)

# Set paths
relPath = "/dev/Pazy/S10/outputs/S10ConstantAirspeed"
absPath = string(pwd(),relPath)
mkpath(absPath)

## --- Solve flutter problem ---
println("Solving flutter problem")

# Initialize outputs
flutterProblem = Array{EigenProblem}(undef,length(URange))
eigensols = Array{EigenSolution}(undef,length(URange))
tipOOP_f = Array{Float64}(undef,length(URange))
tipAoA_f = Array{Float64}(undef,length(URange))
epsSGLE_f = Array{Float64}(undef,length(URange))
epsSGTE_f = Array{Float64}(undef,length(URange))

# Sweep airspeed
for (j,U) in enumerate(URange)
    # Model
    flutterModel = first(create_Pazy(aeroSolver=aeroSolver,sweepAngle=Λ,mesh=mesh,tipMassConfig=tipMassConfig,fps=fps,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias,pitchAngle=θ,airspeed=U,μWing=μWing,μRod=μRod))
    # Set initial guess solution as previously available one
    x0 = j == 1 ? zeros(0) : flutterProblem[j-1].systemArrays.x
    # Create and solve problem
    flutterProblem[j] = create_EigenProblem(model=flutterModel,eigenmethod=eigenmethod,nev=nev,x0=x0)
    solve!(flutterProblem[j])
    # Eigensolution
    eigensols[j] = flutterProblem[j].eigensolution
    # Kinematics
    states = flutterProblem[j].loadstepHistory.states
    tipOOP_f[j] = -states[end][nElem].nodal.u2[1]
    tipAoA_f[j] = flutterProblem[j].loadstepHistory.aeroVariables[end][nElem].unsteadyKin.αₑ
    ϵ11SG_f = states[end][SGelem].midpoint.γ[1]
    κ2SG_f = states[end][SGelem].midpoint.κ[2]
    κ3SG_f = states[end][SGelem].midpoint.κ[3]
    epsSGLE_f[j] = (ϵ11SG_f .- κ2SG_f*x3SG .- κ3SG_f*x2SG_LE)
    epsSGTE_f[j] = (ϵ11SG_f .- κ2SG_f*x3SG .- κ3SG_f*x2SG_TE)
end

# Apply mode tracking
freqs,damps,_ = mode_tracking(eigensols)

# Get frequencies and dampings of oscillatory modes
freqsOsc,dampsOsc,_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(1), fmax=Hz2rads(50), maxTracks=nModes, dropOutsideBounds=true)

# Flutter onset and offset speeds, frequencies and kinematics
flutterOnsetSpeeds,flutterOnsetFreqs,_,flutterOnsetTipOOPs,flutterOnsetTipAoAs,flutterOnsetEpsLE,flutterOnsetEpsTE,flutterOffsetSpeeds,flutterOffsetFreqs,_,flutterOffsetTipOOPs,flutterOffsetTipAoAs,flutterOffsetEpsLE,flutterOffsetEpsTE = find_flutter(URange,freqsOsc,dampsOsc,tipOOP_f,tipAoA_f,epsSGLE_f,epsSGTE_f)
if !isempty(flutterOnsetSpeeds)
    flutterOnsetSpeed = flutterOnsetSpeeds[1]
    flutterOnsetFreq = flutterOnsetFreqs[1]
    flutterOnsetTipOOP = flutterOnsetTipOOPs[1]
    flutterOnsetTipAoA = flutterOnsetTipAoAs[1]
    flutterOnsetEpsLE = flutterOnsetEpsLE[1]
    flutterOnsetEpsTE = flutterOnsetEpsTE[1]
    println("Flutter onset speed = $(round(flutterOnsetSpeed,digits=1)) m/s, frequency = $(round(rads2Hz(flutterOnsetFreq),digits=1)) Hz, tip OOP = $(round(flutterOnsetTipOOP/L*100,digits=1))% semispan, tip AoA = $(round(rad2deg(flutterOnsetTipAoA),digits=1)) deg, $(SGpos) LE strains = $(round(Int,flutterOnsetEpsLE*1e6)) microns, TE strains = $(round(Int,flutterOnsetEpsTE*1e6)) microns")
else
    println("Flutter not found")
end
if !isempty(flutterOffsetSpeeds)
    flutterOffsetSpeed = flutterOffsetSpeeds[1]
    flutterOffsetFreq = flutterOffsetFreqs[1]
    flutterOffsetTipOOP = flutterOffsetTipOOPs[1]
    flutterOffsetTipAoA = flutterOffsetTipAoAs[1]
    flutterOffsetEpsLE = flutterOffsetEpsLE[1]
    flutterOffsetEpsTE = flutterOffsetEpsTE[1]
    println("Flutter offset speed = $(round(flutterOffsetSpeed,digits=1)) m/s, frequency = $(round(rads2Hz(flutterOffsetFreq),digits=1)) Hz, tip OOP = $(round(flutterOffsetTipOOP/L*100,digits=1))% semispan, tip AoA = $(round(rad2deg(flutterOffsetTipAoA),digits=1)) deg, $(SGpos) LE strains = $(round(Int,flutterOffsetEpsLE*1e6)) microns, TE strains = $(round(Int,flutterOffsetEpsTE*1e6)) microns")
end

# Check if nominal airspeed lies within the expected flutter range (between onset and offset speeds)
if isnan(flutterOnsetSpeed)
    println("Nominal airspeed = $(Unom) m/s is outside the expected flutter range (no flutter onset found)")
else
    inFlutterRange = Unom >= flutterOnsetSpeed && (isnan(flutterOffsetSpeed) || Unom <= flutterOffsetSpeed)
    println("Nominal airspeed = $(Unom) m/s is $(inFlutterRange ? "WITHIN" : "OUTSIDE") the expected flutter range")
end

# Plots
modeColors = cgrad(:rainbow, nModes, categorical=true)
ts = 10
fs = 14
lw = 2
gr()
plt_Vf = plot(ylabel="Frequency [Hz]", xlims=extrema(URange), ylims=[0,50], xticks=vcat(0:10:100), tickfont=font(ts), guidefont=font(fs))
for mode in 1:nModes
    plot!(URange, rads2Hz.(freqsOsc[mode,:]), c=modeColors[mode], lw=lw, label=false)
end
plt_Vg = plot(xlabel="Airspeed [m/s]", ylabel="Damping Ratio", xlims=extrema(URange), ylims=[-0.1,0.05], xticks=vcat(0:10:100), tickfont=font(ts), guidefont=font(fs))
plot!(URange, zeros(length(URange)), c=:black, lw=lw, ls=:dash, label=false)
for mode in 1:nModes
    plot!(URange, dampsOsc[mode,:]./freqsOsc[mode,:], c=modeColors[mode], lw=lw, label=false)
end
plt_Vgf = plot(plt_Vf,plt_Vg, layout=(2,1))
display(plt_Vgf)
savefig(plt_Vgf,string(absPath,"/S10$(rodModel)ConstantAirspeed_",idString,"_Vgf.pdf"))

## --- Solve dynamic problem ---
println("Solving dynamic problem")

# Model
dynModel,_ = create_Pazy(aeroSolver=aeroSolver,sweepAngle=Λ,mesh=mesh,tipMassConfig=tipMassConfig,fps=fps,beamWingtipRod=beamWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias,pitchAngle=θ,airspeed=U,tipLossFunctionIsAirspeedDependent=true,μWing=μWing,μRod=μRod)

# Create and solve steady problem for initial airspeed
steadyProblem = create_SteadyProblem(model=dynModel)
solve!(steadyProblem)

# Quantities saved at each probed time step (instead of tracking the full solution): tip angle of attack and OOP displacement, and the strains and curvatures at the strain gauge element
probes = (
    tipAoA = elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
    tipOOP = elements -> -elements[nElem].state.nodal.u2[1],
    ϵ11SG = elements -> elements[SGelem].state.midpoint.γ[1],
    κ2SG = elements -> elements[SGelem].state.midpoint.κ[2],
    κ3SG = elements -> elements[SGelem].state.midpoint.κ[3],
)

# Create and solve dynamic problem
dynamicProblem = create_DynamicProblem(model=dynModel,integrationMethod=integrationMethod,finalTime=tf,Δt=Δt,systemSolver=systemSolver,x0=steadyProblem.systemArrays.x,trackingTimeSteps=false,probes=probes,probesFrequency=probesFrequency)
solve!(dynamicProblem)

## --- Unpack dynamic problem solution ---
# Unpack numerical solution
sol = dynamicProblem.solutionHistory
t = sol.tProbes
tipAoA = sol.probes[:tipAoA]
tipOOP = sol.probes[:tipOOP]
ϵ11SG = sol.probes[:ϵ11SG]
κ2SG = sol.probes[:κ2SG]
κ3SG = sol.probes[:κ3SG]
eps_SGLE = ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_LE
eps_SGTE = ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_TE

## Plots
# Animation
# anim = plot_dynamic_deformation(dynamicProblem,follow=:basisA,plotFrequency=round(Int,1e-2/Δt),fps=24,plotLimits=([-L/2,L/2],[-L/2,L/2],[0,L]),save=true,savePath=string(relPath,"/S10$(rodModel)ConstantAirspeed_",idString,"_deformation.gif"),displayProgress=true)
# display(anim)

# Plot configurations
saveFigs = true
interactivePlots = false
colors = cgrad(:rainbow, 2, categorical=true)
epsColors = cgrad(:rainbow, 5, categorical=true)
ts = 10
fs = 16
lfs = 8
lw = 2
fftWindow = 2^13
fftOverlap = 0.5
psdWindow = 2^14
if interactivePlots
    plotlyjs()
else
    gr()
end

# Time interval for the root strains PSD [s] (must be within [0,tf] and span at least psdWindow samples)
tPSDStart = 10
tPSDEnd = isnothing(findfirst(isnan, tipAoA)) ? tf : t[findfirst(isnan, tipAoA)] - 1

# Airspeed
plt_U = plot(xlabel="Time [s]", ylabel="Airspeed [m/s]", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs))
plot!(t, U.(t), lw=lw, c=:black, label=false)
display(plt_U)
saveFigs && savefig(string(absPath,"/S10$(rodModel)ConstantAirspeed_",idString,"_U.pdf"))

# Tip OOP displacement
plt_tipOOP = plot(xlabel="Time [s]", ylabel="Tip OOP disp. [% semispan]", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs))
plot!(t, tipOOP./L*100, lw=lw, c=colors[1], label=false)
display(plt_tipOOP)
saveFigs && savefig(string(absPath,"/S10$(rodModel)ConstantAirspeed_",idString,"_tipOOP.pdf"))

# Tip AoA
plt_tipAOA = plot(xlabel="Time [s]", ylabel="Tip angle of attack [deg]", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs))
plot!(t, rad2deg.(tipAoA), lw=lw, c=colors[1], label=false)
display(plt_tipAOA)
saveFigs && savefig(string(absPath,"/S10$(rodModel)ConstantAirspeed_",idString,"_tipAoA.pdf"))

# Strains at the selected spanwise location
plt_eps = plot(xlabel="Time [s]", ylabel="LE strains (\$\\mu\\epsilon\$)", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, eps_SGLE*1e6, lw=lw, c=colors[1], label="LE")
plot!(t, eps_SGTE*1e6, lw=lw, c=colors[2], label="TE")
display(plt_eps)
saveFigs && savefig(string(absPath,"/S10$(rodModel)ConstantAirspeed_",idString,"_eps.pdf"))

# LE strains spectrogram over time
f_eps, t_eps, S_eps = spectrogram(t, eps_SGLE*1e6; window=fftWindow, overlap=fftOverlap)
plt_eps_spectrum = heatmap(t_eps, f_eps, S_eps; ylims=[0,100], title="Strains spectrogram", xlabel="Time [s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
if !isnan(flutterOnsetFreq)
    for k in 1:3
        plot!([0,tf], k*rads2Hz(flutterOnsetFreq)*[1,1], ls=:dash, c=:black, lw=lw, label=false)
    end
end
display(plt_eps_spectrum)
saveFigs && savefig(string(absPath,"/S10$(rodModel)ConstantAirspeed_",idString,"_SGspectrogram.pdf"))

# LE strains PSD (Welch estimate) for the chosen time interval
@assert 0 <= tPSDStart < tPSDEnd <= tf "Invalid PSD time interval"
iPSD = findall(ti -> tPSDStart <= ti <= tPSDEnd, t)
@assert length(iPSD) >= psdWindow "PSD time interval is too short for the chosen psdWindow"
epsPSD = eps_SGLE[iPSD]*1e6 .- sum(eps_SGLE[iPSD]*1e6)/length(iPSD)
f_psd, _, S_psd = spectrogram(t[iPSD], epsPSD; window=psdWindow, overlap=fftOverlap, average=true, db=true)
psd_eps = vec(S_psd)
fMask = 0 .< f_psd .<= 100
iDominant = argmax(psd_eps[fMask])
fDominant = f_psd[fMask][iDominant]
println("Dominant root strain frequency in [$(tPSDStart), $(tPSDEnd)] s: $(round(fDominant,digits=1)) Hz")
plt_eps_PSD = plot(xlabel="Frequency [Hz]", ylabel="LE strains PSD [dB]", xlims=[0,100], title="LE strains PSD ($(tPSDStart)-$(tPSDEnd) s)", tickfont=font(ts), guidefont=font(fs))
plot!(f_psd[fMask], psd_eps[fMask], lw=lw, c=colors[2], label=false)
scatter!([fDominant], [psd_eps[fMask][iDominant]], marker=:circle, ms=6, msw=1, mc=:white, msc=:red, label="Dominant")
if !isnan(flutterOnsetFreq)
    for k in 1:3
        plot!(k*rads2Hz(flutterOnsetFreq)*[1,1], [minimum(psd_eps[fMask]), maximum(psd_eps[fMask])], ls=:dash, c=:black, lw=lw, label=false)
    end
end
display(plt_eps_PSD)
saveFigs && savefig(string(absPath,"/S10$(rodModel)ConstantAirspeed_",idString,"_SGPSD.pdf"))

println("Finished S10ConstantAirspeed.jl")