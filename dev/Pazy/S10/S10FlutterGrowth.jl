using AeroBeams, Random, JLD2

# Angle of sweep [rad]
Λ = deg2rad(10)

# Tip mass configuration
tipMassConfig = :LE
fps = :nominal

# Root pitch angle [rad]
θ = deg2rad(7)

# Airspeed profile offsets [m/s]: starting offset above the flutter onset speed, and parabolic ramp amplitude
ΔUstart = 0.1
ΔUramp = 0.9

# Time variables [s]
Δt = 2e-4
tHold = 60
tRamp = 30
tf = tHold + tRamp
probesFrequency = clamp(round(Int,2e-4/Δt), 1, 5)

# Time integration method for the dynamic solver
integrationMethod = GeneralizedAlpha(ρ∞=0.8)

# Mesh: :nominal or :refined
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Structural damping coefficients for the wing and wingtip rod
μWing = 5e-6
μRod = 5e-5

# Aerodynamic solver
aeroSolver = Indicial()

# Geometric properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(Λ=Λ,mesh=mesh)

# Get tip masses and inertias for the current configuration
tipMasses, ηtipMasses, tipMassesInertias = pazy_fixed_tip_inertias(Λ=Λ, tipMassConfig=tipMassConfig, fps=fps, beamWingtipRod=beamWingtipRod)

# Airspeed range for flutter problem [m/s]
URange = vcat(1e-3,1:1:90)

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

# Strain gauge used in the plots: g7 for the :refined mesh, g10 for the :nominal mesh
SGelem,gaugeSpanPct = mesh == :refined ? 
                              (gaugeElems.g7,40) : 
                              (gaugeElems.g10,60)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Case ID
idString = string(string(tipMassConfig), "_FPS", string(fps), "_", rodModel, "_AoA", round(rad2deg(θ),digits=1), "_", aeroSolver.name, "_" , String(mesh), "mesh", "_μWing", μWing, "_μRod", μRod)

# Set paths
relPath = "/dev/Pazy/S10/outputs/S10FlutterGrowth"
absPath = string(pwd(), relPath)
mkpath(absPath)

## --- Solve flutter problem ---
println("Solving flutter problem")

# Initialize outputs
eigensols = Array{EigenSolution}(undef,length(URange))
tipOOP_f = Array{Float64}(undef,length(URange))
tipAoA_f = Array{Float64}(undef,length(URange))
epsLERoot_f = Array{Float64}(undef,length(URange))
epsTERoot_f = Array{Float64}(undef,length(URange))
epsLESG_f = Array{Float64}(undef,length(URange))
epsTESG_f = Array{Float64}(undef,length(URange))

# Sweep airspeed
global x0 = zeros(0)
for (j,U) in enumerate(URange)
    # Model
    flutterModel,_ = create_Pazy(aeroSolver=aeroSolver,sweepAngle=Λ,pitchAngle=θ,airspeed=U,mesh=mesh,tipMassConfig=tipMassConfig,fps=fps,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias,μWing=μWing,μRod=μRod)
    # Create and solve problem
    flutterProblem = create_EigenProblem(model=flutterModel,eigenmethod=eigenmethod,nev=nev,x0=x0)
    solve!(flutterProblem)
    # Eigensolution
    eigensols[j] = flutterProblem.eigensolution
    # Kinematics
    states = flutterProblem.loadstepHistory.states
    tipOOP_f[j] = -states[end][nElem].nodal.u2[1]
    tipAoA_f[j] = flutterProblem.loadstepHistory.aeroVariables[end][nElem].unsteadyKin.αₑ
    ϵ11root_f = states[end][1].midpoint.γ[1]
    κ2root_f = states[end][1].midpoint.κ[2]
    κ3root_f = states[end][1].midpoint.κ[3]
    ϵ11SG_f = states[end][SGelem].midpoint.γ[1]
    κ2SG_f = states[end][SGelem].midpoint.κ[2]
    κ3SG_f = states[end][SGelem].midpoint.κ[3]
    epsLERoot_f[j] = (ϵ11root_f .- κ2root_f*x3SG .- κ3root_f*x2SG_LE)
    epsTERoot_f[j] = (ϵ11root_f .- κ2root_f*x3SG .- κ3root_f*x2SG_TE)
    epsLESG_f[j] = (ϵ11SG_f .- κ2SG_f*x3SG .- κ3SG_f*x2SG_LE)
    epsTESG_f[j] = (ϵ11SG_f .- κ2SG_f*x3SG .- κ3SG_f*x2SG_TE)
    # Update initial guess for next iteration
    global x0 = flutterProblem.systemArrays.x
end

# Apply mode tracking
freqs,damps,_ = mode_tracking(eigensols)

# Get frequencies and dampings of oscillatory modes
freqsOsc,dampsOsc,_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(1), fmax=Hz2rads(50), maxTracks=nModes, dropOutsideBounds=true)

# Flutter onset and offset speeds, frequencies and kinematics
flutterOnsetSpeeds,flutterOnsetFreqs,_,flutterOnsetTipOOPs,flutterOnsetTipAoAs,flutterOnsetEpss,flutterOffsetSpeeds,flutterOffsetFreqs,_,flutterOffsetTipOOPs,flutterOffsetTipAoAs,flutterOffsetEpss = find_flutter(URange,freqsOsc,dampsOsc,tipOOP_f,tipAoA_f,epsLERoot_f)
if !isempty(flutterOnsetSpeeds)
    flutterOnsetSpeed = flutterOnsetSpeeds[1]
    flutterOnsetFreq = flutterOnsetFreqs[1]
    flutterOnsetTipOOP = flutterOnsetTipOOPs[1]
    flutterOnsetTipAoA = flutterOnsetTipAoAs[1]
    flutterOnsetEps = flutterOnsetEpss[1]
    println("Flutter onset speed = $(round(flutterOnsetSpeed,digits=2)) m/s, frequency = $(round(rads2Hz(flutterOnsetFreq),digits=2)) Hz, tip OOP = $(round(flutterOnsetTipOOP/L*100,digits=1))% semispan, tip AoA = $(round(rad2deg(flutterOnsetTipAoA),digits=1)) deg, root LE strains = $(round(Int,flutterOnsetEps*1e6)) microns")
else
    println("Flutter not found")
end
if !isempty(flutterOffsetSpeeds)
    flutterOffsetSpeed = flutterOffsetSpeeds[1]
    flutterOffsetFreq = flutterOffsetFreqs[1]
    flutterOffsetTipOOP = flutterOffsetTipOOPs[1]
    flutterOffsetTipAoA = flutterOffsetTipAoAs[1]
    flutterOffsetEps = flutterOffsetEpss[1]
    println("Flutter offset speed = $(round(flutterOffsetSpeed,digits=2)) m/s, frequency = $(round(rads2Hz(flutterOffsetFreq),digits=2)) Hz, tip OOP = $(round(flutterOffsetTipOOP/L*100,digits=1))% semispan, tip AoA = $(round(rad2deg(flutterOffsetTipAoA),digits=1)) deg, root LE strains = $(round(Int,flutterOffsetEps*1e6)) microns")
end

# Starting airspeed of the profile: ΔUstart above the flutter onset speed
@assert !isempty(flutterOnsetSpeeds) "Flutter onset not found: the airspeed profile cannot be defined"
Unom = flutterOnsetSpeeds[1] + ΔUstart

# Plots
relPath = "/dev/Pazy/S10/outputs/S10FlutterGrowth"
absPath = string(pwd(),relPath)
mkpath(absPath)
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
savefig(plt_Vgf,string(absPath,"/S10$(rodModel)FlutterGrowth_",idString,"_Vgf.pdf"))

## --- Solve dynamic problem ---
println("Solving dynamic problem")

# Airspeed profile: holds at Unom for tHold, then rises parabolically by ΔUramp in tRamp and stays constant afterwards; with a small random noise to induce flutter
σn = 1e-3 * Unom
rng = Xoshiro(1234)
smoothingWindow = Int(1e4)
noiseRaw = σn .* randn(rng, round(Int, tf/Δt) + 1)
noise = moving_average(noiseRaw, smoothingWindow)
U = t -> Unom + ΔUramp * clamp((t - tHold)/tRamp, 0, 1)^2 + noise[clamp(round(Int, t/Δt) + 1, 1, length(noise))]

# Model
dynModel,_ = create_Pazy(aeroSolver=aeroSolver,sweepAngle=Λ,pitchAngle=θ,airspeed=U,mesh=mesh,tipMassConfig=tipMassConfig,fps=fps,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias,tipLossFunctionIsAirspeedDependent=true,μWing=μWing,μRod=μRod)

# Create and solve steady problem for initial airspeed
steadyProblem = create_SteadyProblem(model=dynModel)
solve!(steadyProblem)

# Quantities saved at each probed time step (instead of tracking the full solution): tip angle of attack and OOP displacement, and the strains and curvatures at the root and gauge elements
probes = (
    tipAoA = elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
    tipOOP = elements -> -elements[nElem].state.nodal.u2[1],
    ϵ11Root = elements -> elements[1].state.midpoint.γ[1],
    κ2Root = elements -> elements[1].state.midpoint.κ[2],
    κ3Root = elements -> elements[1].state.midpoint.κ[3],
    ϵ11G7 = elements -> elements[gaugeElems.g7].state.midpoint.γ[1],
    κ2G7 = elements -> elements[gaugeElems.g7].state.midpoint.κ[2],
    κ3G7 = elements -> elements[gaugeElems.g7].state.midpoint.κ[3],
    ϵ11G10 = elements -> elements[gaugeElems.g10].state.midpoint.γ[1],
    κ2G10 = elements -> elements[gaugeElems.g10].state.midpoint.κ[2],
    κ3G10 = elements -> elements[gaugeElems.g10].state.midpoint.κ[3],
)

# Create and solve dynamic problem
dynamicProblem = create_DynamicProblem(model=dynModel,integrationMethod=integrationMethod,finalTime=tf,Δt=Δt,systemSolver=systemSolver,x0=steadyProblem.systemArrays.x,trackingTimeSteps=false,probes=probes,probesFrequency=probesFrequency)
solve!(dynamicProblem)

# Unpack numerical solution
sol = dynamicProblem.solutionHistory
t = sol.tProbes
tipAoA = sol.probes[:tipAoA]
tipOOP = sol.probes[:tipOOP]

# Strains at the LE and TE gauges of the cross-section of the element with the given suffix in the probes' names
function strains_LE_TE(suffix)
    ϵ11 = sol.probes[Symbol("ϵ11",suffix)]
    κ2 = sol.probes[Symbol("κ2",suffix)]
    κ3 = sol.probes[Symbol("κ3",suffix)]
    return ϵ11 .- κ2*x3SG .- κ3*x2SG_LE, ϵ11 .- κ2*x3SG .- κ3*x2SG_TE
end
epsRootLE,epsRootTE = strains_LE_TE("Root")
epsG7LE,epsG7TE = strains_LE_TE("G7")
epsG10LE,epsG10TE = strains_LE_TE("G10")
epsSGLE,epsSGTE = SGelem == gaugeElems.g7 ? 
                  (epsG7LE,epsG7TE) : 
                  (epsG10LE,epsG10TE)

# Save the time histories (strains in microstrains, named as in the flutter tests, see S10FlutterFitComparison.jl)
dataPath = string(absPath,"/data")
mkpath(dataPath)
jldsave(string(dataPath,"/S10$(rodModel)FlutterGrowth_",idString,".jld2");
    tipMassConfig=String(tipMassConfig), fps=String(fps), aoa=rad2deg(θ), Unom, ΔUramp, tHold, tRamp, aeroSolver=aeroSolver.name, mesh=String(mesh), beamWingtipRod, μWing, μRod, Δt, probesFrequency, tf,
    gaugeElemG7=gaugeElems.g7, gaugeElemG10=gaugeElems.g10,
    flutterOnsetSpeed=isempty(flutterOnsetSpeeds) ? NaN : flutterOnsetSpeeds[1], flutterOnsetFreq=isempty(flutterOnsetSpeeds) ? NaN : flutterOnsetFreqs[1], flutterOffsetSpeed=isempty(flutterOffsetSpeeds) ? NaN : flutterOffsetSpeeds[1],
    t, airspeed=U.(t), tipOOP, tipAoA,
    strain_LE_root=epsRootLE*1e6, strain_TE_root=epsRootTE*1e6,
    strain_LE_g7=epsG7LE*1e6, strain_TE_g7=epsG7TE*1e6,
    strain_LE_g10=epsG10LE*1e6, strain_TE_g10=epsG10TE*1e6)

## Plots
# Plot configurations
saveFigs = true
interactivePlots = false
colors = cgrad(:rainbow, 2, categorical=true)
allEpsColors = cgrad(:rainbow, 4, categorical=true)
ts = 10
fs = 16
lfs = 8
lw = 2
alpha = 0.5
fftWindow = 2^13
fftOverlap = 0.5
psdWindow = 2^14
if interactivePlots
    plotlyjs()
else
    gr()
end

# Time interval for the root strains PSD [s] (must be within [0,tf] and span at least psdWindow samples)
tPSDStart = 0
tPSDEnd = isnothing(findfirst(isnan, tipAoA)) ? 
          tf : 
          t[findfirst(isnan, tipAoA)] - 1

# Airspeed
plt_U = plot(xlabel="Time [s]", ylabel="Airspeed [m/s]", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs))
plot!(t, U.(t), lw=lw, c=:black, label=false)
display(plt_U)
saveFigs && savefig(string(absPath,"/S10$(rodModel)FlutterGrowth_",idString,"_U.pdf"))

# Tip OOP displacement and tip AoA
plt_tipOOP = plot(xlabel="Time [s]", ylabel="Tip OOP disp. [% semispan]", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs))
plot!(t, tipOOP./L*100, lw=lw, alpha=alpha, c=colors[1], label=false)
plt_tipAoA = twinx(plt_tipOOP)
plot!(plt_tipAoA, ylabel="Tip angle of attack [deg]", tickfont=font(ts), guidefont=font(fs))
plot!(plt_tipAoA, t, rad2deg.(tipAoA), lw=lw, alpha=alpha, c=colors[2], label="AoA")
display(plt_tipOOP)
saveFigs && savefig(string(absPath,"/S10$(rodModel)FlutterGrowth_",idString,"_tipOOPAoA.pdf"))

# Strains
plt_eps = plot(xlabel="Time [s]", ylabel="Strains (\$\\mu\\epsilon\$)", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, epsRootLE*1e6, lw=lw, alpha=alpha, c=allEpsColors[1], label="Root - LE")
plot!(t, epsRootTE*1e6, lw=lw, alpha=alpha, c=allEpsColors[2], label="Root - TE")
plot!(t, epsSGLE*1e6, lw=lw, alpha=alpha, c=allEpsColors[3], label="$(gaugeSpanPct)%-span - LE")
plot!(t, epsSGTE*1e6, lw=lw, alpha=alpha, c=allEpsColors[4], label="$(gaugeSpanPct)%-span - TE")
display(plt_eps)
saveFigs && savefig(string(absPath,"/S10$(rodModel)FlutterGrowth_",idString,"_eps.pdf"))

# Spectrogram of TE strains at selected spanwise location over time
f_eps, t_eps, S_eps = spectrogram(t, epsSGTE*1e6; window=fftWindow, overlap=fftOverlap)
plt_eps_spectrum = heatmap(t_eps, f_eps, S_eps; ylims=[0,120], title="$(gaugeSpanPct)%-span TE strains spectrogram", xlabel="Time [s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
if !isnan(flutterOnsetFreq)
    for k in 1:3
        plot!([0,tf], k*rads2Hz(flutterOnsetFreq)*[1,1], ls=:dash, c=:black, lw=lw, label=false)
    end
end
display(plt_eps_spectrum)
saveFigs && savefig(string(absPath,"/S10$(rodModel)FlutterGrowth_",idString,"_epsTEspectrogram.pdf"))

# Selected spanwise location strains PSD (Welch estimate) for the chosen time interval
@assert 0 <= tPSDStart < tPSDEnd <= tf "Invalid PSD time interval"
iPSD = findall(ti -> tPSDStart <= ti <= tPSDEnd, t)
@assert length(iPSD) >= psdWindow "PSD time interval is too short for the chosen psdWindow"
fLim = 200
to_microstrain_amp(x) = begin x*1e6 .- sum(x*1e6)/length(x) end

epsPSDLERoot = to_microstrain_amp(epsRootLE[iPSD])
epsPSDTERoot = to_microstrain_amp(epsRootTE[iPSD])
epsPSDLESG = to_microstrain_amp(epsSGLE[iPSD])
epsPSDTESG = to_microstrain_amp(epsSGTE[iPSD])

f_psd_LERoot, _, S_psd_LERoot = spectrogram(t[iPSD], epsPSDLERoot; window=psdWindow, overlap=fftOverlap, average=true, db=true)
psd_eps_LERoot = vec(S_psd_LERoot)
f_psd_TERoot, _, S_psd_TERoot = spectrogram(t[iPSD], epsPSDTERoot; window=psdWindow, overlap=fftOverlap, average=true, db=true)
psd_eps_TERoot = vec(S_psd_TERoot)
f_psd_LESG, _, S_psd_LESG = spectrogram(t[iPSD], epsPSDLESG; window=psdWindow, overlap=fftOverlap, average=true, db=true)
psd_eps_LESG = vec(S_psd_LESG)
f_psd_TESG, _, S_psd_TESG = spectrogram(t[iPSD], epsPSDTESG; window=psdWindow, overlap=fftOverlap, average=true, db=true)
psd_eps_TESG = vec(S_psd_TESG)

fMaskLERoot = 0 .< f_psd_LERoot .<= fLim
fDominantLERoot = f_psd_LERoot[fMaskLERoot][argmax(psd_eps_LERoot[fMaskLERoot])]
fMaskTERoot = 0 .< f_psd_TERoot .<= fLim
fDominantTERoot = f_psd_TERoot[fMaskTERoot][argmax(psd_eps_TERoot[fMaskTERoot])]
println("Dominant strain frequencies in [$(tPSDStart), $(tPSDEnd)] s: Root LE -> $(round(fDominantLERoot,digits=1)) Hz -> Root TE -> $(round(fDominantTERoot,digits=1)) Hz")
fMaskLESG = 0 .< f_psd_LESG .<= fLim
fDominantLESG = f_psd_LESG[fMaskLESG][argmax(psd_eps_LESG[fMaskLESG])]
fMaskTESG = 0 .< f_psd_TESG .<= fLim
fDominantTESG = f_psd_TESG[fMaskTESG][argmax(psd_eps_TESG[fMaskTESG])]
println("Dominant strain frequencies in [$(tPSDStart), $(tPSDEnd)] s: LE -> $(round(fDominantLESG,digits=1)) Hz -> TE -> $(round(fDominantTESG,digits=1)) Hz")

plt_eps_PSD = plot(xlabel="Frequency [Hz]", ylabel="Strains PSD [dB]", xlims=[0,fLim], title="Strains PSD ($(tPSDStart)-$(tPSDEnd) s)", tickfont=font(ts), guidefont=font(fs))
plot!(f_psd_LERoot[fMaskLERoot], psd_eps_LERoot[fMaskLERoot], lw=lw, c=allEpsColors[1], label="Root - LE")
plot!(f_psd_TERoot[fMaskTERoot], psd_eps_TERoot[fMaskTERoot], lw=lw, c=allEpsColors[2], label="Root - TE")
plot!(f_psd_LESG[fMaskLESG], psd_eps_LESG[fMaskLESG], lw=lw, c=allEpsColors[3], label="$(gaugeSpanPct)%-span - LE")
plot!(f_psd_TESG[fMaskTESG], psd_eps_TESG[fMaskTESG], lw=lw, c=allEpsColors[4], label="$(gaugeSpanPct)%-span - TE")
if !isnan(flutterOnsetFreq)
    for k in 1:7
        plot!(k*rads2Hz(flutterOnsetFreq)*[1,1], [minimum(psd_eps_LERoot[fMaskLERoot]), maximum(psd_eps_LERoot[fMaskLERoot])], ls=:dash, c=:black, lw=lw, label=false)
    end
end
display(plt_eps_PSD)
saveFigs && savefig(string(absPath,"/S10$(rodModel)FlutterGrowth_",idString,"_epsPSD.pdf"))

println("Finished S10FlutterGrowth.jl")