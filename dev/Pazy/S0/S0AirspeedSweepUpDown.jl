using AeroBeams, Random

# Root pitch angle [rad]
θ = deg2rad(5)

# Time variables [s]
τUp = 40
τDown = 20
τHold = 10
tUpEnd = τUp
tHoldEnd = τUp + τHold
tDownEnd = τUp + τHold + τDown
tf = tDownEnd
Δt = 1e-4
probesFrequency = clamp(round(Int,5e-4/Δt), 1, 5)

# Profile for airspeed [m/s]: upsweep Umin -> Umax, hold at Umax, downsweep Umax -> Umin, then hold at Umin (contains a small random noise to induce flutter)
Umin = 35
Umax = 52
σn = 1e-3 * Umax
rng = Xoshiro(1234)
smoothingWindow = Int(5e2)
noiseRaw = σn .* randn(rng, round(Int, tf/Δt) + 1)
noise = moving_average(noiseRaw, smoothingWindow)
Ubase = t -> ifelse(t<=tUpEnd, Umin + (Umax-Umin)*t/τUp,
             ifelse(t<=tHoldEnd, Umax,
             ifelse(t<=tDownEnd, Umax - (Umax-Umin)*(t-tHoldEnd)/τDown, Umin)))
U = t -> Ubase(t) + noise[clamp(round(Int, t/Δt) + 1, 1, length(noise))]

# Time integration method for the dynamic solver
integrationMethod = GeneralizedAlpha(ρ∞=0.9)

# Mesh (defines number of elements): :nominal or :refined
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
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(mesh=mesh)

# Airspeed range for flutter problem [m/s]
URange = collect(0.5:0.5:90)

# Number of modes for flutter computation
nModes = 3

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = 70

# Set system solver options for dynamic problem
systemSolver = aeroSolver isa DynamicStallSolver ?
               create_NewtonRaphson(absTol=1e-7,displayStatus=false) :
               create_NLsolver(method=:newton,linesearch=false,displayStatus=false)

# Strain gauge coordinates (the spar cs is 60 x 2.25 mm)
x2SG = 50e-3/2      # chordwise position: close to LE
x3SG = 2.25e-3/2    # height: on top
SGelem,SGpos = mesh == :refined ? (3,"Near root") : (4,"1/4-span")

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Case ID
idString = string("Theta", round(rad2deg(θ),digits=1), "_Umin", Umin, "_Umax", Umax, "_tauUp", τUp, "_tauDown", τDown, "_", aeroSolver.name, "_" , String(mesh), "_mesh", "_μWing", μWing, "_μRod", μRod)

# Set paths
relPath = "/dev/Pazy/S0/outputs/S0AirspeedSweepUpDown"
absPath = string(pwd(),relPath)
mkpath(absPath)

## --- Solve flutter problem ---
println("Solving flutter problem")

# Initialize outputs
flutterProblem = Array{EigenProblem}(undef,length(URange))
eigensols = Array{EigenSolution}(undef,length(URange))
tipOOP_f = Array{Float64}(undef,length(URange))
tipAoA_f = Array{Float64}(undef,length(URange))
epsSG_f = Array{Float64}(undef,length(URange))

# Sweep airspeed
for (j,U) in enumerate(URange)
    # Model
    flutterModel,_ = create_Pazy(aeroSolver=aeroSolver,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,pitchAngle=θ,airspeed=U,μWing=μWing,μRod=μRod)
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
    epsSG_f[j] = (ϵ11SG_f .- κ2SG_f*x3SG .- κ3SG_f*x2SG)
end

# Apply mode tracking
freqs,damps,_ = mode_tracking(eigensols)

# Get frequencies and dampings of oscillatory modes
freqsOsc,dampsOsc,_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(1), fmax=Hz2rads(50), maxTracks=nModes, dropOutsideBounds=true)

# Flutter onset and offset speeds, frequencies and kinematics
flutterOnsetSpeeds,flutterOnsetFreqs,_,flutterOnsetTipOOPs,flutterOnsetTipAoAs,flutterOnsetEpss,flutterOffsetSpeeds,flutterOffsetFreqs = find_flutter(URange,freqsOsc,dampsOsc,tipOOP_f,tipAoA_f,epsSG_f)
if !isempty(flutterOnsetSpeeds)
    flutterOnsetSpeed = flutterOnsetSpeeds[1]
    flutterOnsetFreq = flutterOnsetFreqs[1]
    flutterOnsetTipOOP = flutterOnsetTipOOPs[1]
    flutterOnsetTipAoA = flutterOnsetTipAoAs[1]
    flutterOnsetEps = flutterOnsetEpss[1]
    println("Flutter onset speed = $(round(flutterOnsetSpeed,digits=1)) m/s, frequency = $(round(rads2Hz(flutterOnsetFreq),digits=1)) Hz, tip OOP = $(round(flutterOnsetTipOOP/L*100,digits=1))% semispan, tip AoA = $(round(rad2deg(flutterOnsetTipAoA),digits=1)) deg, 1/6-span strains = $(round(Int,flutterOnsetEps*1e6)) microns")
else
    println("Flutter not found")
end
if !isempty(flutterOffsetSpeeds)
    flutterOffsetSpeed = flutterOffsetSpeeds[1]
    flutterOffsetFreq = flutterOffsetFreqs[1]
    println("Flutter offset speed = $(round(flutterOffsetSpeed,digits=1)) m/s, frequency = $(round(rads2Hz(flutterOffsetFreq),digits=1)) Hz")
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
savefig(plt_Vgf,string(absPath,"/S0$(rodModel)AirspeedSweepUpDown_",idString,"_Vgf.pdf"))

## --- Solve dynamic problem ---
println("Solving dynamic problem")

# Model
dynModel,_ = create_Pazy(aeroSolver=aeroSolver,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,pitchAngle=θ,airspeed=U,tipLossFunctionIsAirspeedDependent=true,μWing=μWing,μRod=μRod)

# Create and solve steady problem for initial airspeed
steadyProblem = create_SteadyProblem(model=dynModel)
solve!(steadyProblem)

# Create and solve dynamic problem
# Quantities saved at each probed time step (instead of tracking the full solution): tip angle of attack and OOP displacement, and the strains and curvatures at the strain gauge element
probes = (
    tipAoA = elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
    tipOOP = elements -> -elements[nElem].state.nodal.u2[1],
    ϵ11SG = elements -> elements[SGelem].state.midpoint.γ[1],
    κ2SG = elements -> elements[SGelem].state.midpoint.κ[2],
    κ3SG = elements -> elements[SGelem].state.midpoint.κ[3],
)

dynamicProblem = create_DynamicProblem(model=dynModel,integrationMethod=integrationMethod,finalTime=tf,Δt=Δt,systemSolver=systemSolver,x0=steadyProblem.systemArrays.x,trackingTimeSteps=false,probes=probes,probesFrequency=probesFrequency)
solve!(dynamicProblem)

# Unpack numerical solution
sol = dynamicProblem.solutionHistory
t = sol.tProbes
tipAoA = sol.probes[:tipAoA]
tipOOP = sol.probes[:tipOOP]
ϵ11SG = sol.probes[:ϵ11SG]
κ2SG = sol.probes[:κ2SG]
κ3SG = sol.probes[:κ3SG]
eps_SG = ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG

# Phase indices (upsweep: t ≤ τ; downsweep: tHoldEnd ≤ t ≤ tDownEnd)
iUp = findall(ti -> ti <= tUpEnd, t)
iDown = findall(ti -> tHoldEnd <= ti <= tDownEnd, t)

# Flutter indices along the time history (onset on upsweep, offset on downsweep)
jFup = findfirst(ti -> ti <= tUpEnd && U(ti) >= flutterOnsetSpeed, t)
jFdown = findfirst(ti -> tHoldEnd <= ti <= tDownEnd && U(ti) <= flutterOffsetSpeed, t)
flutterIdx = filter(!isnothing, [jFup, jFdown])

## Plots
# Animation
# anim = plot_dynamic_deformation(dynamicProblem,follow=:basisA,plotFrequency=round(Int,1e-2/Δt),fps=24,plotLimits=([-L/2,L/2],[-L/2,L/2],[0,L]),save=true,savePath=string(relPath,"/S0$(rodModel)AirspeedSweepUpDown_",idString,"_deformation.gif"),displayProgress=true)
# display(anim)

# Plot configurations
showAirspeedInPlots = true
interactivePlots = true
colors = cgrad(:rainbow, 2, categorical=true)
epsColors = cgrad(:rainbow, 5, categorical=true)
ts = 10
fs = 16
lfs = 8
lw = 2
ms = 6
msw = 1
fftWindow = 2^11
fftOverlap = 0.5
if interactivePlots
    plotlyjs()
else
    gr()
end

# Airspeed
plt_U = plot(xlabel="Time [s]", ylabel="Airspeed [m/s]", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs))
plot!(t, U.(t), lw=lw, c=:black, label=false)
for jF in flutterIdx
    scatter!([t[jF]], [U(t[jF])], marker=:circle, ms=ms, msw=msw, mc=:white, msc=:red, label=false)
end
display(plt_U)
savefig(string(absPath,"/S0$(rodModel)AirspeedSweepUpDown_",idString,"_U.pdf"))

# Tip OOP displacement
plt_tipOOP = plot(xlabel="Time [s]", ylabel="Tip OOP disp. [% semispan]", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, tipOOP./L*100, lw=lw, c=colors[1], label=false)
for jF in flutterIdx
    scatter!([t[jF]], [tipOOP[jF]]/L*100, marker=:circle, ms=ms, msw=msw, mc=:white, msc=:red, label=false)
end
if showAirspeedInPlots && !interactivePlots
    plt_tipOOP_twin = twinx(plt_tipOOP)
    plot!(plt_tipOOP_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t))
    plot!(plt_tipOOP_twin, t, U.(t), lw=lw, c=:black, label=false)
end
display(plt_tipOOP)
savefig(string(absPath,"/S0$(rodModel)AirspeedSweepUpDown_",idString,"_tipOOP.pdf"))

# Tip AoA
plt_tipAOA = plot(xlabel="Time [s]", ylabel="Tip angle of attack [deg]", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs))
plot!(t, rad2deg.(tipAoA), lw=lw, c=colors[1], label=false)
for jF in flutterIdx
    scatter!([t[jF]], rad2deg.([tipAoA[jF]]), marker=:circle, ms=ms, msw=msw, mc=:white, msc=:red, label=false)
end
if showAirspeedInPlots && !interactivePlots
    plt_tipAOA_twin = twinx(plt_tipAOA)
    plot!(plt_tipAOA_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t))
    plot!(plt_tipAOA_twin, t, U.(t), lw=lw, c=:black, label=false)
end
display(plt_tipAOA)
savefig(string(absPath,"/S0$(rodModel)AirspeedSweepUpDown_",idString,"_tipAoA.pdf"))

# Strains at the selected spanwise location
plt_eps = plot(xlabel="Time [s]", ylabel="$SGpos strains (\$\\mu\\epsilon\$)", xlims=[0,tf], tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, eps_SG*1e6, lw=lw, c=colors[1], label=false)
for jF in flutterIdx
    scatter!([t[jF]], [eps_SG[jF]]*1e6, marker=:circle, ms=ms, msw=msw, mc=:white, msc=:red, label=false)
end
if showAirspeedInPlots && !interactivePlots
    plt_eps_twin = twinx(plt_eps)
    plot!(plt_eps_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t))
    plot!(plt_eps_twin, t, U.(t), lw=lw, c=:black, label=false)
end
display(plt_eps)
savefig(string(absPath,"/S0$(rodModel)AirspeedSweepUpDown_",idString,"_eps.pdf"))

# Strains vs airspeed, upsweep and downsweep together
plt_eps_U = plot(xlabel="Airspeed [m/s]", ylabel="$SGpos strains (\$\\mu\\epsilon\$)", tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(U.(t[iUp]), eps_SG[iUp]*1e6, alpha=0.7, lw=lw, c=colors[1], label="Upsweep")
plot!(U.(t[iDown]), eps_SG[iDown]*1e6, alpha=0.7, lw=lw, c=colors[2], label="Downsweep")
if !isnothing(jFup)
    scatter!([U(t[jFup])], [eps_SG[jFup]*1e6], marker=:rtriangle, ms=ms, msw=msw, mc=:green, label="Flutter onset")
end
if !isnothing(jFdown)
    scatter!([U(t[jFdown])], [eps_SG[jFdown]*1e6], marker=:ltriangle, ms=ms, msw=msw, mc=:green, label="Flutter offset")
end
display(plt_eps_U)
savefig(string(absPath,"/S0$(rodModel)AirspeedSweepUpDown_",idString,"_epsAirspeed.pdf"))

# 1/6-span strains spectrograms for each airspeed phase
phases = [("Upsweep", iUp, flutterOnsetFreq), 
          ("Downsweep", iDown, flutterOffsetFreq)]
for (phaseName, iPhase, fFlutter) in phases
    tPhase = t[iPhase] .- t[iPhase[1]]
    f_eps, t_eps, S_eps = spectrogram(tPhase, eps_SG[iPhase]*1e6; window=fftWindow, overlap=fftOverlap)
    U_eps = U.(t_eps .+ t[iPhase[1]])
    sortIdx = sortperm(U_eps)
    Uext = [minimum(U_eps), maximum(U_eps)]
    plt_eps_spectrum = heatmap(U_eps[sortIdx], f_eps, S_eps[:,sortIdx]; ylims=[0,100], title="1/6-span strains spectrogram ($phaseName)", xlabel="Airspeed [m/s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
    if !isnan(fFlutter)
        for k in 1:3
            plot!(Uext, k*rads2Hz(fFlutter)*[1,1], ls=:dash, c=:black, lw=lw, label=false)
        end
    end
    display(plt_eps_spectrum)
    savefig(string(absPath,"/S0$(rodModel)AirspeedSweepUpDown_",idString,"_epsSpectrogram_",phaseName,".pdf"))
end

println("Finished S0AirspeedSweepUpDown.jl")