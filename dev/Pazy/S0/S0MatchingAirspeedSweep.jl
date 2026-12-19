using AeroBeams, LinearInterpolations, JLD2

# Test (available: ID1008_v1, ID1008_v2, ID1009; reference data in test/referenceData/PazyS0)
testName = "ID1008_v1"

# Part of the test to be run: :full (speed-up, AoA change and speed-down), :up (speed-up only) or :down (speed-down only)
runPart = :full

# Mesh: :nominal or :refined
mesh = :refined

# Time variables [s] and frequency of time steps in which the probed quantities are saved
Δt = 1e-4
probesFrequency = 1

# Time integration method
ρGenα = 0.8
integrationMethod = GeneralizedAlpha(ρ∞=ρGenα)

# Flag to smooth airspeed signal and corresponding moving average window
smoothAirspeedSignal = false
smoothingWindow = Int(5e2)

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Structural damping coefficients for the wing and wingtip rod
μWing = 0e-6
μRod = 0e-5

# Aerodynamic solver
aeroSolver = Indicial()

# Set system solver options
systemSolver = aeroSolver isa DynamicStallSolver ?
               create_NewtonRaphson(absTol=1e-7,displayStatus=false,parallel=true) :
               create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x2SG_TE = -50e-3/2   # x2-position: on TE
x3SG = 2.25e-3/2     # x3-position: on top

# Strain gauge used in the comparisons, and the element whose midpoint (where strains are computed) is closest to it: g7 (element 4, 24.3% of the semispan) for the :nominal mesh, g2 (element 3, 8.7%) for the :refined mesh
gaugeNumber,SGelem,SGpos = mesh == :refined ? (2,3,"Near root") : (7,4,"1/4-span")
gaugeName = "g" * string(gaugeNumber)

# Case ID
idString = testName * "_" * string(mesh) * "mesh_" * aeroSolver.name * "_" * string(runPart)

# Load reference data
data = load(pkgdir(AeroBeams)*"/test/referenceData/PazyS0/"*testName*".jld2")

# Test-specific times [s] and root AoAs [deg]: the speed-up part ends at tUpEnd and the speed-down part starts at tDownStart. The root AoA is constant within each level of AoAs, and changes at tAoAChanges, where the measured AoA crosses the midpoint between consecutive levels. In ID1008_v1, the level of 4 deg is the accidental reduction of the AoA
if testName == "ID1008_v1"
    tUpEnd, tDownStart = 42, 48
    AoAs = [data["aoa_start"], 4, data["aoa_end"]]
    tAoAChanges = [44.6, 46.5]
elseif testName == "ID1008_v2"
    tUpEnd, tDownStart = 38, 43
    AoAs = [data["aoa_start"], data["aoa_end"]]
    tAoAChanges = [38.6]
elseif testName == "ID1009"
    tUpEnd, tDownStart = 42, 42
    AoAs = [data["aoa_start"]]
    tAoAChanges = Float64[]
else
    error("testName must be ID1008_v1, ID1008_v2 or ID1009")
end

# Test time
t_exp = data["t"]
t0 = t_exp[1]
tEnd = t_exp[end]

# Initial and final times [s] and root AoAs [deg] of each dynamic problem, which are continued one from the other
if runPart == :full
    segmentBounds = [t0; tAoAChanges; tEnd]
    initialTimes = segmentBounds[1:end-1]
    finalTimes = segmentBounds[2:end]
    segmentAoAs = AoAs
elseif runPart == :up
    initialTimes = [t0]
    finalTimes = [tUpEnd]
    segmentAoAs = [AoAs[1]]
elseif runPart == :down
    initialTimes = [tDownStart]
    finalTimes = [tEnd]
    segmentAoAs = [AoAs[end]]
else
    error("runPart must be :full, :up or :down")
end
θs = deg2rad.(segmentAoAs)
runWindow = [initialTimes[1], finalTimes[end]]

# Experimental airspeed [m/s], smoothed if applicable, and its profile (interpolated linearly between experimental time steps, constant outside)
U_exp = data["V"]
U_exp = smoothAirspeedSignal ?
        moving_average(U_exp,smoothingWindow) :
        U_exp
Uprofile = t -> LinearInterpolations.interpolate(t_exp, U_exp, clamp(t,t_exp[1],t_exp[end]))

# Experimental strains [µε] of the selected gauge (the experimental strains have the opposite sign of the model, as in S0PitchRange.jl)
gaugeCol = findfirst(==(gaugeNumber), data["strain_gauges"])
@assert data[mesh == :refined ? "strain_element_refined" : "strain_element_nominal"][gaugeCol] == SGelem
gauge_eps_LE_exp = -data["strain_LE"][:,gaugeCol]
gauge_eps_TE_exp = -data["strain_TE"][:,gaugeCol]

# Experimental tip OOP displacement [mm] and tip twist [deg], both valid only until tip_valid_until
t_cam_exp = data["t_cam"]
tip_disp_exp = data["tip_disp"][:,3]
tip_twist_exp = data["twist"]

# Experimental flutter onset and offset (time [s] and airspeed [m/s]), where they were identified
flutterOnIdx = findall(isfinite, data["flutter_t_on"])
flutterOnset_t_exp = data["flutter_t_on"][flutterOnIdx]
flutterOnset_U_exp = data["flutter_V"][flutterOnIdx]
flutterOffIdx = findall(isfinite, data["flutter_t_offset"])
if length(flutterOffIdx) == 1
    push!(flutterOffIdx, length(t_exp))
    flutterOffset_t_exp = [data["flutter_t_offset"][flutterOffIdx[1]], t_exp[end]]
    flutterOffset_U_exp = [data["flutter_V_offset"][flutterOffIdx[1]], Uprofile(t_exp[end])]
else
    flutterOffset_t_exp = data["flutter_t_offset"][flutterOffIdx]
    flutterOffset_U_exp = data["flutter_V_offset"][flutterOffIdx]
end

# Display configuration
println("Test $testName, $runPart: AoAs = $(round.(segmentAoAs,digits=2)) deg, runtime from $(round(runWindow[1],digits=1)) to $(round(runWindow[2],digits=1)) s, airspeed ranging from $(round(minimum(U_exp),digits=1)) to $(round(maximum(U_exp),digits=1)) m/s")

# Geometric properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(mesh=mesh)

# Model for a given root AoA [rad] and airspeed. The root pitch angle is kept null and the AoA is set through the flight direction, with the tip loss evaluated at the AoA
flightDirection(θ) = [sin(θ),cos(θ),0]
create_dynamic_model(θ,U) = first(create_Pazy(aeroSolver=aeroSolver,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,pitchAngle=0,flightDirection=flightDirection(θ),tipLossPitchAngle=θ,airspeed=U,tipLossFunctionIsAirspeedDependent=true,μWing=μWing,μRod=μRod))

## Flutter analysis for each root AoA of the run
# Find flutter speed of each AoA
URangeFlutter = vcat(1e-3,1:1:70)
nModes = 3
flutterAoAs = unique(segmentAoAs)
freqsOsc = Array{Matrix{Float64}}(undef,length(flutterAoAs))
dampsOsc = Array{Matrix{Float64}}(undef,length(flutterAoAs))
flutterOnsetSpeeds = Vector{Float64}(undef,length(flutterAoAs))
flutterOffsetSpeeds = Vector{Float64}(undef,length(flutterAoAs))
for (k,AoA) in enumerate(flutterAoAs)
    θ = deg2rad(AoA)
    println("Evaluating flutter at AoA = $(round(AoA,digits=2)) deg")
    eigenModel = first(create_Pazy(aeroSolver=aeroSolver,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,pitchAngle=0,flightDirection=flightDirection(θ),tipLossPitchAngle=θ,μWing=μWing,μRod=μRod))
    eigensols = Array{EigenSolution}(undef,length(URangeFlutter))
    x0 = zeros(0)
    for (j,U) in enumerate(URangeFlutter)
        update_v_A!(eigenModel; v_A=U*flightDirection(θ))
        problem = create_EigenProblem(model=eigenModel,eigenmethod=aeroSolver isa DynamicStallSolver ? :fulldecomp : :krylovkit,nev=65,x0=x0)
        solve!(problem)
        eigensols[j] = problem.eigensolution
        x0 = problem.systemArrays.x
    end
    freqs,damps,_ = mode_tracking(eigensols)
    freqsOsc[k],dampsOsc[k],_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(1), fmax=Hz2rads(50), maxTracks=nModes, dropOutsideBounds=true)
    onsetSpeeds,onsetFreqs,_,offsetSpeeds,offsetFreqs,_ = find_flutter(URangeFlutter,freqsOsc[k],dampsOsc[k])
    if !isempty(onsetSpeeds)
        flutterOnsetSpeeds[k] = onsetSpeeds[1]
        println("Flutter onset: $(round(onsetSpeeds[1],digits=2)) m/s, $(round(rads2Hz(onsetFreqs[1]),digits=1)) Hz")
    else
        flutterOnsetSpeeds[k] = NaN
        println("Flutter onset: not found")
    end
    if !isempty(offsetSpeeds)
        flutterOffsetSpeeds[k] = offsetSpeeds[1]
        println("Flutter offset: $(round(offsetSpeeds[1],digits=2)) m/s, $(round(rads2Hz(offsetFreqs[1]),digits=1)) Hz")
    else
        flutterOffsetSpeeds[k] = NaN
        println("Flutter offset: not found")
    end
end

## Dynamic analysis
println("Solving dynamic problems")

# Quantities saved at each probed time step
probes = (
    tipAoA = elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
    tipOOP = elements -> -elements[nElem].state.nodal.u2[1],
    tipTwist = elements -> twist_angle(elements[nElem].state.nodal.p2_b),
    ϵ11SG = elements -> elements[SGelem].state.midpoint.γ[1],
    κ2SG = elements -> elements[SGelem].state.midpoint.κ[2],
    κ3SG = elements -> elements[SGelem].state.midpoint.κ[3],
)

# Steady problem for the initial airspeed and root AoA
steadyProblem = create_SteadyProblem(model=create_dynamic_model(θs[1],Uprofile(initialTimes[1])))
solve!(steadyProblem)

# Solve the dynamic problem of each root AoA, each one continuing from the last point of the previous
dynamicProblem = Array{DynamicProblem}(undef,length(θs))
for (k,θ) in enumerate(θs)
    println("Solving dynamic problem for AoA = $(round(segmentAoAs[k],digits=2)) deg")
    dynModel = create_dynamic_model(θ,Uprofile)
    x0 = k == 1 ? steadyProblem.systemArrays.x : dynamicProblem[k-1].systemArrays.x
    refDynamicProblem = k == 1 ? nothing : dynamicProblem[k-1]
    dynamicProblem[k] = create_DynamicProblem(model=dynModel,integrationMethod=integrationMethod,initialTime=initialTimes[k],finalTime=finalTimes[k],Δt=Δt,systemSolver=systemSolver,x0=x0,refDynamicProblem=refDynamicProblem,trackingTimeSteps=false,probes=probes,probesFrequency=probesFrequency)
    solve!(dynamicProblem[k])
end

# Unpack numerical solution (skipping the initial sample of each continuation problem to avoid duplicated time points)
sols = [problem.solutionHistory for problem in dynamicProblem]
idx = [k == 1 ? (1:sols[k].probesIndex-1) : (2:sols[k].probesIndex-1) for k in eachindex(sols)]
t = vcat([sols[k].tProbes[idx[k]] for k in eachindex(sols)]...)
get_probe(name) = vcat([sols[k].probes[name][idx[k]] for k in eachindex(sols)]...)
tipAoA = get_probe(:tipAoA)
tipOOP = get_probe(:tipOOP)
tipTwist = get_probe(:tipTwist)
ϵ11SG = get_probe(:ϵ11SG)
κ2SG = get_probe(:κ2SG)
κ3SG = get_probe(:κ3SG)
SGEpsLE = (ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_LE)
SGEpsTE = (ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_TE)

# Root AoA over time [deg]
rootAoA = [segmentAoAs[findlast(initialTimes .<= ti)] for ti in t]

# First time at which a condition over the time vector holds, or NaN if it is never met
firstTime(t, condition) = (i = findfirst(condition); isnothing(i) ? NaN : t[i])

# Flutter onset and offset times
flutterOnsetTimes = length(segmentAoAs) == 1 ? 
    [
        firstTime(t, Uprofile.(t) .>= flutterOnsetSpeeds[1]), 
        firstTime(t, (t .> tUpEnd) .& (Uprofile.(t) .<= flutterOffsetSpeeds[1]))
    ] : 
    [
        firstTime(t, Uprofile.(t) .>= flutterOnsetSpeeds[1]), 
        firstTime(t, (t .> finalTimes[1]) .& (Uprofile.(t) .<= flutterOffsetSpeeds[1]))
    ]
flutterOffsetTimes = length(segmentAoAs) == 1 ? 
    [
        firstTime(t, Uprofile.(t) .>= flutterOffsetSpeeds[1]), 
        firstTime(t, (t .> tUpEnd) .& (Uprofile.(t) .<= flutterOnsetSpeeds[1]))
    ] : 
    [
        firstTime(t, Uprofile.(t) .>= flutterOffsetSpeeds[1]), 
        firstTime(t, (t .> finalTimes[1]) .& (Uprofile.(t) .<= flutterOnsetSpeeds[end]))
    ]

## Plots
# Set paths
relPath = "/dev/Pazy/S0/outputs/S0MatchingAirspeedSweep"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Plot configurations
showTitle = true
showAirspeedInPlots = true
interactivePlots = false
savePlots = true
colors = cgrad(:rainbow, 3, categorical=true)
ts = 10
fs = 14
lfs = 10
lw = 2
ms = 4
msw = 1
αLin = 0.5
αShade = 0.15
windowFFT = 2^14
lsExp = :solid
lsAoA = [:solid, :dash, :dot]
if interactivePlots
    plotlyjs()
else
    gr()
end

# Title
title = showTitle ?
        "$testName, $(mesh) mesh, $runPart" :
        ""

# Airspeed in a twin axis of the plot
function add_airspeed_twin!(plt)
    plt_twin = twinx(plt)
    plot!(plt_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=runWindow)
    plot!(plt_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
end

# Flutter speed-frequency and speed-damping of each AoA
plt_Vf = plot(ylabel="Frequency [Hz]", xlims=extrema(URangeFlutter), ylims=[0,50], xticks=vcat(0:10:70), tickfont=font(ts), guidefont=font(fs))
plt_Vg = plot(xlabel="Airspeed [m/s]", ylabel="Damping Ratio", xlims=extrema(URangeFlutter), ylims=[-0.1,0.05], xticks=vcat(0:10:70), tickfont=font(ts), guidefont=font(fs))
plot!(plt_Vg, URangeFlutter, zeros(length(URangeFlutter)), c=:black, lw=lw, ls=:dash, label=false)
for (k,AoA) in enumerate(flutterAoAs), mode in 1:nModes
    plot!(plt_Vf, URangeFlutter, rads2Hz.(freqsOsc[k][mode,:]), c=colors[k], lw=lw, label=mode == 1 ? "\$\\theta\$ = $(round(AoA,digits=2))°" : false)
    plot!(plt_Vg, URangeFlutter, dampsOsc[k][mode,:]./freqsOsc[k][mode,:], c=colors[k], lw=lw, label=false)
end
plt_Vgf = plot(plt_Vf,plt_Vg, layout=(2,1))
display(plt_Vgf)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_Vgf.pdf"))

# Airspeed and root AoA
plt_U = plot(xlabel="Time [s]", ylabel="Airspeed [m/s]", title=title, xlims=runWindow, tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=:bottom)
if smoothAirspeedSignal
    plot!(t_exp, data["V"], lw=lw, c=:blue, alpha=α, label="Airspeed")
end
plot!(t, Uprofile.(t), lw=lw, c=:black, label="Airspeed")
if showAirspeedInPlots
    plot!([], [], lw=lw, c=:red, label="Root pitch angle")
    plt_U_twin = twinx(plt_U)
    plot!(plt_U_twin, ylabel="Root pitch angle [deg]", tickfont=font(ts), guidefont=font(fs), ylims=[3,7.1], yticks=[3,5,7], xlims=runWindow)
    plot!(plt_U_twin, t, rootAoA, lw=lw, c=:red, label=false)
end
vspan!([flutterOnset_t_exp[1], flutterOffset_t_exp[1]], color=colors[2], alpha=αShade, label="Exp. flutter region")
vspan!([flutterOnset_t_exp[2], flutterOffset_t_exp[2]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[1], flutterOffsetTimes[1]], color=colors[1], alpha=αShade, label="Num. flutter region")
vspan!([flutterOnsetTimes[2], flutterOffsetTimes[2]], color=colors[1], alpha=αShade, label=false)
display(plt_U)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_U.pdf"))

# Tip OOP displacement
plt_tipOOP = plot(xlabel="Time [s]", ylabel="Tip OOP disp. [% semispan]", title=title, xlims=runWindow, tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, tipOOP/L*100, lw=lw, c=colors[1], alpha=αLin, label="AeroBeams")
plot!(t_cam_exp, tip_disp_exp*1e-3*100/L, lw=lw, ls=lsExp, c=colors[2], alpha=αLin, label="Exp.")
vspan!([flutterOnset_t_exp[1], flutterOffset_t_exp[1]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnset_t_exp[2], flutterOffset_t_exp[2]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[1], flutterOffsetTimes[1]], color=colors[1], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[2], flutterOffsetTimes[2]], color=colors[1], alpha=αShade, label=false)
showAirspeedInPlots && add_airspeed_twin!(plt_tipOOP)
display(plt_tipOOP)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_tipOOP.pdf"))

# Tip twist
plt_tipTwist = plot(xlabel="Time [s]", ylabel="Tip twist [deg]", title=title, xlims=runWindow, tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, tipTwist, lw=lw, c=colors[1], alpha=αLin, label="AeroBeams")
plot!(t_cam_exp, tip_twist_exp, lw=lw, ls=lsExp, c=colors[2], alpha=αLin, label="Exp.")
vspan!([flutterOnset_t_exp[1], flutterOffset_t_exp[1]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnset_t_exp[2], flutterOffset_t_exp[2]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[1], flutterOffsetTimes[1]], color=colors[1], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[2], flutterOffsetTimes[2]], color=colors[1], alpha=αShade, label=false)
showAirspeedInPlots && add_airspeed_twin!(plt_tipTwist)
display(plt_tipTwist)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_tipTwist.pdf"))

# Tip AoA
plt_tipAOA = plot(xlabel="Time [s]", ylabel="Tip angle of attack [deg]", title=title, xlims=runWindow, tickfont=font(ts), guidefont=font(fs))
plot!(t, rad2deg.(tipAoA), lw=lw, c=colors[1], alpha=αLin, label="AeroBeams")
vspan!([flutterOnsetTimes[1], flutterOffsetTimes[1]], color=colors[1], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[2], flutterOffsetTimes[2]], color=colors[1], alpha=αShade, label=false)
showAirspeedInPlots && add_airspeed_twin!(plt_tipAOA)
display(plt_tipAOA)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_tipAoA.pdf"))

# Selected strain gauge LE strains
plt_SGEpsLE = plot(xlabel="Time [s]", ylabel="$SGpos LE strains (\$\\mu\\varepsilon\$)", title=title, xlims=runWindow, tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, SGEpsLE*1e6, lw=lw, c=colors[1], alpha=αLin, label="AeroBeams")
plot!(t_exp, gauge_eps_LE_exp, lw=lw, ls=lsExp, c=colors[2], alpha=αLin, label="Exp.")
vspan!([flutterOnset_t_exp[1], flutterOffset_t_exp[1]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnset_t_exp[2], flutterOffset_t_exp[2]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[1], flutterOffsetTimes[1]], color=colors[1], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[2], flutterOffsetTimes[2]], color=colors[1], alpha=αShade, label=false)
showAirspeedInPlots && add_airspeed_twin!(plt_SGEpsLE)
display(plt_SGEpsLE)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsLE.pdf"))

# Selected strain gauge TE strains
plt_SGEpsTE = plot(xlabel="Time [s]", ylabel="$SGpos TE strains (\$\\mu\\varepsilon\$)", title=title, xlims=runWindow, tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, SGEpsTE*1e6, lw=lw, c=colors[1], alpha=αLin, label="AeroBeams")
plot!(t_exp, gauge_eps_TE_exp, lw=lw, ls=lsExp, c=colors[2], alpha=αLin, label="Exp.")
vspan!([flutterOnset_t_exp[1], flutterOffset_t_exp[1]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnset_t_exp[2], flutterOffset_t_exp[2]], color=colors[2], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[1], flutterOffsetTimes[1]], color=colors[1], alpha=αShade, label=false)
vspan!([flutterOnsetTimes[2], flutterOffsetTimes[2]], color=colors[1], alpha=αShade, label=false)
showAirspeedInPlots && add_airspeed_twin!(plt_SGEpsTE)
display(plt_SGEpsTE)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTE.pdf"))

# Selected gauge TE strains spectrograms, simulation and experiment
f_gEps, t_gEps, S_gEps = spectrogram(t, SGEpsTE*1e6, window=windowFFT)
tt = title * ", " * gaugeName
idxF = findall(f_gEps .<= 100)
plt_gEps_spectrum = heatmap(t_gEps .+ t[1], f_gEps[idxF], S_gEps[idxF, :]; xlims=runWindow, title=tt, xlabel="Time [s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
display(plt_gEps_spectrum)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTESpectrogram.pdf"))

f_gEps_exp, t_gEps_exp, S_gEps_exp = spectrogram(t_exp, gauge_eps_TE_exp, window=2^11)
tt = title * ", " * gaugeName * " Exp."
plt_gEps_spectrum_exp = heatmap(t_gEps_exp .+ t_exp[1], f_gEps_exp, S_gEps_exp; ylims=[0,100], xlims=runWindow, clims=(-25,135), title=tt, xlabel="Time [s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
display(plt_gEps_spectrum_exp)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTESpectrogram_exp.pdf"))

# PSD of the selected gauge TE strains over the run
expRunIdx = runWindow[1] .<= t_exp .<= runWindow[2]
f_sim, _, psd_sim = get_FFT_and_PSD(t, SGEpsTE*1e6; removeBias=true)
f_exp, _, psd_exp = get_FFT_and_PSD(t_exp[expRunIdx], gauge_eps_TE_exp[expRunIdx]; removeBias=true)
tt = title * ", " * gaugeName * " [" * string(round(runWindow[1],digits=1)) * " - " * string(round(runWindow[2],digits=1)) * " s]"
plt_gEps_psd = plot(title=tt, xlabel="Frequency [Hz]", ylabel="Strain PSD [dB]\n(ref. 1 \$\\mu\\varepsilon^2\$/Hz)", xlims=[0,100], ylims=[-40,80], tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=:topright)
plot!(f_exp, 10*log10.(psd_exp); lw=lw, c=colors[2], alpha=αLin, label="Exp.")
plot!(f_sim, 10*log10.(psd_sim); lw=lw, c=colors[1], alpha=αLin, label="AeroBeams")
display(plt_gEps_psd)
savePlots && savefig(string(absPath,"/S0$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTEPSD.pdf"))

println("Finished S0MatchingAirspeedSweep.jl")