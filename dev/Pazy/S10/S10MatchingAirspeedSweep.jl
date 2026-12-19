using AeroBeams, LinearInterpolations, JLD2

# Reference data ID (available: 4021, 4022, 4023, 4024, 4031, 4032, 4033, 4034, 4035, 4303, 4306, 4307, 5206, 5208, 5209)
refID = 5209

# Angle of sweep [rad]
Λ = deg2rad(10)

# Flag to smooth airspeed signal and corresponding moving average window
smoothAirspeedSignal = true
smoothingWindow = Int(5e2)

# Time integration method
ρGenα = 0.8
integrationMethod = GeneralizedAlpha(ρ∞=ρGenα)

# Mesh: :nominal or :refined
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Flag to not model different FPS settings
overrideFPS = false

# Structural damping coefficients for the wing and wingtip rod
μWing = 2e-5
μRod = 1e-4

# Aerodynamic solver
aeroSolver = Indicial()

# Time variables [s]
Δt = 1e-4
probesFrequency = 1

# Set system solver options
systemSolver = aeroSolver isa DynamicStallSolver ?
               create_NewtonRaphson(absTol=1e-7,displayStatus=false,parallel=true) :
               create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x2SG_TE = -50e-3/2   # x2-position: on TE
x3SG = 2.25e-3/2     # x3-position: on top

# Strain gauge used in the comparisons, and the element whose midpoint (where strains are computed) is closest to it: g7 (≈40% of the semispan) for the :refined mesh, g10 (≈60%) for the :nominal mesh
gaugeName,SGelem,gaugeSpanPct = mesh == :refined ? 
                                ("g7",12,40) : 
                                ("g10",9,60)

# Gyroscope axes: axis 1 measures the rotation rate about the chord (bending slope rate) and axis 2 about the span (torsion rate). Their signs are not known (flipping one axis shifts the phase between them by 180 deg)
gyroSigns = [-1,1]

# Window and step [s] of the sliding windows for the torsion-to-bending ratio of the rates at the flutter frequency, and minimum torsion amplitude [deg/s] for a window to be considered
phasorWindow = 1.0
phasorStep = 0.5
phasorMinAmp = 2.0

# Accelerometer axis shown in the comparisons (the normal axis, 3, is the one that senses the wing vibration)
accelAxis = 3

# Case ID
idString = "ID_" * string(refID) * "_" * string(mesh) * "mesh_" * aeroSolver.name * "_μWing" * string(μWing) * "_μRod" * string(μRod) * "_ρGenα" * string(ρGenα)

# Load reference data (https://zenodo.org/communities/technion_ae_lab/records?q=&l=list&p=1&s=10)
data = load(pkgdir(AeroBeams)*"/test/referenceData/PazyS10/ID_"*string(refID)*".jld2")
θ = data["aoa"]
tipMassConfig = contains(data["tip_weight_config"], "LE") ? :LE : :TE
fps = contains(data["tip_weight_config"], "Fixed") ? :none : 
      contains(data["tip_weight_config"], "Thicker") ? :thicker :
      :nominal
t_exp = data["t"]
t_240Hz_exp = data["t_cam"]
U_exp = data["V"]
root_eps_LE_exp = data["strain_LE_root"]
root_eps_TE_exp = data["strain_TE_root"]
gauge_eps_LE_exp = data["strain_LE_"*gaugeName]
gauge_eps_TE_exp = data["strain_TE_"*gaugeName]
tip_twist_exp = data["twist"]
tip_disp_exp = (data["tip_disp"][:,3])
t_imu_exp = data["t_imu"]
accel_exp = [data["accel_1"],data["accel_2"]]
accelRange = data["accel_range"]
accelPositions = data["accel_t"]
accelOffsets = data["accel_offset"]
gyro_exp = [data["gyro_1"],data["gyro_2"]]
gyroRange = data["gyro_range"]
gyroPositions = data["gyro_t"]

# Get tip masses and inertias for the current configuration (override FPS setting if applicable)
tipMasses, ηtipMasses, tipMassesInertias = pazy_fixed_tip_inertias(Λ=Λ, tipMassConfig=tipMassConfig, fps = overrideFPS ? :nominal : fps, beamWingtipRod=beamWingtipRod)

# Display configuration
println("ID $refID configuration: Λ=$(round(Int, rad2deg(Λ))) deg, θ=$(θ) deg, $(data["tip_weight_config"]),")
println("Runtime of $(round(t_exp[end]-t_exp[1],digits=1)) s, airspeed ranging from $(round(minimum(U_exp),digits=1)) to $(round(maximum(U_exp),digits=1)) m/s")

# Geometric properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(Λ=Λ,mesh=mesh)

# Smooth airspeed signal, if applicable
U_exp = smoothAirspeedSignal ? 
        moving_average(U_exp,smoothingWindow) : 
        U_exp

# Airspeed profile (interpolate linearly between experimental time steps, constant outside)
Uprofile = t -> LinearInterpolations.interpolate(t_exp, U_exp, clamp(t,t_exp[1],t_exp[end]))

## Flutter analysis
# Find flutter speed of configuration
URangeFlutter = vcat(1e-3,1:1:90)
nModes = 3
eigenModel,_ = create_Pazy(aeroSolver=aeroSolver,mesh=mesh,sweepAngle=Λ,pitchAngle=deg2rad(θ),tipMassConfig=tipMassConfig,fps=overrideFPS ? :nominal : fps,μWing=μWing,μRod=μRod,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias)
eigensols = Array{EigenSolution}(undef,length(URangeFlutter))
global x0 = zeros(0)
for (j,U) in enumerate(URangeFlutter)
    println("Evaluating flutter at U = $U m/s")
    update_v_A!(eigenModel; v_A=[0,U,0])
    problem = create_EigenProblem(model=eigenModel,eigenmethod=aeroSolver isa DynamicStallSolver ? :fulldecomp : :krylovkit,nev=65,x0=x0)
    solve!(problem)
    eigensols[j] = problem.eigensolution
    global x0 = problem.systemArrays.x
end
freqs,damps,_ = mode_tracking(eigensols)
freqsOsc,dampsOsc,_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(3.5), fmax=Hz2rads(100), maxTracks=nModes, dropOutsideBounds=true)
onsetSpeeds,onsetFreqs,onsetModes,offsetSpeeds,offsetFreqs,offsetModes = find_flutter(URangeFlutter,freqsOsc,dampsOsc)
if !isempty(onsetSpeeds)
    flutterOnsetSpeed = onsetSpeeds[1]
    flutterOnsetFreq = onsetFreqs[1]
    println("Flutter onset: $(round(flutterOnsetSpeed,digits=2)) m/s, $(round(rads2Hz(flutterOnsetFreq),digits=1)) Hz")
else
    println("Flutter onset: not found")
end
if !isempty(offsetSpeeds)
    flutterOffsetSpeed = offsetSpeeds[1]
    flutterOffsetFreq = offsetFreqs[1]
    println("Flutter offset: $(round(flutterOffsetSpeed,digits=2)) m/s, $(round(rads2Hz(flutterOffsetFreq),digits=1)) Hz")
else
    println("Flutter offset: not found")
end

# Plot flutter results
modeColors = cgrad(:rainbow, nModes, categorical=true)
ts = 10
fs = 14
lw = 2
gr()
plt_Vf = plot(ylabel="Frequency [Hz]", xlims=extrema(URangeFlutter), ylims=[0,50], xticks=vcat(0:10:90), tickfont=font(ts), guidefont=font(fs))
for mode in axes(freqsOsc,1)
    plot!(URangeFlutter, rads2Hz.(freqsOsc[mode,:]), c=modeColors[mode], lw=lw, label=false)
end
plt_Vg = plot(xlabel="Airspeed [m/s]", ylabel="Damping Ratio", xlims=extrema(URangeFlutter), ylims=[-0.1,0.05], xticks=vcat(0:10:90), tickfont=font(ts), guidefont=font(fs))
plot!(URangeFlutter, zeros(length(URangeFlutter)), c=:black, lw=lw, ls=:dash, label=false)
for mode in axes(dampsOsc,1)
    plot!(URangeFlutter, dampsOsc[mode,:]./freqsOsc[mode,:], c=modeColors[mode], lw=lw, label=false)
end
plt_Vgf = plot(plt_Vf,plt_Vg, layout=(2,1))
display(plt_Vgf)

# Load reference flutter frequency data (https://zenodo.org/records/19114860)
# Columns: root pitch [deg], normalized tip displacement [semispan], flutter speed [m/s], flutter frequency [Hz]
flutterOnset_ref, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS10/flutter_onset.csv", ','; header=true)
onset_LE = Float64.(flutterOnset_ref[flutterOnset_ref[:,1] .== "LE", 2:end])
onset_TE = Float64.(flutterOnset_ref[flutterOnset_ref[:,1] .== "TE", 2:end])
onset_exp = tipMassConfig == :LE ? onset_LE : onset_TE
flutterFreqExp = onset_exp[findfirst(≈(θ), onset_exp[:,1]), 4]

## Dynamic analysis
# Model for steady problem
steadyModel,_ = create_Pazy(aeroSolver=aeroSolver,mesh=mesh,sweepAngle=Λ,pitchAngle=deg2rad(θ),airspeed=U_exp[1],tipMassConfig=tipMassConfig,fps=overrideFPS ? :nominal : fps,μWing=μWing,μRod=μRod,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias)

# Create and solve steady problem for initial airspeed
steadyProblem = create_SteadyProblem(model=steadyModel)
solve!(steadyProblem)

# Model for dynamic problem
dynamicModel,_ = create_Pazy(aeroSolver=aeroSolver,mesh=mesh,sweepAngle=Λ,pitchAngle=deg2rad(θ),airspeed=Uprofile,tipLossFunctionIsAirspeedDependent=true,tipMassConfig=tipMassConfig,fps=overrideFPS ? :nominal : fps,μWing=μWing,μRod=μRod,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias)

# Specific force (acceleration minus gravity, resolved in the sensor axes) of an element, from its midpoint states and rates. At a midpoint, with V, Ω the sectional velocities, Vdot, Ωdot their rates (all in basis B), r the offset of the sensor from the reference axis, g the gravity and aA the acceleration of basis A due to the airspeed profile, the reading is f = Vdot + Ω×V + Ωdot×r + Ω×(Ω×r) - RR0'*(aA + g). Vdot+Ω×V is the acceleration of the reference axis. Differentiating the velocity compatibility F_V = RR0*V - v - ω×u - udot = 0 (ω = 0) gives the acceleration in basis A, uddot = RR0*(Vdot+Ω×V) - aA
function specific_force(state,r,aA,R0,gravity)
    V,Ω,p = state.midpoint.V,state.midpoint.Ω,state.midpoint.p
    Vdot,Ωdot = state.rates.Vdot,state.rates.Ωdot
    RR0 = rotation_tensor_WM(p)*R0
    return Vdot + cross(Ω,V) + cross(Ωdot,r) + cross(Ω,cross(Ω,r)) - RR0'*(aA+gravity)
end

# Elements of the main wing around a sensor position, and the weight of the second one in the linear interpolation of the readings at the midpoints of the elements (where the sectional variables are computed)
elementMidpoints = [element.geometry.x1 for element in dynamicModel.assemblyData.elements[1:nElem]]
function sensor_interpolation(x)
    e1 = findlast(elementMidpoints .<= x)
    e2 = e1 + 1
    return e1,e2,(x-elementMidpoints[e1])/(elementMidpoints[e2]-elementMidpoints[e1])
end
sensorAxes = [cos(Λ) sin(Λ) 0; sin(Λ) -cos(Λ) 0; 0 0 -1]
hU = 1e-4
accelA(t) = (Uprofile(t+hU)-Uprofile(t-hU))/(2hU) * [0,1,0]
gravity = dynamicModel.gravityVector

# Time of the time step being saved (the probes only receive the elements)
current_time() = dynamicProblem.time.timeVector[dynamicProblem.time.state.timeIndex]

# Accelerometer reading [g] along the axis accelAxis, at the position xA with offset from the reference axis
function accel_probe(xA,offset)
    e1,e2,w = sensor_interpolation(xA)
    r = [0,offset,0]
    return elements -> begin
        aA = accelA(current_time())
        f1 = specific_force(elements[e1].state,r,aA,elements[e1].geometry.R0,gravity)
        f2 = specific_force(elements[e2].state,r,aA,elements[e2].geometry.R0,gravity)
        (sensorAxes*((1-w)*f1+w*f2)/norm(gravity))[accelAxis]
    end
end

# Gyroscope reading [deg/s] along the axis 1 (about the chord, bending) or 2 (about the span, torsion): sectional angular velocity Ω (basis b) interpolated linearly between the midpoints of the two elements around the sensor and resolved in the sensor axes
function gyro_probe(xG,axis)
    e1,e2,w = sensor_interpolation(xG)
    component = axis == 1 ? 2 : 1
    return elements -> begin
        sensorΩ = sensorAxes*((1-w)*elements[e1].state.midpoint.Ω + w*elements[e2].state.midpoint.Ω)
        rad2deg(gyroSigns[axis]*sensorΩ[component])
    end
end

# Quantities saved at each probed time step (instead of tracking the full solution): tip angle of attack, OOP displacement and twist, strains and curvatures at the root and strain gauge elements, and the accelerometer and gyroscope readings
probesList = Pair{Symbol,Function}[
    :tipAoA => elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
    :tipOOP => elements -> -elements[nElem].state.nodal.u2[1],
    :tipTwist => elements -> twist_angle(elements[nElem].state.nodal.p2_b),
    :ϵ11Root => elements -> elements[1].state.midpoint.γ[1],
    :κ2Root => elements -> elements[1].state.midpoint.κ[2],
    :κ3Root => elements -> elements[1].state.midpoint.κ[3],
    :ϵ11SG => elements -> elements[SGelem].state.midpoint.γ[1],
    :κ2SG => elements -> elements[SGelem].state.midpoint.κ[2],
    :κ3SG => elements -> elements[SGelem].state.midpoint.κ[3],
]
for (k,(xA,offset)) in enumerate(zip(accelPositions,accelOffsets))
    push!(probesList, Symbol("accel",k) => accel_probe(xA,offset))
end
for (k,xG) in enumerate(gyroPositions), axis in 1:2
    push!(probesList, Symbol("gyro",k,"Axis",axis) => gyro_probe(xG,axis))
end
probes = (; probesList...)

# Create and solve dynamic problem
dynamicProblem = create_DynamicProblem(model=dynamicModel,integrationMethod=integrationMethod,initialTime=t_exp[1],finalTime=t_exp[end],Δt=Δt,systemSolver=systemSolver,x0=steadyProblem.systemArrays.x,trackingTimeSteps=false,probes=probes,probesFrequency=probesFrequency)
solve!(dynamicProblem)

# Unpack numerical solution
sol = dynamicProblem.solutionHistory
iConv = sol.probesIndex - 1
t = sol.tProbes[1:iConv]
probeValues(name) = sol.probes[name][1:iConv]
tipAoA = probeValues(:tipAoA)
tipOOP = probeValues(:tipOOP)
tipTwist = probeValues(:tipTwist)
ϵ11Root = probeValues(:ϵ11Root)
κ2Root = probeValues(:κ2Root)
κ3Root = probeValues(:κ3Root)
rootEpsLE = (ϵ11Root .- κ2Root*x3SG .- κ3Root*x2SG_LE)
rootEpsTE = (ϵ11Root .- κ2Root*x3SG .- κ3Root*x2SG_TE)
ϵ11SG = probeValues(:ϵ11SG)
κ2SG = probeValues(:κ2SG)
κ3SG = probeValues(:κ3SG)
SGEpsLE = (ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_LE)
SGEpsTE = (ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_TE)

# Accelerometer readings (acceleration minus gravity, resolved in the sensor axes) at the positions of the experiment, with only the axis accelAxis saved; the other columns are kept as NaN
accelSim = [(reading = fill(NaN,length(t),3); reading[:,accelAxis] = probeValues(Symbol("accel",k)); reading) for k in eachindex(accelPositions)]

# Gyroscope readings [deg/s]: columns are axis 1 (about the chord, bending) and axis 2 (about the span, torsion)
gyroSim = [hcat(probeValues(Symbol("gyro",k,"Axis",1)), probeValues(Symbol("gyro",k,"Axis",2))) for k in eachindex(gyroPositions)]

# Torsion-to-bending ratio of the rates at the flutter frequency, in sliding windows: the frequency is that of the largest torsion (axis 2) component in 15-50 Hz, and the ratio is that of the complex amplitudes of axes 2 and 1 (magnitude and phase [deg] of torsion relative to bending). Windows with the torsion amplitude below phasorMinAmp or with clipped samples are NaN
phasor(x,tt,f) = 2*sum(x .* cis.(-2π*f*(tt .- tt[1])))/length(x)
function torsion_bending_ratio(tt,rate,windowStarts;clipRange=Inf)
    tc = Float64[]; magnitude = Float64[]; phase = Float64[]
    freqs = 15:0.25:50
    for t0 in windowStarts
        idx = findall(t0 .<= tt .< t0+phasorWindow)
        isempty(idx) && continue
        x = rate[idx,:]
        f = freqs[argmax([abs(phasor(x[:,2],tt[idx],f)) for f in freqs])]
        c1,c2 = phasor(x[:,1],tt[idx],f),phasor(x[:,2],tt[idx],f)
        valid = abs(c2) >= phasorMinAmp && all(abs.(x) .< clipRange*(1-1e-6))
        push!(tc,t0+phasorWindow/2)
        push!(magnitude, valid ? abs(c2/c1) : NaN)
        push!(phase, valid ? rad2deg(angle(c2/c1)) : NaN)
    end
    return tc,magnitude,phase
end
windowStarts = t_exp[1]:phasorStep:t_exp[end]-phasorWindow
ratioSim = [torsion_bending_ratio(t,gyroSim[k],windowStarts) for k in eachindex(gyroSim)]
ratioExp = [torsion_bending_ratio(t_imu_exp,gyro_exp[k],windowStarts;clipRange=gyroRange) for k in eachindex(gyro_exp)]

## Plots
# Set paths
relPath = "/dev/Pazy/S10/outputs/S10MatchingAirspeedSweep"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Plot configurations
showTitle = true
showAirspeedInPlots = true
interactivePlots = false
savePlots = true
colors = cgrad(:rainbow, 2, categorical=true)
epsColors = cgrad(:rainbow, 3, categorical=true)
ts = 10
fs = 16
lfs = 10
lw = 2
ms = 6
msw = 1
α = 0.5
windowFFT = 2^15
lsExp = :solid
if interactivePlots
    plotlyjs()
else
    gr()
end 

# Title
title = showTitle ? 
        "ID $refID, Λ=$(round(Int, rad2deg(Λ))), θ=$(θ), $(data["tip_weight_config"])" : 
        ""

# Airspeed
plt_U = plot(xlabel="Time [s]", ylabel="Airspeed [m/s]", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=:best)
if smoothAirspeedSignal
    plot!(t_exp, data["V"], lw=lw, c=:blue, alpha=α, label="Experimental")
end
plot!(t, Uprofile.(t), lw=lw, c=:black, label="Simulation")
display(plt_U)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_U.pdf"))

# Tip OOP displacement
plt_tipOOP = plot(xlabel="Time [s]", ylabel="Tip OOP disp. [% semispan]", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, tipOOP/L*100, lw=lw, c=epsColors[1], alpha=α, label="AB")
plot!(t_240Hz_exp, tip_disp_exp*1e-3*100/L, lw=lw, ls=lsExp, c=epsColors[2], alpha=α, label="Exp.")
if showAirspeedInPlots
    plt_tipOOP_twin = twinx(plt_tipOOP)
    plot!(plt_tipOOP_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
    plot!(plt_tipOOP_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
end
display(plt_tipOOP)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_tipOOP.pdf"))

# Tip twist
plt_tipTwist = plot(xlabel="Time [s]", ylabel="Tip twist [deg]", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs))
plot!(t, tipTwist, lw=lw, c=epsColors[1], alpha=α, label="AB")
plot!(t_240Hz_exp, tip_twist_exp, lw=lw, ls=lsExp, c=epsColors[2], alpha=α, label="Exp.")
if showAirspeedInPlots
    plt_tipTwist_twin = twinx(plt_tipTwist)
    plot!(plt_tipTwist_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
    plot!(plt_tipTwist_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
end
display(plt_tipTwist)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_tipTwist.pdf"))

# Tip AoA
plt_tipAOA = plot(xlabel="Time [s]", ylabel="Tip angle of attack [deg]", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs))
plot!(t, rad2deg.(tipAoA), lw=lw, c=colors[1], label=false)
plot!([NaN], [NaN], lw=lw, ls=lsExp, c=colors[2], label=false)
if showAirspeedInPlots
    plt_tipAOA_twin = twinx(plt_tipAOA)
    plot!(plt_tipAOA_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
    plot!(plt_tipAOA_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
end
display(plt_tipAOA)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_tipAoA.pdf"))

# Root LE strains
plt_rootEpsLE = plot(xlabel="Time [s]", ylabel="Near root LE strains (\$\\mu\\varepsilon\$)", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, rootEpsLE*1e6, lw=lw, c=epsColors[1], alpha=α, label="AB")
plot!(t_exp, root_eps_LE_exp, lw=lw, ls=lsExp, c=epsColors[2], alpha=α, label="Exp.")
if showAirspeedInPlots
    plt_rootEpsLE_twin = twinx(plt_rootEpsLE)
    plot!(plt_rootEpsLE_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
    plot!(plt_rootEpsLE_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
end
display(plt_rootEpsLE)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_rootEpsLE.pdf"))

# Root TE strains
plt_rootEpsTE = plot(xlabel="Time [s]", ylabel="Near root TE strains (\$\\mu\\varepsilon\$)", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, rootEpsTE*1e6, lw=lw, c=epsColors[1], alpha=α, label="AB")
plot!(t_exp, root_eps_TE_exp, lw=lw, ls=lsExp, c=epsColors[2], alpha=α, label="Exp.")
if showAirspeedInPlots
    plt_rootEpsTE_twin = twinx(plt_rootEpsTE)
    plot!(plt_rootEpsTE_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
    plot!(plt_rootEpsTE_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
end
display(plt_rootEpsTE)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_rootEpsTE.pdf"))

# Selected strain gauge LE strains
plt_SGEpsLE = plot(xlabel="Time [s]", ylabel="$(uppercasefirst(gaugeName)) LE strains (\$\\mu\\varepsilon\$)", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, SGEpsLE*1e6, lw=lw, c=epsColors[1], alpha=α, label="AB")
plot!(t_exp, gauge_eps_LE_exp, lw=lw, ls=lsExp, c=epsColors[2], alpha=α, label="Exp.")
if showAirspeedInPlots
    plt_SGEpsLE_twin = twinx(plt_SGEpsLE)
    plot!(plt_SGEpsLE_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
    plot!(plt_SGEpsLE_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
end
display(plt_SGEpsLE)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsLE.pdf"))

# Selected strain gauge TE strains
plt_SGEpsTE = plot(xlabel="Time [s]", ylabel="$(uppercasefirst(gaugeName)) TE strains (\$\\mu\\varepsilon\$)", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(t, SGEpsTE*1e6, lw=lw, c=epsColors[1], alpha=α, label="AB")
plot!(t_exp, gauge_eps_TE_exp, lw=lw, ls=lsExp, c=epsColors[2], alpha=α, label="Exp.")
if showAirspeedInPlots
    plt_SGEpsTE_twin = twinx(plt_SGEpsTE)
    plot!(plt_SGEpsTE_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
    plot!(plt_SGEpsTE_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
end
display(plt_SGEpsTE)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTE.pdf"))

# Accelerometer readings along the selected axis (the experimental readings clip at the range of the sensor)
for k in eachindex(accelSim)
    plt_accel = plot(xlabel="Time [s]", ylabel="Accelerometer $k, axis $accelAxis [g]", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
    plot!(t, accelSim[k][:,accelAxis], lw=lw, c=epsColors[1], alpha=α, label="AB")
    plot!(t_imu_exp, accel_exp[k][:,accelAxis], lw=lw, ls=lsExp, c=epsColors[2], alpha=α, label="Exp.")
    plot!(collect(extrema(t_exp)), [accelRange -accelRange; accelRange -accelRange], lw=1, ls=:dash, c=:gray, label=false)
    if showAirspeedInPlots
        plt_accel_twin = twinx(plt_accel)
        plot!(plt_accel_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
        plot!(plt_accel_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
    end
    display(plt_accel)
    savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_accel",k,"Axis",accelAxis,".pdf"))
end

# Gyroscope rates for each sensor and axis (the experimental readings clip at the range of the sensor)
for k in eachindex(gyroSim), axis in 1:2
    axisName = axis == 1 ? "bending" : "torsion"
    plt_gyro = plot(xlabel="Time [s]", ylabel="Gyro $k, axis $axis ($axisName) [deg/s]", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
    plot!(t, gyroSim[k][:,axis], lw=lw, c=epsColors[1], alpha=α, label="AB")
    plot!(t_imu_exp, gyro_exp[k][:,axis], lw=lw, ls=lsExp, c=epsColors[2], alpha=α, label="Exp.")
    plot!(collect(extrema(t_exp)), [gyroRange -gyroRange; gyroRange -gyroRange], lw=1, ls=:dash, c=:gray, label=false)
    if showAirspeedInPlots
        plt_gyro_twin = twinx(plt_gyro)
        plot!(plt_gyro_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(t_exp))
        plot!(plt_gyro_twin, t, Uprofile.(t), lw=lw, c=:black, label=false)
    end
    display(plt_gyro)
    savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_gyro",k,"Axis",axis,".pdf"))
end

# Torsion-to-bending ratio of the gyroscope rates at the flutter frequency: magnitude and phase
for k in eachindex(gyroSim), (quantity,ind,label) in (("Mag",2,"|\$\\Omega_1^*\$ / \$\\Omega_2^*\$|"),("Phase",3,"\$\\phi\$ of \$\\Omega_1^*\$ w.r.t. \$\\Omega_2^*\$ [deg]"))
    plt_ratio = plot(xlabel="Time [s]", ylabel="Gyro $k: $label", title=title, xlims=extrema(t_exp), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
    scatter!(ratioSim[k][1], ratioSim[k][ind], ms=ms, msw=0, c=epsColors[1], alpha=α, label="AB")
    scatter!(ratioExp[k][1], ratioExp[k][ind], ms=ms, msw=0, c=epsColors[2], alpha=α, label="Exp.")
    quantity == "Phase" && plot!(ylims=[-180,180],yticks=-180:30:180)
    display(plt_ratio)
    savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_gyro",k,"Ratio",quantity,".pdf"))
end

# Root TE strains spectrogram
f_rootEps, t_rootEps, S_rootEps = spectrogram(t, rootEpsTE*1e6, window=windowFFT)
tt = title * ", root TE"
idxF = findall(f_rootEps .<= 100)
plt_rootEps_spectrum = heatmap(t_rootEps .+ t[1], f_rootEps[idxF], S_rootEps[idxF, :]; ylims=[0,100], clims=(-15,135), title=tt, xlabel="Time [s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
display(plt_rootEps_spectrum)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_rootEpsTESpectrogram.pdf"))

# Experimental root TE strains spectrogram
f_eps, t_eps, S_eps = spectrogram(t_exp, root_eps_TE_exp, window=2^12)
tt = title * ", root TE Exp."
idxF = findall(f_eps .<= 100)
plt_rootEps_spectrum_exp = heatmap(t_eps .+ t_exp[1], f_eps[idxF], S_eps[idxF, :]; ylims=[0,100], clims=(-15,135), title=tt, xlabel="Time [s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
display(plt_rootEps_spectrum_exp)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_rootEpsTESpectrogram_exp.pdf"))

# Selected gauge TE strains spectrogram
f_gEps, t_gEps, S_gEps = spectrogram(t, SGEpsTE*1e6, window=windowFFT)
tt = title * ", " * gaugeName
idxF = findall(f_gEps .<= 100)
plt_gEps_spectrum = heatmap(t_gEps .+ t[1], f_gEps[idxF], S_gEps[idxF, :]; ylims=[0,100], clims=(-15,135), title=tt, xlabel="Time [s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
display(plt_gEps_spectrum)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTESpectrogram.pdf"))

# Experimental gauge TE strains spectrogram
f_gEps, t_gEps, S_gEps = spectrogram(t_exp, gauge_eps_TE_exp, window=2^12)
tt = title * ", " * gaugeName * " Exp."
idxF = findall(f_gEps .<= 100)
plt_gEps_spectrum_exp = heatmap(t_gEps .+ t_exp[1], f_gEps[idxF], S_gEps[idxF, :]; ylims=[0,100], clims=(-15,135), title=tt, xlabel="Time [s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
display(plt_gEps_spectrum_exp)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTESpectrogram_exp.pdf"))

##
# PSD of the selected gauge TE strains
minTime = refID == 5209 ? 50 : 
          refID == 4307 ? 72 : 
          refID == 4306 ? 50 : 
          t[1]
maxTime = refID == 5209 ? 70 :
          refID == 4307 ? t[end] :
          refID == 4306 ? 65 :
          t[end]
timeRangeInd = findfirst(t .>= minTime) : findlast(t .<= maxTime)
timeRangeIndExp = findfirst(t_exp .>= minTime) : findlast(t_exp .<= maxTime)
f_sim, _, psd_sim = get_FFT_and_PSD(t[timeRangeInd], SGEpsTE[timeRangeInd]*1e6)
f_exp, _, psd_exp = get_FFT_and_PSD(t_exp[timeRangeIndExp], gauge_eps_TE_exp[timeRangeIndExp])
tt = title * ", " * gaugeName * " [" * string(round(minTime,digits=1)) * " - " * string(round(maxTime,digits=1)) * " s]"

plt_gEps_psd = plot(title=tt, xlabel="Frequency [Hz]", ylabel="Strain PSD [dB]\n(ref. 1 \$\\mu\\varepsilon^2\$/Hz)", xlims=[0,200], ylims=[-40,80], tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=:topright)
plot!(f_exp, 10*log10.(psd_exp); lw=lw, alpha=α, c=epsColors[2], label="Exp.")
plot!(f_sim, 10*log10.(psd_sim); lw=lw, alpha=α, c=epsColors[1], label="AB")
display(plt_gEps_psd)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTEPSD.pdf"))

plt_gEps_psdNorm = plot(title=tt, xlabel="Normalized frequency", ylabel="Strain PSD [dB]\n(ref. 1 \$\\mu\\varepsilon^2\$/Hz)", xlims=[0,7], ylims=[-40,80], tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=:topright)
plot!(f_exp/flutterFreqExp, 10*log10.(psd_exp); lw=lw, alpha=α, c=epsColors[2], label="Exp.")
plot!(f_sim/(flutterOnsetFreq/2π), 10*log10.(psd_sim); lw=lw, alpha=α, c=epsColors[1], label="AB")
display(plt_gEps_psdNorm)
savePlots && savefig(string(absPath,"/S10$(rodModel)MatchingAirspeedSweep_",idString,"_",gaugeName,"EpsTEPSDNorm.pdf"))

println("Finished S10MatchingAirspeedSweep.jl")