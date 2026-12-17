using AeroBeams

# Airspeed sweep direction
steps = :down # :up or :down

# Airspeed sweep parameters
airspeedRange = :exp # :AB (AeroBeams) or :exp (experimental)
ΔU = 1

# Root pitch angle [rad]
θ = deg2rad(5)

# Time integration method for the dynamic solver
integrationMethod = GeneralizedAlpha(ρ∞=0.8)

# Mesh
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
nElem,L,chord,referenceAxis,_ = geometrical_properties_Pazy(mesh=mesh)

# Airspeed range for flutter problem [m/s]
URangeFlutter = collect(0.5:0.5:90)

# Number of modes for flutter computation
nModes = 3

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = 65

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x2SG_TE = -50e-3/2   # x2-position: on TE
x3SG = 2.25e-3/2     # x3-position: on top

# Strain gauge used in the comparisons, and the element whose midpoint (where strains are computed) is closest to it: g7 (element 4, 24.3% of the semispan) for the :nominal mesh, g2 (element 3, 8.7%) for the :refined mesh
SGelem,SGpos = mesh == :refined ? (3,"Near root") : (4,"1/4-span")

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Case ID
idString = steps == :up ? 
           string("Theta", round(rad2deg(θ),digits=1), "_", aeroSolver.name, "_airspeedRange", airspeedRange, "_DU", ΔU, "_upsteps") : 
           string("Theta", round(rad2deg(θ),digits=1), "_", aeroSolver.name, "_airspeedRange", airspeedRange, "_DU", ΔU, "_downsteps")

# Set paths
relPath = "/dev/Pazy/S0/outputs/S0AirspeedSteps"
absPath = string(pwd(),relPath)
mkpath(absPath)

## --- Solve flutter problem ---
# Initialize outputs
flutterProblem = Array{EigenProblem}(undef,length(URangeFlutter))
eigensols = Array{EigenSolution}(undef,length(URangeFlutter))
tipOOP_f = Array{Float64}(undef,length(URangeFlutter))
tipAoA_f = Array{Float64}(undef,length(URangeFlutter))
epsSGLE_f = Array{Float64}(undef,length(URangeFlutter))
epsSGTE_f = Array{Float64}(undef,length(URangeFlutter))

# Sweep airspeed
for (j,U) in enumerate(URangeFlutter)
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
    epsSGLE_f[j] = (ϵ11SG_f .- κ2SG_f*x3SG .- κ3SG_f*x2SG_LE)
    epsSGTE_f[j] = (ϵ11SG_f .- κ2SG_f*x3SG .- κ3SG_f*x2SG_TE)
end

# Apply mode tracking
freqs,damps,_ = mode_tracking(eigensols)

# Get frequencies and dampings of oscillatory modes
freqsOsc,dampsOsc,_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(3.75), fmax=Hz2rads(50), maxTracks=nModes, dropOutsideBounds=true)

# Flutter onset and offset speeds, frequencies and kinematics
flutterOnsetSpeeds,flutterOnsetFreqs,_,flutterOnsetTipOOPs,flutterOnsetTipAoAs,flutterOnsetEpsLE,flutterOnsetEpsTE,flutterOffsetSpeeds,flutterOffsetFreqs,_,flutterOffsetTipOOPs,flutterOffsetTipAoAs,flutterOffsetEpsLE,flutterOffsetEpsTE = find_flutter(URangeFlutter,freqsOsc,dampsOsc,tipOOP_f,tipAoA_f,epsSGLE_f,epsSGTE_f)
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

# Plots
modeColors = cgrad(:rainbow, nModes, categorical=true)
ts = 10
fs = 16
lw = 2
gr()
plt_Vf = plot(ylabel="Frequency [Hz]", xlims=extrema(URangeFlutter), ylims=[0,50], xticks=vcat(0:10:100), tickfont=font(ts), guidefont=font(fs))
for mode in 1:nModes
    plot!(URangeFlutter, rads2Hz.(freqsOsc[mode,:]), c=modeColors[mode], lw=lw, label=false)
end
plt_Vg = plot(xlabel="Airspeed [m/s]", ylabel="Damping Ratio", xlims=extrema(URangeFlutter), ylims=[-0.1,0.05], xticks=vcat(0:10:100), tickfont=font(ts), guidefont=font(fs))
plot!(URangeFlutter, zeros(length(URangeFlutter)), c=:black, lw=lw, ls=:dash, label=false)
for mode in 1:nModes
    plot!(URangeFlutter, dampsOsc[mode,:]./freqsOsc[mode,:], c=modeColors[mode], lw=lw, label=false)
end
plt_Vgf = plot(plt_Vf,plt_Vg, layout=(2,1))
display(plt_Vgf)
savefig(plt_Vgf,string(absPath,"/S0$(rodModel)AirspeedSteps_",idString,"_Vgf.pdf"))

## --- Dynamic problems setup ---

# Airspeed range for dynamic problems [m/s]
if airspeedRange == :AB
    URangeDyn = steps == :up ?
    collect(floor((flutterOnsetSpeed-ΔU)/ΔU)*ΔU:ΔU:ceil((flutterOffsetSpeed+ΔU)/ΔU)*ΔU) :
    collect(ceil((flutterOffsetSpeed+ΔU)/ΔU)*ΔU:-ΔU:floor((flutterOnsetSpeed-ΔU)/ΔU)*ΔU)
elseif airspeedRange == :exp
    # Experimental flutter onset and offset speeds at the root pitch angle θ, for the sweep direction (same reference data as in S0FlutterBoundaries)
    referenceDir = joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS0")
    refData,_ = readdlm(joinpath(referenceDir,"S0_flutter_boundary_experimental.csv"),',';header=true)
    sweepDir = steps == :up ? "up" : "down"
    iRef = findfirst(i -> refData[i,1] == sweepDir && isapprox(refData[i,2], rad2deg(θ)), axes(refData,1))
    isnothing(iRef) && error("No experimental flutter boundary for $(sweepDir) sweep at θ = $(rad2deg(θ)) deg")
    # Lower and upper bounds of the flutter region, regardless of the sweep direction
    flutterLowerSpeedExp, flutterUpperSpeedExp = extrema((refData[iRef,3], refData[iRef,4]))
    URangeDyn = steps == :up ?
    collect(floor((flutterLowerSpeedExp-ΔU)/ΔU)*ΔU:ΔU:ceil((flutterUpperSpeedExp+ΔU)/ΔU)*ΔU) :
    collect(ceil((flutterUpperSpeedExp+ΔU)/ΔU)*ΔU:-ΔU:floor((flutterLowerSpeedExp-ΔU)/ΔU)*ΔU)
end
println("Airspeed range for dynamic problems: ", URangeDyn)

# Airspeed profile variables
N = length(URangeDyn)
τ₀Range = 0.5*ones(N-1)  # Steady lower value time
τ₁Range = 0.5*ones(N-1)  # Linear transition time
τ₂Range = 30*ones(N-1)  # Steady upper value time

# Time variables
Δt = 1e-4
probesFrequency = clamp(round(Int,5e-4/Δt), 1, 5)

# Early termination: beyond the flutter boundary (U >= flutterOffsetSpeed for :up, U <= flutterOnsetSpeed for :down), the remaining simulations are aborted once the peak-to-peak LE and TE strains over the last oscWindow seconds of a segment are below oscTol (microstrains)
oscWindow = 1   # [s]
oscTol = 10     # [microstrains]

# System solver options
systemSolver = aeroSolver isa DynamicStallSolver ?
               create_NewtonRaphson(absTol=1e-7,displayStatus=false,parallel=true) :
               create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)

# --- Solve initial steady problem ---
println("Solving initial steady problem")

# Create and solve steady problem for initial airspeed
steadyProblem = create_SteadyProblem(model=first(create_Pazy(aeroSolver=aeroSolver,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,pitchAngle=θ,airspeed=URangeDyn[1],tipLossFunctionIsAirspeedDependent=true,μWing=μWing,μRod=μRod)))
solve!(steadyProblem)

# --- Solve dynamic problems ---
println("Solving dynamic problems")

# Initialize outputs
dynamicProblem = nothing
Uvec = Array{Vector{Float64}}(undef,N-1)
t = Array{Vector{Float64}}(undef,N-1)
tipOOP = Array{Vector{Float64}}(undef,N-1)
tipAoA = Array{Vector{Float64}}(undef,N-1)
epsSGLE = Array{Vector{Float64}}(undef,N-1)
epsSGTE = Array{Vector{Float64}}(undef,N-1)
timespan = Array{Float64}(undef,N-1)
initialTime = Array{Float64}(undef,N-1)
finalTime = Array{Float64}(undef,N-1)

# Quantities saved at each probed time step: tip angle of attack and OOP displacement, and the strains and curvatures at the strain gauge element
probes = (
    tipAoA = elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
    tipOOP = elements -> -elements[nElem].state.nodal.u2[1],
    ϵ11SG = elements -> elements[SGelem].state.midpoint.γ[1],
    κ2SG = elements -> elements[SGelem].state.midpoint.κ[2],
    κ3SG = elements -> elements[SGelem].state.midpoint.κ[3],
)

# Step over airspeeds
for (j,U) in enumerate(URangeDyn[1:end-1])
    # Display progress
    println("Solving for U = $U -> $(URangeDyn[j+1]) m/s")
    # Set initial solution
    x0 = j == 1 ? steadyProblem.systemArrays.x : dynamicProblem.systemArrays.x
    # Span, initial and final times of simulation
    timespan[j] = τ₀Range[j] + τ₁Range[j] + τ₂Range[j]
    initialTime[j] = j == 1 ? 0.0 : finalTime[j-1]
    finalTime[j] = initialTime[j] + timespan[j]
    # Set airspeed profile
    airspeed = t -> ifelse(t<=initialTime[j]+τ₀Range[j], U, ifelse(t>=initialTime[j]+τ₀Range[j]+τ₁Range[j], URangeDyn[j+1], U + (URangeDyn[j+1]-U)*(t-τ₀Range[j]-initialTime[j])/τ₁Range[j]))
    # Model
    dynModel = first(create_Pazy(aeroSolver=aeroSolver,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,pitchAngle=θ,airspeed=airspeed,tipLossFunctionIsAirspeedDependent=true,μWing=μWing,μRod=μRod))
    # Create and solve dynamic problem
    global dynamicProblem = create_DynamicProblem(model=dynModel,integrationMethod=integrationMethod,initialTime=initialTime[j],finalTime=finalTime[j],Δt=Δt,systemSolver=systemSolver,x0=x0,refDynamicProblem=j==1 ? nothing : dynamicProblem,trackingTimeSteps=false,probes=probes,probesFrequency=probesFrequency)
    solve!(dynamicProblem)
    # Unpack numerical solution
    sol = dynamicProblem.solutionHistory
    # Skip the initial sample of continuation segments to avoid duplicated time points
    idx = j == 1 ? eachindex(sol.tProbes) : 2:length(sol.tProbes)
    t[j] = sol.tProbes[idx]
    Uvec[j] = airspeed.(t[j])
    tipAoA[j] = sol.probes[:tipAoA][idx]
    tipOOP[j] = sol.probes[:tipOOP][idx]
    ϵ11SG = sol.probes[:ϵ11SG][idx]
    κ2SG = sol.probes[:κ2SG][idx]
    κ3SG = sol.probes[:κ3SG][idx]
    epsSGLE[j] = (ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_LE)
    epsSGTE[j] = (ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_TE)
    # Check whether the oscillations have stopped at the airspeed reached at the end of the segment
    if (steps == :up && URangeDyn[j+1] >= flutterOffsetSpeed) || (steps == :down && URangeDyn[j+1] <= flutterOnsetSpeed)
        iWindow = findfirst(x -> x >= t[j][end]-oscWindow, t[j])
        ptpLE = 1e6*(maximum(epsSGLE[j][iWindow:end]) - minimum(epsSGLE[j][iWindow:end]))
        ptpTE = 1e6*(maximum(epsSGTE[j][iWindow:end]) - minimum(epsSGTE[j][iWindow:end]))
        if ptpLE < oscTol && ptpTE < oscTol
            println("Oscillations stopped at U = $(URangeDyn[j+1]) m/s (peak-to-peak LE = $(round(ptpLE,digits=2)), TE = $(round(ptpTE,digits=2)) microstrains): aborting remaining dynamic problems")
            break
        end
    end
end

# Truncate outputs to the completed dynamic problems
nSim = findlast(i -> isassigned(t,i), eachindex(t))
for v in (Uvec,t,tipOOP,tipAoA,epsSGLE,epsSGTE,timespan,initialTime,finalTime)
    resize!(v,nSim)
end

# Concatenate outputs of dynamic problems
tAll = vcat(t...)
UAll = vcat(Uvec...)
tipAoAAll = vcat(tipAoA...)
tipOOPAll = vcat(tipOOP...)
epsSGLEAll = vcat(epsSGLE...)
epsSGTEAll = vcat(epsSGTE...)

## Plots
# Plot configurations
showAirspeedInPlots = true
interactivePlots = false
colors = cgrad(:rainbow, 2, categorical=true)
ts = 10
fs = 16
lfs = 8
lw = 2
ms = 4
msw = 1
α = 0.5
windowFFT = 2^13
if interactivePlots
    plotlyjs()
else
    gr()
end

# Flutter onset and offset indices
if steps == :up
    jFOn = findfirst(x -> x >= flutterOnsetSpeed, UAll)
    jFOff = findfirst(x -> x >= flutterOffsetSpeed, UAll)
else
    jFOn = findfirst(x -> x <= flutterOffsetSpeed, UAll)
    jFOff = findfirst(x -> x <= flutterOnsetSpeed, UAll)
end

# Airspeed
plt_U = plot(xlabel="Time [s]", ylabel="Airspeed [m/s]", xlims=extrema(tAll), ylims=extrema(UAll), tickfont=font(ts), guidefont=font(fs))
plot!(tAll, UAll, lw=lw, c=:black, label=false)
scatter!([tAll[jFOn]], [UAll[jFOn]], marker=:circle, ms=ms, msw=msw, mc=:white, msc=:red, label=false)
scatter!([tAll[jFOff]], [UAll[jFOff]], marker=:circle, ms=ms, msw=msw, mc=:white, msc=:blue, label=false)
display(plt_U)
savefig(string(absPath,"/S0$(rodModel)AirspeedSteps_",idString,"_U.pdf"))

# Tip OOP displacement
plt_tipOOP = plot(xlabel="Time [s]", ylabel="Tip OOP disp. [% semispan]", xlims=extrema(tAll), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(tAll, tipOOPAll/L*100, lw=lw, c=colors[1], label=false)
scatter!([tAll[jFOn]], [tipOOPAll[jFOn]]/L*100, marker=:circle, ms=ms, msw=msw, mc=:white, msc=:red, label=false)
scatter!([tAll[jFOff]], [tipOOPAll[jFOff]]/L*100, marker=:circle, ms=ms, msw=msw, mc=:white, msc=:blue, label=false)
if showAirspeedInPlots && !interactivePlots
    plt_tipOOP_twin = twinx(plt_tipOOP)
    plot!(plt_tipOOP_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(tAll), ylims=extrema(UAll))
    plot!(plt_tipOOP_twin, tAll, UAll, lw=lw, c=:black, label=false)
end
display(plt_tipOOP)
savefig(string(absPath,"/S0$(rodModel)AirspeedSteps_",idString,"_tipOOP.pdf"))

# Tip AoA
plt_tipAOA = plot(xlabel="Time [s]", ylabel="Tip angle of attack [deg]", xlims=extrema(tAll), tickfont=font(ts), guidefont=font(fs))
plot!(tAll, rad2deg.(tipAoAAll), lw=lw, c=colors[1], label=false)
scatter!([tAll[jFOn]], rad2deg.([tipAoAAll[jFOn]]), marker=:circle, ms=ms, msw=msw, mc=:white, msc=:red, label=false)
scatter!([tAll[jFOff]], rad2deg.([tipAoAAll[jFOff]]), marker=:circle, ms=ms, msw=msw, mc=:white, msc=:blue, label=false)
if showAirspeedInPlots && !interactivePlots
    plt_tipAOA_twin = twinx(plt_tipAOA)
    plot!(plt_tipAOA_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(tAll), ylims=extrema(UAll))
    plot!(plt_tipAOA_twin, tAll, UAll, lw=lw, c=:black, label=false)
end
display(plt_tipAOA)
savefig(string(absPath,"/S0$(rodModel)AirspeedSteps_",idString,"_tipAoA.pdf"))

# Strains at the selected gauge
plt_eps = plot(xlabel="Time [s]", ylabel="$(SGpos) strains (\$\\mu\\epsilon\$)", xlims=extrema(tAll), tickfont=font(ts), guidefont=font(fs), legend=:best, legendfontsize=lfs)
plot!(tAll, epsSGLEAll*1e6, lw=lw, c=colors[1], alpha=α, label="LE")
plot!(tAll, epsSGTEAll*1e6, lw=lw, c=colors[2], alpha=α, label="TE")
if showAirspeedInPlots && !interactivePlots
    plt_eps_twin = twinx(plt_eps)
    plot!(plt_eps_twin, ylabel="Airspeed [m/s]", tickfont=font(ts), guidefont=font(fs), xlims=extrema(tAll), ylims=extrema(UAll))
    plot!(plt_eps_twin, tAll, UAll, lw=lw, c=:black, label=false)
end
display(plt_eps)
savefig(string(absPath,"/S0$(rodModel)AirspeedSteps_",idString,"_eps.pdf"))

# LE strains spectrogram
tBegin = 0
jBegin = findfirst(x-> x>=tBegin, tAll)
tCropped = tAll[jBegin:end] .- tAll[jBegin]
epsSGCropped = epsSGLEAll[jBegin:end]
f_eps, t_eps, S_eps = AeroBeams.spectrogram(tCropped, epsSGCropped*1e6, window=windowFFT)
U_eps = UAll[searchsortedfirst.(Ref(tAll), t_eps)]
idxU_eps = sortperm(U_eps)
U_eps = U_eps[idxU_eps]
S_eps = S_eps[:,idxU_eps]
plt_eps_spectrum = heatmap(U_eps, f_eps, S_eps; ylims=[0,100], title="$(SGpos) LE strains spectrogram", xlabel="Airspeed [m/s]", ylabel="Frequency [Hz]", c=:rainbow, colorbar_title="Power [dB]", aspect_ratio=:auto, tickfont=font(ts), guidefont=font(fs))
plot!([flutterOnsetSpeed, flutterOnsetSpeed], [0, 100], ls=:dash, c=:black, lw=lw, label=false)
plot!([UAll[1], U_eps[end]], rads2Hz.([flutterOnsetFreq, flutterOnsetFreq]), ls=:dash, c=:black, lw=lw, label=false)
plot!([UAll[1], U_eps[end]], 2*rads2Hz.([flutterOnsetFreq, flutterOnsetFreq]), ls=:dash, c=:black, lw=lw, label=false)
plot!([UAll[1], U_eps[end]], 3*rads2Hz.([flutterOnsetFreq, flutterOnsetFreq]), ls=:dash, c=:black, lw=lw, label=false)
display(plt_eps_spectrum)
savefig(string(absPath,"/S0$(rodModel)AirspeedSteps_",idString,"_epsLESpectrogram.pdf"))

println("Finished S0AirspeedSteps.jl")