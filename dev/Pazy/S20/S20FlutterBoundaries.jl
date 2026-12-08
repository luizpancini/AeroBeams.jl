using AeroBeams

# Angle of sweep [rad]
Λ = deg2rad(20)

# Tip mass configurations: LE for the hump flutter region, TE for the hard flutter boundary
tipMassConfigHump = :LE
tipMassConfigHard = :TE

# Pitch angle range [rad]
θRange = sort(unique([vcat(0:0.5:1)...,vcat(1:1:15)...,8.5]))

# Airspeed range [m/s]
URange = vcat(30:1:120)

# Aerodynamic solver
aeroSolver = Indicial()

# Mesh: :nominal or :refined
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = false

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Structural damping coefficients for the wing and wingtip rod
μWing = 5e-6
μRod = 5e-5

# Fixed geometrical and discretization properties
nElem,L,chord,referenceAxis,_ = geometrical_properties_Pazy(; Λ=Λ, mesh=mesh)

# Number of modes to track
nModes = 5

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = mesh == :nominal ? 45 : 65

# Sweep root pitch angle and airspeed for a given tip mass configuration
function flutter_sweep(tipMassConfig)

    # Initialize outputs
    eigensols = Array{EigenSolution}(undef,length(θRange),length(URange))
    tip_OOP = Array{Float64}(undef,length(θRange),length(URange))
    freqsOsc = Array{Matrix{Float64}}(undef,length(θRange))
    dampsOsc = Array{Matrix{Float64}}(undef,length(θRange))
    flutterOnsetSpeeds = Array{Vector{Float64}}(undef,length(θRange))
    flutterOnsetFreqs = Array{Vector{Float64}}(undef,length(θRange))
    flutterOnsetModes = Array{Vector{Int}}(undef,length(θRange))
    flutterOnsetDisp = Array{Vector{Float64}}(undef,length(θRange))
    flutterOffsetSpeeds = Array{Vector{Float64}}(undef,length(θRange))
    flutterOffsetFreqs = Array{Vector{Float64}}(undef,length(θRange))
    flutterOffsetModes = Array{Vector{Int}}(undef,length(θRange))
    flutterOffsetDisp = Array{Vector{Float64}}(undef,length(θRange))

    # Sweep root angle
    for (i,θ) in enumerate(θRange)
        # Initialize guess solution
        x0 = zeros(0)
        # Sweep airspeed
        for (j,U) in enumerate(URange)
            # Display progress
            println("Solving for tipMassConfig = $tipMassConfig, θ = $(round(θ, digits=2)) deg, U = $U m/s")
            # Model
            model,_ = create_Pazy(aeroSolver=aeroSolver,sweepAngle=Λ,pitchAngle=deg2rad(θ),airspeed=U,mesh=mesh,tipMassConfig=tipMassConfig,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,μWing=μWing,μRod=μRod)
            # Create and solve problem
            problem = create_EigenProblem(model=model,eigenmethod=eigenmethod,nev=nev,x0=x0)
            solve!(problem)
            # Tip OOP displacement at midchord
            states = problem.loadstepHistory.states
            tipTwist = twist_angle(states[end][nElem].nodal.p2_b, outputUnit=:deg)
            tip_OOP[i,j] = -(states[end][nElem].nodal.u2[1] - chord*(1/2-referenceAxis)*sind(tipTwist))/L*100
            # Eigensolution
            eigensols[i,j] = problem.eigensolution
            # Set initial guess solution for next iteration
            x0 = problem.systemArrays.x
        end
        # Apply mode tracking
        freqs,damps,_ = mode_tracking(eigensols[i,:])
        rads2Hz!(freqs)
        # Get frequencies and dampings of oscillatory modes
        freqsOsc[i],dampsOsc[i],_ = filter_tracked_modes(freqs,damps; fmin=1e-1, fmax=50, maxTracks=nModes, dropOutsideBounds=true)
        # Flutter onset and offset speeds, frequencies and tip OOP displacements
        flutterOnsetSpeeds[i],flutterOnsetFreqs[i],flutterOnsetModes[i],flutterOnsetDisp[i],flutterOffsetSpeeds[i],flutterOffsetFreqs[i],flutterOffsetModes[i],flutterOffsetDisp[i] = find_flutter(URange,freqsOsc[i],dampsOsc[i],tip_OOP[i,:])
    end

    return (; tip_OOP, flutterOnsetSpeeds, flutterOnsetFreqs, flutterOnsetModes, flutterOnsetDisp, flutterOffsetSpeeds, flutterOffsetFreqs, flutterOffsetModes, flutterOffsetDisp)
end

# Hump flutter region (LE tip mass configuration)
humpFlutter = flutter_sweep(tipMassConfigHump)

# Hard flutter boundary (TE tip mass configuration)
hardFlutter = flutter_sweep(tipMassConfigHard)

# Load reference data (https://zenodo.org/records/19114860)
# Columns: root pitch [deg], normalized tip displacement [semispan], flutter speed [m/s], flutter frequency [Hz]
flutterOnset_ref, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/sweptPazyS20/flutter_onset.csv", ','; header=true)
onset_LE = Float64.(flutterOnset_ref[flutterOnset_ref[:,1] .== "LE", 2:end])
onset_TE = Float64.(flutterOnset_ref[flutterOnset_ref[:,1] .== "TE", 2:end])

## Plots
# Set paths
relPath = "/dev/Pazy/S20/outputs/S20FlutterBoundaries"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Plot configurations
ts = 10
fs = 16
lfs = 9
lw = 2
ms = 10
ms2 = 4
msw = 0
alpha = 0.3
mColors = cgrad(:rainbow, 2, categorical=true)
gr()

# Extract flutter onset and offset data for the hump mode (NaN where the hump mode is not found)
humpMode = 3
UfOnHump = fill(NaN, length(θRange))
UfOffHump = fill(140.0, length(θRange))
ufOnHump = fill(NaN, length(θRange))
ufOffHump = fill(20.0, length(θRange))
ufOffHump[1] = 0.0
for i in eachindex(θRange)
    for m in eachindex(humpFlutter.flutterOnsetModes[i])
        if humpFlutter.flutterOnsetModes[i][m] == humpMode
            UfOnHump[i] = humpFlutter.flutterOnsetSpeeds[i][m]
            ufOnHump[i] = humpFlutter.flutterOnsetDisp[i][m]
            break
        end
    end
    for m in eachindex(humpFlutter.flutterOffsetModes[i])
        if humpFlutter.flutterOffsetModes[i][m] == humpMode
            UfOffHump[i] = humpFlutter.flutterOffsetSpeeds[i][m]
            ufOffHump[i] = humpFlutter.flutterOffsetDisp[i][m]
            break
        end
    end
end

# Angles at which the hump mode flutter region is complete (onset and offset found), per tip loss type
validHump = .!isnan.(UfOnHump) .& .!isnan.(UfOffHump) .& .!isnan.(ufOnHump) .& .!isnan.(ufOffHump)

# Extract flutter onset speed for the hard flutter mode (NaN where the hard flutter mode is not found)
hardMode = 2
UfHard = fill(NaN, length(θRange))
ufHard = fill(NaN, length(θRange))
for i in eachindex(θRange)
    for m in eachindex(hardFlutter.flutterOnsetModes[i])
        if hardFlutter.flutterOnsetModes[i][m] == hardMode
            UfHard[i] = hardFlutter.flutterOnsetSpeeds[i][m]
            ufHard[i] = hardFlutter.flutterOnsetDisp[i][m]
            break
        end
    end
end
validHard = .!isnan.(UfHard)

# Flutter onset and offset speeds vs root pitch angle
plt1 = plot(xlabel="Airspeed [m/s]", ylabel="Root pitch angle [deg]", xlims=[30,100], ylims=[0,10.25], xticks=collect(30:10:100), yticks=collect(0:1:10), legend=(0.75,0.18), tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs)
if any(validHump)
    plot!(Shape(vcat(UfOnHump[validHump],reverse(UfOffHump[validHump])),vcat(θRange[validHump],reverse(θRange[validHump]))), linecolor=:purple, fillcolor = plot_color(:red, alpha), lw=lw, label="LE hump region")
end
if any(validHard)
    plot!(UfHard[validHard], θRange[validHard], c=:red, lw=lw, label="TE hard boundary")
end
scatter!(onset_LE[:,3], onset_LE[:,1], shape=:rtriangle, mc=mColors[1], ms=ms, msw=msw, label="Test onset - LE")
scatter!(onset_TE[:,3], onset_TE[:,1], shape=:rtriangle, mc=mColors[2], ms=ms, msw=msw, label="Test onset - TE")
display(plt1)
savefig(string(absPath,"/S20$(rodModel)FlutterBoundariesPitch.pdf"))

# Flutter onset and offset speeds vs tip OOP displacement for varying root pitch angle
θ2plot = [1,3,5,7,8.5,10,15]
indθ2plot = findall(x -> any(isapprox(x, θ; atol=1e-6) for θ in θ2plot), θRange)
xθ = beamWingtipRod ? 
     [ 3, 11, 19, 25,    29, 32, 35] : 
     [ 3, 11, 19, 25, 30.25, 32, 35]
yθ = beamWingtipRod ? 
     [96, 94, 92, 90, 85, 82, 61] : 
     [96, 94, 92, 91, 90, 82, 61]
plt2 = plot(xlabel="Tip OOP displacement [% semispan]", ylabel="Airspeed [m/s]", xlims=[0,40], ylims=[30,100], xticks=collect(0:5:40), yticks=collect(30:10:100), legend=:bottomleft, tickfont=font(ts), guidefont=font(fs), legendfontsize=10)
if any(validHump)
    plot!(Shape(vcat(ufOnHump[validHump],reverse(ufOffHump[validHump])),vcat(UfOnHump[validHump],reverse(UfOffHump[validHump]))), linecolor=:purple, fillcolor = plot_color(:red, alpha), lw=lw, label=false)
    plot!(ufHard[validHard], UfHard[validHard], c=:red, lw=lw, label=false)
end
for (n,ind) in enumerate(indθ2plot)
    θ = θ2plot[n]
    plot!(humpFlutter.tip_OOP[ind,:], URange, c=:gray, ls=:dash, lw=1, label=false)
    annotate!([xθ[n]],[yθ[n]], text("\$$(round(θ2plot[n],digits=1)) ^\\circ\$", 10, :bottom, :gray))
end
scatter!(onset_LE[:,2]*100, onset_LE[:,3], shape=:rtriangle, mc=mColors[1], ms=ms, msw=msw, label=false)
scatter!(onset_TE[:,2]*100, onset_TE[:,3], shape=:rtriangle, mc=mColors[2], ms=ms, msw=msw, label=false)
display(plt2)
savefig(string(absPath,"/S20$(rodModel)FlutterBoundariesDisp.pdf"))

println("Finished S20FlutterBoundaries.jl")