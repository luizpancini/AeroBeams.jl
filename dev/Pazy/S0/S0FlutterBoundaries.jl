using AeroBeams

# Pitch angle range [rad]
θRange = unique([vcat(0:0.25:1)...,vcat(1:0.5:10)...])

# Airspeed range [m/s]
URange = vcat(30:1:120)

# Aerodynamic solver
aeroSolver = Indicial()

# Mesh: :nominal or :refined
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Structural damping coefficients for the wing and wingtip rod
μWing = 0e-6
μRod = 0e-5

# Fixed geometrical and discretization properties
nElem,L,chord,referenceAxis,_ = geometrical_properties_Pazy(; mesh=mesh)

# Number of modes to track
nModes = 5

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = mesh == :nominal ? 45 : 65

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
        println("Solving for θ = $(round(θ, digits=2)) deg, U = $U m/s")
        # Model
        S0FlutterBoundaries,_ = create_Pazy(aeroSolver=aeroSolver,pitchAngle=deg2rad(θ),airspeed=U,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,μWing=μWing,μRod=μRod)
        # Create and solve problem
        problem = create_EigenProblem(model=S0FlutterBoundaries,eigenmethod=eigenmethod,nev=nev,x0=x0)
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
    freqsOsc[i],dampsOsc[i],_ = filter_tracked_modes(freqs,damps; fmin=1e-1, fmax=50, maxTracks=nModes, dropOutsideBounds = aeroSolver isa Inflow)
    # Flutter onset and offset speeds, frequencies and tip OOP displacements
    flutterOnsetSpeeds[i],flutterOnsetFreqs[i],flutterOnsetModes[i],flutterOnsetDisp[i],flutterOffsetSpeeds[i],flutterOffsetFreqs[i],flutterOffsetModes[i],flutterOffsetDisp[i] = find_flutter(URange,freqsOsc[i],dampsOsc[i],tip_OOP[i,:])
end

# Load reference data (Table 1 of https://doi.org/10.2514/1.J061717)
referenceDir = joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS0")
refData,_ = readdlm(joinpath(referenceDir,"S0_flutter_boundary_experimental.csv"),',';header=true)
upRows = refData[:,1] .== "up"
downRows = refData[:,1] .== "down"
rootPitchVelUp = Float64.(refData[upRows,2])
flutterOnsetVelUp = Float64.(refData[upRows,3])
flutterOffsetVelUp = Float64.(refData[upRows,4])
flutterOnsetDispUp = Float64.(refData[upRows,5])
rootPitchVelDown = Float64.(refData[downRows,2])
flutterOnsetVelDown = Float64.(refData[downRows,3])
flutterOffsetVelDown = Float64.(refData[downRows,4])
flutterOnsetDispDown = Float64.(refData[downRows,5])

## Plots
# Set paths
relPath = "/dev/Pazy/S0/outputs/S0FlutterBoundaries"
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
gr()

# Extract flutter onset and offset data for the hump mode (NaN where the hump mode is not found)
humpMode = 3
UfOnHump = fill(NaN, length(θRange))
UfOffHump = fill(NaN, length(θRange))
ufOnHump = fill(NaN, length(θRange))
ufOffHump = fill(NaN, length(θRange))
for i in eachindex(θRange)
    for m in eachindex(flutterOnsetModes[i])
        if flutterOnsetModes[i][m] == humpMode
            UfOnHump[i] = flutterOnsetSpeeds[i][m]
            ufOnHump[i] = flutterOnsetDisp[i][m]
            break
        end
    end
    for m in eachindex(flutterOffsetModes[i])
        if flutterOffsetModes[i][m] == humpMode
            UfOffHump[i] = flutterOffsetSpeeds[i][m]
            ufOffHump[i] = flutterOffsetDisp[i][m]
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
    for m in eachindex(flutterOnsetModes[i])
        if flutterOnsetModes[i][m] == hardMode
            UfHard[i] = flutterOnsetSpeeds[i][m]
            ufHard[i] = flutterOnsetDisp[i][m]
            break
        end
    end
end
validHard = .!isnan.(UfHard) .& .!isnan.(ufHard)

# Flutter onset and offset speeds vs root pitch angle
plt1 = plot(xlabel="Airspeed [m/s]", ylabel="Root pitch angle [deg]", xlims=[30,100], ylims=extrema(θRange), xticks=collect(30:10:100), yticks=collect(0:1:θRange[end]), legend=(0.37,0.95), tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs)
if any(validHump)
    plot!(Shape(vcat(UfOnHump[validHump],reverse(UfOffHump[validHump])),vcat(θRange[validHump],reverse(θRange[validHump]))), linecolor=:purple, fillcolor = plot_color(:red, alpha), lw=lw, label="Hump flutter region")
end
if any(validHard)
    plot!(UfHard[validHard], θRange[validHard], c=:red, lw=lw, label="Hard flutter boundary")
end
scatter!(flutterOnsetVelUp, rootPitchVelUp, shape=:rtriangle, mc=:red, ms=ms, msw=msw, label="Test onset up")
scatter!(flutterOffsetVelUp, rootPitchVelUp, shape=:rtriangle, mc=:green, ms=ms, msw=msw, label="Test offset up")
scatter!(flutterOnsetVelDown, rootPitchVelDown, shape=:ltriangle, mc=:red, ms=ms, msw=msw, label="Test onset down")
scatter!(flutterOffsetVelDown, rootPitchVelDown, shape=:ltriangle, mc=:green, ms=ms, msw=msw, label="Test offset down")
yticks=collect(0:1:θRange[end])
display(plt1)
savefig(string(absPath,"/S0$(rodModel)FlutterBoundariesPitch.pdf"))

# Flutter onset and offset speeds vs tip OOP displacement for varying root pitch angle
θ2plot = [0.5,1,3,5,7]
indθ2plot = findall(x -> any(isapprox(x, θ; atol=1e-10) for θ in θ2plot), θRange)
xθ = [ 5,  9, 14, 16, 17.5]
yθ = [59, 55, 44, 37, 33]
plt2 = plot(xlabel="Tip OOP displacement [% semispan]", ylabel="Airspeed [m/s]", xlims=[0,35], ylims=[30,100], xticks=collect(0:5:35), yticks=collect(30:10:100), legend=:bottomleft, tickfont=font(ts), guidefont=font(fs), legendfontsize=10)
if any(validHump)
    plot!(Shape(vcat(ufOnHump[validHump],reverse(ufOffHump[validHump])),vcat(UfOnHump[validHump],reverse(UfOffHump[validHump]))), linecolor=:purple, fillcolor = plot_color(:red, alpha), lw=lw, label=false)
    plot!(ufHard[validHard], UfHard[validHard], linecolor=:red, lw=lw, label=false)
end
for (n,ind) in enumerate(indθ2plot)
    θ = θ2plot[n]
    plot!(tip_OOP[ind,:], URange, c=:gray, ls=:dash, lw=1, label=false)
    annotate!([xθ[n]],[yθ[n]], text("\$$(round(θ2plot[n],digits=1)) ^\\circ\$", 10, :bottom, :gray))
end
scatter!(flutterOnsetDispUp, flutterOnsetVelUp, shape=:rtriangle, mc=:red, ms=ms, msw=msw, label=false)
scatter!(flutterOnsetDispDown, flutterOnsetVelDown, shape=:ltriangle, mc=:red, ms=ms, msw=msw, label=false)
display(plt2)
savefig(string(absPath,"/S0$(rodModel)FlutterBoundariesDisp.pdf"))

println("Finished S0FlutterBoundaries.jl")