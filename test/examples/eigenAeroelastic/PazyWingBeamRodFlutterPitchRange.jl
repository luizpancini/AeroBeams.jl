using AeroBeams

# Pitch angle range [rad]
θRange = unique([vcat(0:0.5:1)...,vcat(1:1:7)...])

# Airspeed range [m/s]
URange = vcat(1e-3,1:1:120)

# Aerodynamic solver
aeroSolver = Indicial()

# Airfoil section
airfoil = deepcopy(NACA0018Pazy)

# Mesh: :nominal or :refined
mesh = :nominal

# Number of elements in the wingtip rod
nElementsWingtipRod = 16

# Fixed geometrical and discretization properties
nElem,L,chord,referenceAxis,_ = geometrical_properties_Pazy(; mesh=mesh)

# Number of modes to track
nModes = 3

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = mesh == :nominal ? 50 : 70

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
        PazyWingBeamRodFlutterPitchRange,_ = create_Pazy(aeroSolver=aeroSolver,beamWingtipRod=true,nElementsWingtipRod=nElementsWingtipRod,airfoil=airfoil,pitchAngle=deg2rad(θ),airspeed=U,mesh=mesh)
        # Create and solve problem
        problem = create_EigenProblem(model=PazyWingBeamRodFlutterPitchRange,eigenmethod=eigenmethod,nev=nev,x0=x0)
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
    freqsOsc[i],dampsOsc[i],_ = filter_tracked_modes(freqs,damps; fmin=1e0, maxTracks=nModes)
    # Flutter onset and offset speeds, frequencies and tip OOP displacements
    flutterOnsetSpeeds[i],flutterOnsetFreqs[i],flutterOnsetModes[i],flutterOnsetDisp[i],flutterOffsetSpeeds[i],flutterOffsetFreqs[i],flutterOffsetModes[i],flutterOffsetDisp[i] = find_flutter(URange,freqsOsc[i],dampsOsc[i],tip_OOP[i,:])
end

## Plots
# Load reference data
rootPitchVelUp = [3, 5, 7]
rootPitchVelDown = [3, 5]
flutterOnsetVelUp = [49, 43, 38]
flutterOffsetVelUp = [58, 51, 46]
flutterOnsetVelDown = [55, 48]
flutterOffsetVelDown = [40, 36]
flutterOnsetDispUp = [23, 24.5, 26]
flutterOnsetDispDown = [28.5, 31.5]
# Columns: variant, branch, root pitch [deg], airspeed [m/s]
flutterBoundaryPitch_UMNAST, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/Pazy/flutter_boundary_pitch_UMNAST.csv", ','; header=true)
# Columns: variant, branch, tip OOP displacement [% semispan], airspeed [m/s]
flutterBoundaryDisp_UMNAST, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/Pazy/flutter_boundary_disp_UMNAST.csv", ','; header=true)
# Columns: source, sweep angle [deg], branch, root pitch [deg], airspeed [m/s]
flutterBoundaryPitch_swept, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/sweptPazy/flutter_boundary_pitch.csv", ','; header=true)
# Columns: source, sweep angle [deg], branch, tip OOP displacement [semispan], airspeed [m/s]
flutterBoundaryDisp_swept, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/sweptPazy/flutter_boundary_disp.csv", ','; header=true)
# Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))

# Set paths
relPath = "/test/outputs/figures/eigenAeroelastic/PazyWingBeamRodFlutterPitchRange"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot configurations
ts = 10
fs = 16
lfs = 9
lw = 2
ms = 10
ms2 = 4
msw = 0
gr()

# Extract flutter onset and offset data for the hump mode
humpMode = 3
UfOn = fill(NaN,length(θRange))
UfOff = fill(NaN,length(θRange))
ufOn = fill(NaN,length(θRange))
ufOff = fill(NaN,length(θRange))
for i in eachindex(θRange)
    for m in eachindex(flutterOnsetModes[i])
        if flutterOnsetModes[i][m] == humpMode
            UfOn[i] = flutterOnsetSpeeds[i][m]
            ufOn[i] = flutterOnsetDisp[i][m]
            break
        end
    end
    for m in eachindex(flutterOffsetModes[i])
        if flutterOffsetModes[i][m] == humpMode
            UfOff[i] = flutterOffsetSpeeds[i][m]
            ufOff[i] = flutterOffsetDisp[i][m]
            break
        end
    end
end

# Flutter onset and offset speeds vs root pitch angle
valid = .!isnan.(UfOn) .& .!isnan.(UfOff)
plt1 = plot(xlabel="Airspeed [m/s]", ylabel="Root pitch angle [deg]", xlims=[30,90], ylims=[0,7.25], xticks=collect(30:10:90), yticks=collect(0:1:7), legend=:topright, tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs)
plot!(Shape(vcat(UfOn[valid],reverse(UfOff[valid])),vcat(θRange[valid],reverse(θRange[valid]))), fillcolor = plot_color(:red, 0.25), lw=lw, label="AeroBeams hump flutter region")
scatter!(flutterOnsetVelUp, rootPitchVelUp, shape=:rtriangle, mc=:red, ms=ms, msw=msw, label="Test onset up")
scatter!(flutterOffsetVelUp, rootPitchVelUp, shape=:rtriangle, mc=:green, ms=ms, msw=msw, label="Test offset up")
scatter!(flutterOnsetVelDown, rootPitchVelDown, shape=:ltriangle, mc=:red, ms=ms, msw=msw, label="Test onset down")
scatter!(flutterOffsetVelDown, rootPitchVelDown, shape=:ltriangle, mc=:green, ms=ms, msw=msw, label="Test offset down")
plot!([NaN], [NaN], c=:olive, ls=:dash, lw=lw, marker=:circle, ms=ms2, msw=msw, label="UM/NAST (Exp. loss)")
ref = select_ref(flutterBoundaryPitch_UMNAST, [1=>"ExpLoss"], 2:4)
plot!(ref[3,:], ref[2,:], group=ref[1,:], c=:olive, ls=:dash, lw=lw, marker=:circle, ms=ms2, msw=msw, label=false)
plot!([NaN], [NaN], c=:brown, ls=:dash, lw=lw, marker=:circle, ms=ms2, msw=msw, label="UM/NAST (Panel coeffs.)")
ref = select_ref(flutterBoundaryPitch_UMNAST, [1=>"PanelCoeffs"], 2:4)
plot!(ref[3,:], ref[2,:], group=ref[1,:], c=:brown, ls=:dash, lw=lw, marker=:circle, ms=ms2, msw=msw, label=false)
plot!([NaN], [NaN], c=:magenta, ls=:dash, lw=lw, marker=:diamond, ms=ms2, msw=msw, label="Sharpy (VLM)")
ref = select_ref(flutterBoundaryPitch_swept, [1=>"Sharpy", 2=>0], 3:5)
ref = ref[:, ref[1,:] .<= 2]
plot!(ref[3,:], ref[2,:], group=ref[1,:], c=:magenta, ls=:dash, lw=lw, marker=:diamond, ms=ms2, msw=msw, label=false)
display(plt1)
savefig(string(absPath,"/PazyWingBeamRodFlutterPitchRange_flutterBoundaryPitch.pdf"))

# Flutter onset and offset speeds vs tip OOP displacement for varying root pitch angle
θ2plot = [0.5,1,2,3,5,7]
indθ2plot = findall(x -> any(isapprox(x, θ; atol=1e-10) for θ in θ2plot), θRange)
θcolors = cgrad([:blue, :red], length(θ2plot), categorical=true)
xθ = [ 5,  9, 12, 14, 16, 17.5]
yθ = [59, 55, 48, 44, 38, 34]
plt2 = plot(xlabel="Tip OOP displacement [% semispan]", ylabel="Airspeed [m/s]", xlims=[0,32], ylims=[30,90], xticks=collect(0:5:30), yticks=collect(30:10:90), legend=:bottomleft, tickfont=font(ts), guidefont=font(fs), legendfontsize=10)
plot!(Shape(vcat(ufOn[valid],reverse(ufOff[valid])),vcat(UfOn[valid],reverse(UfOff[valid]))), fillcolor = plot_color(:red, 0.25), lw=lw, label=false)
for (n,ind) in enumerate(indθ2plot)
    θ = θ2plot[n]
    plot!(tip_OOP[ind,:], URange, c=θcolors[n], ls=:dash, lw=lw, label=false)
    annotate!([xθ[n]],[yθ[n]], text("\$$(round(θ2plot[n],digits=1)) ^\\circ\$", 10, :bottom, θcolors[n]))
end
scatter!(flutterOnsetDispUp, flutterOnsetVelUp, shape=:rtriangle, mc=:red, ms=ms, msw=msw, label=false)
scatter!(flutterOnsetDispDown, flutterOnsetVelDown, shape=:ltriangle, mc=:red, ms=ms, msw=msw, label=false)
ref = select_ref(flutterBoundaryDisp_UMNAST, [1=>"ExpLoss"], 2:4)
plot!(ref[2,:], ref[3,:], group=ref[1,:], c=:olive, ls=:dash, lw=lw, marker=:circle, ms=ms2, msw=msw, label=false)
ref = select_ref(flutterBoundaryDisp_UMNAST, [1=>"PanelCoeffs"], 2:4)
plot!(ref[2,:], ref[3,:], group=ref[1,:], c=:brown, ls=:dash, lw=lw, marker=:circle, ms=ms2, msw=msw, label=false)
ref = select_ref(flutterBoundaryDisp_swept, [1=>"Sharpy", 2=>0], 3:5)
plot!(ref[2,:]*100, ref[3,:], group=ref[1,:], c=:magenta, ls=:dash, lw=lw, marker=:diamond, ms=ms2, msw=msw, label=false)
display(plt2)
savefig(string(absPath,"/PazyWingBeamRodFlutterPitchRange_flutterBoundaryDisp.pdf"))

println("Finished PazyWingBeamRodFlutterPitchRange.jl")