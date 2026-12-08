```@meta
EditURL = "../../../test/examples/eigenAeroelastic/PazyWingFlutterPitchRange.jl"
```

# Flutter analysis of the Pazy wing
This example illustrates how to set up a flutter (eigen) analysis, using the Technion's Pazy wing benchmark. The sectional properties of the wing's spar and the aerodynamic tip loss function were defined by [Riso and Cesnik](https://doi.org/10.2514/6.2022-2313). The data is publicly available at [https://github.com/UM-A2SRL/AePW3-LDWG](https://github.com/UM-A2SRL/AePW3-LDWG).

![](../assets/pazyWT.png)

*Pazy wing in the wind tunnel* by [Avin et al.](https://doi.org/10.2514/1.J060621)

!!! tip
    The code for this example is available [here](https://github.com/luizpancini/AeroBeams.jl/blob/main/test/examples/eigenAeroelastic/PazyWingFlutterPitchRange.jl).

### Problem setup
Let's begin by setting the variables of our problem. In this example we will analyze the flutter onset and offset boundaries of the clamped wing under several root pitch angles, defined by the array `θRange`.

````@example PazyWingFlutterPitchRange
using AeroBeams
using Random

# Random seed (fixes the random initial vectors of the eigensolver, for reproducibility)
Random.seed!(1)

# Pitch angle range [rad]
θRange = unique([vcat(0:0.5:1)...,vcat(1:1:7)...])

# Airspeed range [m/s]
URange = vcat(1e-3,1:1:120)

# Aerodynamic solver
aeroSolver = Indicial()

# Airfoil section
airfoil = deepcopy(FlatPlate)

# Mesh: :nominal or :refined
mesh = :refined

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
nothing #hide
````

### Solving the problem
In the following loops, we create new model instances with the combination of pitch angle and airspeed, create and solve the eigenproblem, and then extract the outputs of interest. The model creation process is streamlined with the function [`create_Pazy`](@ref create_Pazy), taking the appropriate inputs. Once the solutions for all airspeeds of each root pitch angle are found, we compute the flutter onset and offset speeds (if any), and the respective tip out-of-plane displacement of the wing for each vibration mode.

````@example PazyWingFlutterPitchRange
# Sweep root angle
for (i,θ) in enumerate(θRange)
    # Initialize guess solution
    x0 = zeros(0)
    # Sweep airspeed
    for (j,U) in enumerate(URange)
        # Model
        PazyWingFlutterPitchRange,_ = create_Pazy(aeroSolver=aeroSolver,airfoil=airfoil,pitchAngle=deg2rad(θ),airspeed=U,mesh=mesh)
        # Create and solve problem
        problem = create_EigenProblem(model=PazyWingFlutterPitchRange,eigenmethod=eigenmethod,nev=nev,x0=x0)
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
    freqsOsc[i],dampsOsc[i],_ = filter_tracked_modes(freqs,damps; fmin=1e-1, maxTracks=nModes)
    # Flutter onset and offset speeds, frequencies and tip OOP displacements
    flutterOnsetSpeeds[i],flutterOnsetFreqs[i],flutterOnsetModes[i],flutterOnsetDisp[i],flutterOffsetSpeeds[i],flutterOffsetFreqs[i],flutterOffsetModes[i],flutterOffsetDisp[i] = find_flutter(URange,freqsOsc[i],dampsOsc[i],tip_OOP[i,:])
end
nothing #hide
````

### Post-processing
Post-processing begins by loading the reference experimental data by [Drachinski et al.](https://doi.org/10.2514/1.J061717) and numerical data by [Riso & Cesnik](https://doi.org/10.2514/6.2022-2313), by [Riso & Cesnik](https://www.researchgate.net/publication/360919623_Post-Flutter_Dynamics_of_the_Pazy_Wing_Geometrically_Nonlinear_Benchmark_Model) and of Sharpy.

````@example PazyWingFlutterPitchRange
# Load reference data
rootPitchVelUp = [3, 5, 7]
rootPitchVelDown = [3, 5]
flutterOnsetVelUp = [49, 43, 38]
flutterOffsetVelUp = [58, 51, 46]
flutterOnsetVelDown = [55, 48]
flutterOffsetVelDown = [40, 36]
flutterOnsetDispUp = [23, 24.5, 26]
flutterOnsetDispDown = [28.5, 31.5]
## Columns: variant, branch, root pitch [deg], airspeed [m/s]
flutterBoundaryPitch_UMNAST, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/Pazy/flutter_boundary_pitch_UMNAST.csv", ','; header=true)
## Columns: variant, branch, tip OOP displacement [% semispan], airspeed [m/s]
flutterBoundaryDisp_UMNAST, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/Pazy/flutter_boundary_disp_UMNAST.csv", ','; header=true)
## Columns: source, sweep angle [deg], branch, root pitch [deg], airspeed [m/s]
flutterBoundaryPitch_swept, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/sweptPazy/flutter_boundary_pitch.csv", ','; header=true)
## Columns: source, sweep angle [deg], branch, tip OOP displacement [semispan], airspeed [m/s]
flutterBoundaryDisp_swept, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/sweptPazy/flutter_boundary_disp.csv", ','; header=true)
## Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))
nothing #hide
````

The Pazy wing is known from the tests of [Drachinski et al.](https://doi.org/10.2514/1.J061717) to have a hump flutter mode, that is, a mode that becomes unstable over a certain region of airspeeds. The size of this region is dependent on the root pitch angle of the wing. Let us now plot the flutter boundaries of this hump mode. There is good agreement with the experimental data, but notice that to capture the hysterysis on the flutter onset and offset we would need an analysis more complex than an eigenvalue one. The UM/NAST data by [Riso and Cesnik](https://doi.org/10.2514/6.2022-2313), [Riso and Cesnik](https://doi.org/10.1016/j.jfluidstructs.2023.103897) and the Sharpy results are also plotted for comparison.

````@example PazyWingFlutterPitchRange
ts = 10
fs = 16
lfs = 9
lw = 2
ms = 10
ms2 = 4
msw = 0
gr()
ENV["GKSwstype"] = "100" #hide
# Flutter onset and offset speeds vs root pitch angle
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
nothing #hide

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
savefig("PazyWingFlutterPitchRange_flutterBoundaryPitch.svg") #hide
nothing #hide

# Flutter onset and offset speeds vs tip OOP displacement for varying root pitch angle
θ2plot = [0.5,1,2,3,5,7]
indθ2plot = findall(x -> any(isapprox(x, θ; atol=1e-10) for θ in θ2plot), θRange)
θcolors = cgrad([:blue, :red], length(θ2plot), categorical=true)
xθ = [ 5,  9, 12, 14, 16, 17.5]
yθ = [59, 55, 48, 44, 38, 34]
plt2 = plot(xlabel="Tip OOP displacement [% semispan]", ylabel="Airspeed [m/s]", xlims=[0,32], ylims=[30,90], xticks=collect(0:5:30), yticks=collect(30:10:90), legend=:bottomleft, tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs)
plot!(Shape(vcat(ufOn[valid],reverse(ufOff[valid])),vcat(UfOn[valid],reverse(UfOff[valid]))), fillcolor = plot_color(:red, 0.25), lw=lw, label=false)
for (n,ind) in enumerate(indθ2plot)
    θ = θ2plot[n]
    plot!(tip_OOP[ind,:], URange, c=θcolors[n], ls=:dash, lw=2, label=false)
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
savefig("PazyWingFlutterPitchRange_flutterBoundaryDisp.svg") #hide
nothing #hide
````

![](PazyWingFlutterPitchRange_flutterBoundaryPitch.svg)
![](PazyWingFlutterPitchRange_flutterBoundaryDisp.svg)

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

