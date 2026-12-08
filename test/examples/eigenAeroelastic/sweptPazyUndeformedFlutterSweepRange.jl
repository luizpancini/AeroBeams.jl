using AeroBeams

# Sweep angle range [rad]
ΛRange = deg2rad.([0,10,20])

# Airspeed range [m/s]
URange = collect(0:1:100)

# Root pitch angle [rad]
θ = deg2rad(0)

# Tip mass configuration for each sweep angle
tipMassConfigs = [:baseline, :TE, :TE]

# Aerodynamic solver
aeroSolver = Indicial()

# Flag for upright position
upright = false

# Gravity
g = 0

# Geometric properties
nElem,L,_ = geometrical_properties_Pazy()

# Number of modes to track
nModes = 3

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = 50

# Initialize outputs
eigensols = Array{EigenSolution}(undef,length(ΛRange),length(URange))
tipOOP = Array{Float64}(undef,length(ΛRange),length(URange))
freqsOsc = Array{Matrix{Float64}}(undef,length(ΛRange))
dampsOsc = Array{Matrix{Float64}}(undef,length(ΛRange))

# Sweep angle of sweep
for (i,Λ) in enumerate(ΛRange)
    # Initialize guess solution
    x0 = zeros(0)
    # Sweep airspeed
    for (j,U) in enumerate(URange)
        # Display progress
        println("Solving for Λ = $(round(Int,rad2deg(Λ))) deg, U = $U m/s")
        # Model
        model,_ = create_Pazy(aeroSolver=aeroSolver,upright=upright,sweepAngle=Λ,pitchAngle=θ,airspeed=U,gravityVector=[0,0,-g],tipMassConfig=tipMassConfigs[i])
        # Create and solve problem
        problem = create_EigenProblem(model=model,eigenmethod=eigenmethod,nev=nev,x0=x0)
        solve!(problem)
        # Eigensolution
        eigensols[i,j] = problem.eigensolution
        # Tip OOP deflection
        tipOOP[i,j] = problem.loadstepHistory.states[end][nElem].nodal.u2_b[3]
        # Set initial guess solution for next iteration
        x0 = problem.systemArrays.x
    end
    # Apply mode tracking
    freqs,damps,_ = mode_tracking(eigensols[i,:])
    # Get frequencies and dampings of oscillatory modes
    freqsOsc[i],dampsOsc[i],_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(2), fmax=Hz2rads(50), maxTracks=nModes)
end

# Load reference data (from AePW4 meetings)
# Columns: sweep angle [deg], quantity (freq_Hz: frequency [Hz], damp_g: structural damping g), mode number, airspeed [m/s], value
undef_modal, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/sweptPazy/undef_modal.csv", ','; header=true)
# Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))

## Plots
# Set paths
relPath = "/test/outputs/figures/eigenAeroelastic/sweptPazyUndeformedFlutterSweepRange"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot configurations
modeColors = cgrad([:blue,:red,:green], nModes, categorical=true)
ts = 10
fs = 15
lfs = 8
lw = 2
ms = 4
msw = 0
gr()

# V-g-f
for (i,Λ) in enumerate(ΛRange)
    Λstr = string(round(Int,rad2deg(Λ)))
    plt_Vf = plot(ylabel="Frequency [Hz]", xlims=[0,100], ylims=[0,50], xticks=0:10:100, tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legendposition=(0.75,0.95))
    if i==1
        plot!([NaN], [NaN], c=:black, lw=lw, label="AeroBeams")
        scatter!([NaN], [NaN], c=:black, ms=ms, msw=msw, label="Nastran (Technion)")
    end
    for mode in 1:nModes
        plot!(URange, rads2Hz(freqsOsc[i][mode,:]), c=modeColors[mode], lw=lw, label=false)
    end
    for mode in 1:nModes
        ref = select_ref(undef_modal, [1=>round(Int,rad2deg(Λ)), 2=>"freq_Hz", 3=>mode], 4:5)
        scatter!(ref[1,:], ref[2,:], c=modeColors[mode], ms=ms, msw=msw, label=false)
    end
    plt_Vg = plot(xlabel="Airspeed [m/s]", ylabel="Damping Ratio", xlims=[0,100], ylims=[-0.15,0.075], xticks=0:10:100, yticks=-0.1:0.05:0.1, tickfont=font(ts), guidefont=font(fs))
    plot!(URange, zeros(length(URange)), c=:black, lw=lw, ls=:dash, label=false)
    for mode in 1:nModes
        plot!(URange, dampsOsc[i][mode,:]./freqsOsc[i][mode,:], c=modeColors[mode], lw=lw, label=false)
    end
    for mode in 1:nModes
        ref = select_ref(undef_modal, [1=>round(Int,rad2deg(Λ)), 2=>"damp_g", 3=>mode], 4:5)
        scatter!(ref[1,:], ref[2,:]/2, c=modeColors[mode], ms=ms, msw=msw, label=false)
    end
    annotate!([30],[0.05], text("\$\\Lambda=$Λstr ^\\circ\$", 30, :black))
    plt_Vgf = plot(plt_Vf,plt_Vg, layout=(2,1))
    display(plt_Vgf)
    savefig(string(absPath,"/sweptPazyUndeformedFlutterSweepRange_Vgf_Lambda",Λstr,".pdf"))
end

println("Finished sweptPazyUndeformedFlutterSweepRange.jl")