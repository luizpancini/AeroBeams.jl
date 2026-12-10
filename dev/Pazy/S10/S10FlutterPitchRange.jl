using AeroBeams

# Sweep angle [rad]
Λ = deg2rad(10)

# Tip mass configurations
tipMassConfigs = [:LE, :TE]

# Root pitch angle range [rad]
θRange = deg2rad.([0,1,3,5,7,10])

# Airspeed range [m/s]
URange = vcat(0:1:90)

# Mesh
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

# Number of modes to track
nModes = 3

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = aeroSolver isa DynamicStallSolver ? :fulldecomp : :krylovkit
nev = 65

# Geometric properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(Λ=Λ,mesh=mesh)

# Initialize outputs
eigensols = Array{EigenSolution}(undef,length(tipMassConfigs),length(θRange),length(URange))
tipOOP = Array{Float64}(undef,length(tipMassConfigs),length(θRange),length(URange))
freqsOsc = Array{Matrix{Float64}}(undef,length(tipMassConfigs),length(θRange))
dampsOsc = Array{Matrix{Float64}}(undef,length(tipMassConfigs),length(θRange))

# Sweep tip weight configurations
for (c,config) in enumerate(tipMassConfigs)
    # Sweep pitch angle
    for (i,θ) in enumerate(θRange)
        # Initialize guess solution
        x0 = zeros(0)
        # Sweep airspeed
        for (j,U) in enumerate(URange)
            # Display progress
            println("Solving for tip mass at $config, θ = $(round(rad2deg(θ),digits=1)) deg, U = $U m/s")
            # Model
            model,_ = create_Pazy(aeroSolver=aeroSolver,mesh=mesh,sweepAngle=Λ,pitchAngle=θ,airspeed=U,tipMassConfig=config,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,μWing=μWing,μRod=μRod)
            # Create and solve problem
            problem = create_EigenProblem(model=model,eigenmethod=eigenmethod,nev=nev,x0=x0)
            solve!(problem)
            # Eigensolution
            eigensols[c,i,j] = problem.eigensolution
            # Tip OOP deflection
            tipOOP[c,i,j] = -problem.loadstepHistory.states[end][nElem].nodal.u2[1]
            # Set initial guess solution for next iteration
            x0 = problem.systemArrays.x
        end
        # Apply mode tracking
        freqs,damps,_ = mode_tracking(eigensols[c,i,:])
        # Get frequencies and dampings of oscillatory modes
        freqsOsc[c,i],dampsOsc[c,i],_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(1e-1), fmax=Hz2rads(50), maxTracks=nModes, dropOutsideBounds=true)
        Uf,ωf,modef,_ = find_flutter(URange,freqsOsc[c,i],dampsOsc[c,i])
        println("Flutter onset speed: $Uf, Flutter frequency: $ωf, Flutter mode: $modef")
    end
end

# Load reference data (https://doi.org/10.5281/zenodo.19114860)
# Columns: root pitch [deg], dynamic pressure [Pa], mode number, frequency [Hz]
freqs_ref, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS10/aeroelastic_freqs.csv", ','; header=true)

## Plots
# Set paths
relPath = "/dev/Pazy/S10/outputs/S10FlutterPitchRange"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Plot configurations
modeColors = cgrad(:rainbow, nModes, categorical=true)
θColors = cgrad(:rainbow, length(θRange), categorical=true)
ρ = standard_atmosphere(0).ρ
ts = 10
fs = 14
lfs = 10
lw = 2
ms = 4
msw = 1
gr()

# V-g-f
for (c,config) in enumerate(tipMassConfigs)
    plt_Vf = plot(ylabel="Frequency [Hz]", xlims=[0,URange[end]], ylims=[0,40], xticks=vcat(0:10:URange[end]), tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=(0.15,0.55))
    if config == :TE
        plot!([NaN], [NaN], lw=lw, c=:black, label="AeroBeams")
        scatter!([NaN], [NaN], ms=ms, msw=msw, c=:black, label="Exp.")
        [plot!([NaN], [NaN], lw=lw, marker=:circle, ms=ms, msw=msw, c=θColors[i], label="\$\\theta=$(round(rad2deg(θ),digits=1))^\\circ\$") for (i,θ) in enumerate(θRange)]
    end
    for (i,θ) in enumerate(θRange)
        for mode in axes(freqsOsc[c,i],1)
            plot!(URange, rads2Hz.(freqsOsc[c,i][mode,:]), c=θColors[i], lw=lw, label=false)
            config == :TE || continue
            rows = findall(r -> isapprox(r[1], rad2deg(θ), atol=1e-4) && r[3] == mode, eachrow(freqs_ref))
            isempty(rows) || scatter!(sqrt.(2*freqs_ref[rows,2]/ρ), freqs_ref[rows,4], ms=ms, msw=msw, c=θColors[i], label=false)
        end
    end
    plt_Vfonly = deepcopy(plt_Vf); plot!(plt_Vfonly, xlabel="Airspeed [m/s]")
    display(plt_Vfonly)
    savefig(plt_Vfonly,string(absPath,"/S10$(rodModel)FlutterPitchRange_freq_",config,".pdf"))
    plt_Vg = plot(xlabel="Airspeed [m/s]", ylabel="Damping Ratio", xlims=[0,URange[end]], ylims=[-0.1,0.05], xticks=vcat(0:10:URange[end]), tickfont=font(ts), guidefont=font(fs), legend=:topleft)
    plot!(URange, zeros(length(URange)), c=:black, lw=lw, ls=:dash, label=false)
    for (i,θ) in enumerate(θRange)
        for mode in axes(dampsOsc[c,i],1)
            plot!(URange, dampsOsc[c,i][mode,:]./freqsOsc[c,i][mode,:], c=θColors[i], lw=lw, label=false)
        end
    end
    plt_Vgf = plot(plt_Vf,plt_Vg, layout=(2,1))
    display(plt_Vgf)
    savefig(plt_Vgf,string(absPath,"/S10$(rodModel)FlutterPitchRange_Vgf_",config,".pdf"))
end

println("Finished S10FlutterPitchRange.jl")