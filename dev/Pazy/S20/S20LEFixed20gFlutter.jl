using AeroBeams

function ring_inertia_properties(Ri, Ro, h, ρ)
    @assert Ro > Ri > 0 "Set Ro > Ri > 0"
    @assert h > 0 && ρ > 0 "h and ρ must be non-negative"

    # Mass
    V = π * (Ro^2 - Ri^2) * h
    m = ρ * V

    # Principal moments of inertia
    I11 = m/2 * (Ro^2 + Ri^2)                  # around the symmetry axis
    I22 = m/12 * (3*(Ro^2 + Ri^2) + h^2)       # transverse axes
    I33 = I22

    return (m=m, I=Diagonal([I11, I22, I33]))
end

# Sweep angle [rad]
Λ = deg2rad(20)

# Tip mass configuration
tipMassConfig = :LE
fps = :none

# Tip mass (ring-shaped) properties (assumed, see /dev/Pazy/General/images/S20_20g_configuration.png)
Ri = 0.01/2
Ro = 2*Ri
h = 0.012
ρ = 7800
ring = ring_inertia_properties(Ri, Ro, h, ρ)

# Position of the center of the ring along the rod, from its leading edge end [m] (positive aft, i.e., towards the spar)
offsetFromTip = h

# The data of the tip masses are resolved in the Nastran/Rod frame (x/x1 along the rod, positive aft from its leading edge, y/x2 spanwise unswept, z/x3 vertical), relative to the tip node of the wing
rod = AeroBeams.wingtip_rod_Pazy(Λ,tipMassConfig,fps)
xRing = rod.xStart + offsetFromTip
tipMasses = [ring.m]
ηtipMasses = [rod.offset + (xRing - rod.offset[1])*[1,0,0]]
tipMassesInertias = [Matrix(ring.I)]

# Root pitch angle range [rad]
θRange = deg2rad.([10])

# Airspeed range [m/s]
URange = vcat(0:1:90)

# Mesh
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = false

# Number of elements of the wingtip rod beam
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
eigensols = Array{EigenSolution}(undef,length(θRange),length(URange))
freqsOsc = Array{Matrix{Float64}}(undef,length(θRange))
dampsOsc = Array{Matrix{Float64}}(undef,length(θRange))
flutterOnsetSpeeds = Array{Vector{Float64}}(undef,length(θRange))

# Sweep pitch angle
for (i,θ) in enumerate(θRange)
    # Initialize guess solution
    x0 = zeros(0)
    # Sweep airspeed
    for (j,U) in enumerate(URange)
        # Display progress
        println("Solving for θ = $(round(rad2deg(θ),digits=1)) deg, U = $U m/s")
        # Model
        model,_ = create_Pazy(aeroSolver=aeroSolver,mesh=mesh,sweepAngle=Λ,pitchAngle=θ,airspeed=U,tipMassConfig=tipMassConfig,fps=fps,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod,μWing=μWing,μRod=μRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias)
        # Create and solve problem
        problem = create_EigenProblem(model=model,eigenmethod=eigenmethod,nev=nev,x0=x0)
        solve!(problem)
        # Eigensolution
        eigensols[i,j] = problem.eigensolution
        # Set initial guess solution for next iteration
        x0 = problem.systemArrays.x
    end
    # Apply mode tracking
    freqs,damps,_ = mode_tracking(eigensols[i,:])
    # Get frequencies and dampings of oscillatory modes
    freqsOsc[i],dampsOsc[i],_ = filter_tracked_modes(freqs,damps; fmin=Hz2rads(3.5), fmax=Hz2rads(100), maxTracks=nModes, dropOutsideBounds=true)
    # Flutter onset speeds
    flutterOnsetSpeeds[i],_ = find_flutter(URange,freqsOsc[i],dampsOsc[i])
end

## Plots
# Set paths
relPath = "/dev/Pazy/S20/outputs/S20LEFixed20gFlutter"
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
plt_Vf = plot(ylabel="Frequency [Hz]", xlims=[0,URange[end]], ylims=[0,40], xticks=vcat(0:10:URange[end]), tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs)
for (i,θ) in enumerate(θRange)
    for mode in axes(freqsOsc[i],1)
        plot!(URange, rads2Hz.(freqsOsc[i][mode,:]), c=θColors[i], lw=lw, label=false)
    end
end
plt_Vg = plot(xlabel="Airspeed [m/s]", ylabel="Damping Ratio", xlims=[0,URange[end]], ylims=[-0.1,0.05], xticks=vcat(0:10:URange[end]), tickfont=font(ts), guidefont=font(fs), legend=:topleft)
plot!(URange, zeros(length(URange)), c=:black, lw=lw, ls=:dash, label=false)
for (i,θ) in enumerate(θRange)
    for mode in axes(dampsOsc[i],1)
        plot!(URange, dampsOsc[i][mode,:]./freqsOsc[i][mode,:], c=θColors[i], lw=lw, label=false)
    end
end
plt_Vgf = plot(plt_Vf,plt_Vg, layout=(2,1))
display(plt_Vgf)
savefig(plt_Vgf,string(absPath,"/S20LE$(rodModel)Fixed20gFlutter_Vgf.pdf"))

println("Finished S20LEFixed20gFlutter.jl")