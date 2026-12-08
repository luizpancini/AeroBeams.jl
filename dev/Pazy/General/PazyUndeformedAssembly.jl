using AeroBeams

# Sweep angle [rad]
Λ = deg2rad(10)

# Tip mass configuration
config = :baseline

# Mesh
mesh = :nominal

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (the minimum for this rod)
nElementsWingtipRod = 6

# Root pitch angle
θ = deg2rad(30)

# Flag for upright position
upright = true

# Model
model,_ = create_Pazy(sweepAngle=Λ,upright=upright,tipMassConfig=config,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,pitchAngle=θ)

# Undeformed assembly of the model
backend = :plotlyjs
p1 = plot_undeformed_assembly(model,backend=backend,view=(0,90-rad2deg(Λ)))
display(p1)