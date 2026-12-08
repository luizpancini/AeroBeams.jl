using AeroBeams

# Airspeed range [m/s]
URange = collect(0.2:0.2:30)

# Pitch angle (the divergence speed can be found even with θ=0)
θ = deg2rad(0.0)

# Discretization
nElem = 20

# Aerodynamic solver
aeroSolver = Indicial()

# Atmosphere 
altitude = 0
atmosphere = standard_atmosphere(altitude)
ρ = atmosphere.ρ

# Aerodynamic surface
airfoil = deepcopy(FlatPlate)
c = 0.2
referenceAxis = 1/2
normCGPos = 1/2
a = 2*referenceAxis - 1
d = 2*normCGPos - 1
e = c * (referenceAxis - 1/4)
e2 = -(d-a)*c/2
surf = create_AeroSurface(ppSolver=aeroSolver,airfoil=airfoil,c=c,referenceAxis=referenceAxis,updateAirfoilParameters=false,smallAngles=true)

# Wing
L = 1
GJ = 10
EI2 = 10
ρA = 1
∞ = 1e9
wing = create_Beam(name="wing",length=L,nElements=nElem,S=[isotropic_stiffness_matrix(∞=∞,GJ=GJ,EI2=EI2)],I=[inertia_matrix(ρA=ρA,e2=e2)],surface=surf,p0=transform_to_WM([0;0;θ],from=:E321))

# BCs
clampBC = create_BC(name="clamp",beam=wing,node=1,conditions=Dict(:u1A=>0,:u2A=>0,:u3A=>0,:p1A=>0,:p2A=>0,:p3A=>0))

# Model
straightWingBendingTorsionalDivergence = create_Model(name="straightWingBendingTorsionalDivergence",beams=[wing],BCs=[clampBC],atmosphere=atmosphere)

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = 30

# Initialize outputs
problem = Array{EigenProblem}(undef,length(URange))
eigensols = Array{EigenSolution}(undef,length(URange))
AoA = Array{Vector{Float64}}(undef,length(URange))
tipAoA = Array{Float64}(undef,length(URange))

# Sweep airspeed
for (i,U) in enumerate(URange)
    println("Solving for U = $U m/s")
    # Update airspeed on model
    update_v_A!(straightWingBendingTorsionalDivergence,v_A=[0,U,0])
    # Create and solve eigenproblem
    problem[i] = create_EigenProblem(model=straightWingBendingTorsionalDivergence,eigenmethod=eigenmethod,nev=nev)
    solve!(problem[i])
    # Eigensolution
    eigensols[i] = problem[i].eigensolution
    # Angle of attack
    AoA[i] = [rad2deg(problem[i].loadstepHistory.aeroVariables[end][e].unsteadyKin.αₑ) for e in 1:nElem]
    tipAoA[i] = AoA[i][end]
end

# Apply mode tracking
freqs,damps,_ = mode_tracking(eigensols)

# Get frequencies and dampings of non-oscillatory modes
freqsNonOsc,dampsNonOsc,_ = filter_tracked_modes(freqs,damps; fmin=0, fmax=0)

# Get divergence speed
divergenceSpeeds,_ = find_divergence(URange,freqsNonOsc,dampsNonOsc)
UD = minimum(divergenceSpeeds)

# Analytical divergence speed - Eq. 4.55 of Hodges and Pierce
qDRef = GJ/(e*c*2π)*(π/(2L))^2
UDRef = sqrt(2*qDRef/ρ)

# Relative error in divergence speed
ϵrel = UD/UDRef - 1
println("UDRef = $(round(UDRef, digits=2)), UD = $(round(UD, digits=2)), ϵrel = $(round(100ϵrel, sigdigits=2))%")

## Plots
# Plot configurations
lw = 2
ms = 4
gr()

# Damping plot
plt_damp = plot(xlabel="Airspeed [m/s]", ylabel="Damping [1/s]", ylims=[-50,5],legend=:topleft)
for mode in axes(dampsNonOsc,1)
    plot!(URange, dampsNonOsc[mode,:], c=:black, lw=lw, label=false)
end
display(plt_damp)
savefig(string(absPath,"/straightWingBendingTorsionalDivergence.pdf"))

println("Finished straightWingBendingTorsionalDivergence.jl")