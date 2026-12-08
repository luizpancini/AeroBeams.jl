using AeroBeams

# Airspeed range [m/s]
URange = collect(0.5:0.5:20)

# Pitch angle (the divergence speed can be found even with θ=0)
θ = deg2rad(0)

# Sweep angle [rad]
Λ = deg2rad(-45)

# Discretization
nElem = 10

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
surf = create_AeroSurface(ppSolver=aeroSolver,airfoil=airfoil,c=c,referenceAxis=referenceAxis,Λ=Λ,updateAirfoilParameters=false,smallAngles=true)

# Wing
L = 1
GJ = 10
EI2 = 10
ρA = 1
∞ = 1e9
wing = create_Beam(name="wing",length=L,nElements=nElem,S=[isotropic_stiffness_matrix(∞=∞,GJ=GJ,EI2=EI2)],I=[inertia_matrix(ρA=ρA,e2=e2)],surface=surf,p0=transform_to_WM([-Λ,0,θ],from=:E321))

# BCs
clampBC = create_BC(name="clamp",beam=wing,node=1,conditions=Dict(:u1A=>0,:u2A=>0,:u3A=>0,:p1A=>0,:p2A=>0,:p3A=>0))

# Model
sweptWingBendingTorsionalDivergence = create_Model(name="sweptWingBendingTorsionalDivergence",beams=[wing],BCs=[clampBC],atmosphere=atmosphere)

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = 30

# Initialize outputs
problem = Array{EigenProblem}(undef,length(URange))
eigensols = Array{EigenSolution}(undef,length(URange))

# Sweep airspeed
for (i,U) in enumerate(URange)
    println("Solving for U = $U m/s")
    # Update airspeed on model
    update_v_A!(sweptWingBendingTorsionalDivergence,v_A=[0,U,0])
    # Create and solve eigenproblem
    problem[i] = create_EigenProblem(model=sweptWingBendingTorsionalDivergence,eigenmethod=eigenmethod,nev=nev)
    solve!(problem[i])
    # Eigensolution
    eigensols[i] = problem[i].eigensolution
end

# Apply mode tracking
freqs,damps,_ = mode_tracking(eigensols)

# Get frequencies and dampings of non-oscillatory modes
freqsNonOsc,dampsNonOsc,_ = filter_tracked_modes(freqs,damps; fmin=0, fmax=0)

# Get divergence speed
divergenceSpeeds,_ = find_divergence(URange,freqsNonOsc,dampsNonOsc)
UD = minimum(divergenceSpeeds)

# Approximate divergence speed - Eq. 4.113 of Hodges and Pierce
Λ∞ = atan(76*EI2*e/(3*π^2*GJ*L)) 
qDRef = 19/3*EI2/(2π*c*L^3)*(1+tan(Λ)^2)/(tan(Λ∞)-tan(Λ))
UDRef = sqrt(2*qDRef/ρ)

# Relative error in divergence speed
ϵrel = UD/UDRef - 1
println("UDRef = $(round(UDRef,digits=2)), UD = $(round(UD,digits=2)), ϵrel = $(round(100ϵrel,sigdigits=2))%")

## Plots
# Set paths
relPath = "/test/outputs/figures/eigenAeroelastic/sweptWingBendingTorsionalDivergence"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot configurations
lw = 2
ms = 4
gr()

# Damping plot
plt_damp = plot(xlabel="Airspeed [m/s]", ylabel="Damping [1/s]", xlims=extrema(URange), ylims=[-50,5],legend=:topleft)
for mode in axes(dampsNonOsc,1)
    plot!(URange, dampsNonOsc[mode,:], c=:black, lw=lw, label=false)
end
display(plt_damp)
savefig(string(absPath,"/sweptWingBendingTorsionalDivergence.pdf"))

println("Finished sweptWingBendingTorsionalDivergence.jl")