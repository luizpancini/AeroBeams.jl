# # Dynamic analysis of an articulated beam
# This example illustrates how to set up a dynamic analysis, using the articulated beam in free flight proposed by [Simo and Vu-Quoc](https://doi.org/10.1115/1.3171871):

#md # ![](../assets/articulatedbeam.png)
#md # *Articulated beam: definition and motion* by [Simo and Vu-Quoc](https://doi.org/10.1115/1.3171871)

#md # !!! tip
#md #     The code for this example is available [here](https://github.com/luizpancini/AeroBeams.jl/blob/main/test/examples/dynamicStructural/flyingScissors.jl).

# ### Beam
# The set up of this problem begins with the definition of the articulated links (beams), each with its own inertia properties. Notice, however, that we create a single beam, which has different properties for each half of its elements. This beam has a hinge defined by the arguments `hingedNodes` and `hingedNodesDoF` of the function [`create_Beam`](@ref create_Beam).
using AeroBeams

## Beam
L = 10
EA = GA = GJ = 1e6
EI = 1e4
ρA = ρIa = 1
ρIb = 10
θ₀ = atan(4/3)
nElem = 20
midElem = div(nElem,2)
Ia = inertia_matrix(ρA=ρA,ρI2=ρIa,ρI3=ρIa)
Ib = inertia_matrix(ρA=ρA,ρI2=ρIb,ρI3=ρIb)
I = vcat([Ib for _ in 1:midElem],[Ia for _ in 1:midElem])
beam = create_Beam(name="beam",length=L,nElements=nElem,S=[isotropic_stiffness_matrix(EA=EA,GA2=GA,GA3=GA,GJ=GJ,EI2=EI,EI3=EI)],I=I,p0=transform_to_WM([0,θ₀,0],from=:E321),hingedNodes=[div(nElem,2)+1],hingedNodesDoF=[[false,true,false]])
#md nothing #hide

# ### Boundary conditions
# The boundary conditions consist of the force and moment impulses applied at one end of the beam.
## BCs 
M₀ = 160
τ = 0.5
M2 = t -> ifelse.(t.<=τ, M₀, 0)
F1 = t -> M2(t)/4
forces = create_BC(name="forces",beam=beam,node=nElem+1,conditions=Dict(:F1A=>t->F1(t),:M2A=>t->M2(t)))
#md nothing #hide

# ### Model
# Our model is composed of the beam and the boundary conditions. We name it `flyingScissors`.
## Model
flyingScissors = create_Model(name="flyingScissors",beams=[beam],BCs=[forces])
#md nothing #hide

# ### Problem
# The problem is solved for a total time `tf`, with a time step `Δt`.
## Time variables
tf = 5
Δt = 5e-2

## Create and solve the problem
problem = create_DynamicProblem(model=flyingScissors,finalTime=tf,Δt=Δt)
#md using Suppressor #hide
#md @suppress begin #hide
solve!(problem)
#md end #hide
#md nothing #hide

# ### Post-processing
# The first post-processing step is to retrieve the outputs of interest, namely the displacements at each end of the articulated beam.
## Unpack numerical solution
sol = problem.solutionHistory
t = sol.t
states = sol.states
u1_tipA = [states[i][1].nodal.u2[1] for i in 1:length(t)]
u3_tipA = [states[i][1].nodal.u2[3] for i in 1:length(t)]
u1_tipB = [states[i][nElem].nodal.u2[1] for i in 1:length(t)]
u3_tipB = [states[i][nElem].nodal.u2[3] for i in 1:length(t)]
u1_hinge = [states[i][div(nElem,2)].nodal.u2[1] for i in 1:length(t)]
u3_hinge = [states[i][div(nElem,2)].nodal.u2[3] for i in 1:length(t)]
#md nothing #hide

#md # Let's plot the displacements at the tip of each link and at the hinge.
#md lw = 2
#md gr()
#md ENV["GKSwstype"] = "100" #hide

## Nomalized u1 displacements
#md labels = ["Tip A" "Hinge" "Tip B"]
#md plt1 = plot(xlabel="\$t\$ [s]", ylabel="\$u_1/L\$")
#md plot!(t,[u1_tipA/L, u1_hinge/L, u1_tipB/L], lw=lw, label=labels)
#md savefig("flyingScissors_u1.svg") #hide
#md nothing #hide

## Nomalized u3 displacements
#md plt2 = plot(xlabel="\$t\$ [s]", ylabel="\$u_3/L\$")
#md plot!(t,[u3_tipA/L, u3_hinge/L, u3_tipB/L], lw=lw, label=labels)
#md savefig("flyingScissors_u3.svg") #hide
#md nothing #hide

#md # ![](flyingScissors_u1.svg)
#md # ![](flyingScissors_u3.svg)

#md # Finaly, we may visualize the motion of the beam using the function [`plot_dynamic_deformation`](@ref plot_dynamic_deformation) with the appropriate inputs. It correlates well with the one displayed by [Simo and Vu-Quoc](https://doi.org/10.1115/1.3171871).
## Animation
#md @suppress begin #hide
#md plot_dynamic_deformation(problem,plotFrequency=2,plotLimits=([0,2*L],[-L/2,L/2],[-L,0]),save=true,savePath="/docs/build/literate/flyingScissors_motion.gif")
#md nothing #hide
#md end #hide
#md # ![](flyingScissors_motion.gif)
#md nothing #hide

## Plots
# Set paths
relPath = "/test/outputs/figures/dynamicStructural/flyingScissors"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Animation
anim = plot_dynamic_deformation(problem,plotFrequency=2,plotLimits=([0,2*L],[-L/2,L/2],[-L,0]),save=true,savePath=string(relPath,"/flyingScissors_deformation.gif"),displayProgress=true)
display(anim)

# Plot configurations
lw = 2
labels = ["Tip A" "Hinge" "Tip B"]
gr()

# Nomalized u1 displacements
plt1 = plot(xlabel="\$t\$ [s]", ylabel="\$u_1/L\$")
plot!(t,[u1_tipA/L, u1_hinge/L, u1_tipB/L], lw=lw, label=labels)
display(plt1)
savefig(string(absPath,"/flyingScissors_u1.pdf"))

# Nomalized u3 displacements
plt2 = plot(xlabel="\$t\$ [s]", ylabel="\$u_3/L\$")
plot!(t,[u3_tipA/L, u3_hinge/L, u3_tipB/L], lw=lw, label=labels)
display(plt2)
savefig(string(absPath,"/flyingScissors_u3.pdf"))

println("Finished flyingScissors.jl") #src