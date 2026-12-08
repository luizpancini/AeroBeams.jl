```@meta
EditURL = "../../../test/examples/staticStructural/PazyWingTorsionTest.jl"
```

# Static structural analysis of the Pazy wing
This example illustrates how to set up a static structural analysis, using the Technion's Pazy wing benchmark. More specifically, we'll simulate a coupled bending-torsion test. The sectional properties of the wing's spar and the aerodynamic tip loss function were defined by [Riso and Cesnik](https://doi.org/10.2514/6.2022-2313). That data is publicly available at [https://github.com/UM-A2SRL/AePW3-LDWG](https://github.com/UM-A2SRL/AePW3-LDWG).

![](../assets/pazyTorsionTest.png)
*Pazy wing coupled bending-torsion test* by [Avin et al.](https://doi.org/10.2514/1.J060621)

!!! tip
    The code for this example is available [here](https://github.com/luizpancini/AeroBeams.jl/blob/main/test/examples/staticStructural/PazyWingTorsionTest.jl).

### Problem setup
Let's begin by setting the variables of our problem. In this example we will analyze the displacements and twist of the clamped wing caused by the attachment of a range of tip masses. Notice that we bring into scope some fixed geometrical and discretization properties of the wing's beam through the function [`geometrical_properties_Pazy`](@ref geometrical_properties_Pazy).

````@example PazyWingTorsionTest
using AeroBeams

# Fixed geometrical properties
nElem,L,chord,referenceAxis,_ = geometrical_properties_Pazy()

# Set tip mass range
mRange = collect(0:0.1:3)

# Initialize outputs
tip_twist = Array{Float64}(undef,length(mRange))
tip_OOP = Array{Float64}(undef,length(mRange))
problem = Array{SteadyProblem}(undef,length(mRange))
nothing #hide
````

### Solving the problem
In the following loop, we create new model instances for each tip mass value, create and solve the steady problem, and then extract the outputs of interest. The tip mass is positioned in such a way to cause not only bending but also significant torsion of the wing. The model creation process is streamlined with the function [`create_Pazy`](@ref create_Pazy), taking the appropriate inputs. Notice that the twist angle is computed as the arcsine of the difference in "height" between the leading edge and trailing edge of the wingtip (throught the rotation of the local basis vector pointing in the x2-direction).

````@example PazyWingTorsionTest
# Sweep tip mass
for (i,m) in enumerate(mRange)
    # Create model with current tip mass 80 mm behind the trailing-edge
    PazyWingTorsionTest,_ = create_Pazy(upright=false,tipMasses=[m],ηtipMasses=[[chord*(1-referenceAxis)+0.08;0;0]],tipMassesInertias=[zeros(3,3)])
    # Create and solve problem
    problem[i] = create_SteadyProblem(model=PazyWingTorsionTest)
    solve!(problem[i])
    # Get twist and OOP displacement at midchord
    tipNodeFinalState = problem[i].loadstepHistory.states[end][nElem].nodal
    tip_twist[i] = twist_angle(tipNodeFinalState.p2_b)
    tip_OOP[i] = tipNodeFinalState.u2[3] - chord*(1/2-referenceAxis)*sind(tip_twist[i])
end
nothing #hide
````

### Post-processing
The post-processing begins by loading the reference data.

````@example PazyWingTorsionTest
# Load reference data
## Columns: source, test, tip mass [kg], tip OOP displacement [% semispan], tip twist [deg]
torsion_bending_tests, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS0/torsion_bending_tests.csv", ','; header=true)
## Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))
u3Exp = select_ref(torsion_bending_tests, [1=>"Exp", 2=>"torsion"], [3,4])
u3UMNAST = select_ref(torsion_bending_tests, [1=>"UMNAST", 2=>"torsion"], [3,4])
θExp = select_ref(torsion_bending_tests, [1=>"Exp", 2=>"torsion"], [3,5])
θUMNAST = select_ref(torsion_bending_tests, [1=>"UMNAST", 2=>"torsion"], [3,5])
nothing #hide
````

We can now plot the out-of-plane (OOP) tip displacement and tip twist as functions of the tip mass. The following "experimental" results were taken from Figure 17 of the paper by [Avin et al.](https://doi.org/10.2514/1.J060621). The correlation with the reference data is good.

````@example PazyWingTorsionTest
gr()
ENV["GKSwstype"] = "100" #hide

# Tip midchord OOP displacement (offset from zero tip mass value) vs. tip mass
plt1 = plot(xlabel="Tip mass [kg]", ylabel="Tip OOP displacement offset [% semispan]", xlims=[mRange[1],mRange[end]])
plot!(mRange, (tip_OOP.-tip_OOP[1])/L*100, c=:black, lw=2, label="AeroBeams")
plot!(u3UMNAST[1,:], u3UMNAST[2,:], c=:blue, ls=:dash, lw=2, label="UM/NAST")
scatter!(u3Exp[1,:], u3Exp[2,:], mc=:red, ms=4, msw=0, label="Experimental")
savefig("PazyWingTorsionTest_OOP.svg") #hide
nothing #hide

# Tip twist vs. tip mass
plt2 = plot(xlabel="Tip mass [kg]", ylabel="Tip twist [deg]", xlims=[mRange[1],mRange[end]])
plot!(mRange, tip_twist, c=:black, lw=2, label="AeroBeams")
plot!(θUMNAST[1,:], θUMNAST[2,:], c=:blue, ls=:dash, lw=2, label="UM/NAST")
scatter!(θExp[1,:], θExp[2,:], mc=:red, ms=4, msw=0, label="Experimental")
savefig("PazyWingTorsionTest_twist.svg") #hide
nothing #hide
````

![](PazyWingTorsionTest_OOP.svg)
![](PazyWingTorsionTest_twist.svg)

---

*This page was generated using [Literate.jl](https://github.com/fredrikekre/Literate.jl).*

