using AeroBeams

# Root pitch angle [rad] and airspeed [m/s] ranges
θRange = deg2rad.([3,5,7])
URange = vcat(0:1:60)

# Aerodynamic solver
aeroSolver = Indicial()

# Mesh (defines number of elements)
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Fixed geometrical and discretization properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(; mesh=mesh)

# Tip mass (for test 1, 0.01 kg, 40 mm behind the trailing-edge)
tipMass = 0.01
ηtipMass = [chord*(1-referenceAxis)+0.04; 0; 0]

# Strain gauge coordinates (the spar cs is 60 x 2.25 mm)
SGelem = 3          # element number where the strain gauge is located (see Fig. 12 of https://doi.org/10.2514/1.J060621: FBG^1_3 is @ 127 mm spanwise, but wing root is at 32 mm -> actual spanwise position is 127 - 32 = 95 mm which is at the midpoint of element 3)
x2SGLE = 50e-3/2    # chordwise position: close to LE
x2SGTE = -50e-3/2   # chordwise position: close to TE
x3SG = 2.25e-3/2    # height: on top

# Initialize outputs
problem = Array{SteadyProblem}(undef,length(θRange),length(URange))
tip_OOP = Array{Float64}(undef,length(θRange),length(URange))
tip_axial = Array{Float64}(undef,length(θRange),length(URange))
tip_twist = Array{Float64}(undef,length(θRange),length(URange))
eps_SGLE = Array{Float64}(undef,length(θRange),length(URange))
eps_SGTE = Array{Float64}(undef,length(θRange),length(URange))
root_F3 = Array{Float64}(undef,length(θRange),length(URange))

# Sweep root angle
for (i,θ) in enumerate(θRange)
    # Initialize guess solution
    x0 = zeros(0)
    # Sweep airspeed
    for (j,U) in enumerate(URange)
        # Display progress
        println("Solving for θ = $(round(rad2deg(θ))) deg, U = $U m/s")
        # Update model
        S0PitchRange,_ = create_Pazy(aeroSolver=aeroSolver,pitchAngle=θ,airspeed=U,tipMasses=[tipMass],ηtipMasses=[ηtipMass],tipMassesInertias=[zeros(3,3)],mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=!beamWingtipRod)
        # Create and solve problem
        problem[i,j] = create_SteadyProblem(model=S0PitchRange,x0=x0)
        solve!(problem[i,j])
        # Get tip twist, AoA, IP and OOP displacement at beam reference line
        states = problem[i,j].loadstepHistory.states
        tipNodeFinalState = states[end][nElem].nodal
        rootNodeFinalState = states[end][1].nodal
        R0 = problem[i,j].model.assemblyData.elements[1].geometry.R0
        tip_twist[i,j] = twist_angle(tipNodeFinalState.p2_b)
        tip_OOP[i,j] = -tipNodeFinalState.u2[1]
        tip_axial[i,j] = -tipNodeFinalState.u2[3]
        root_F3[i,j] = -(R0*rootNodeFinalState.F1)[1]
        ϵ11SG = states[end][SGelem].midpoint.γ[1]
        κ2SG = states[end][SGelem].midpoint.κ[2]
        κ3SG = states[end][SGelem].midpoint.κ[3]
        eps_SGLE[i,j] = (ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SGLE)
        eps_SGTE[i,j] = (ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SGTE)
        # Set initial guess solution for next iteration
        x0 = problem[i,j].systemArrays.x
    end
end

## Load reference data 
# Columns: test, root pitch [deg], dynamic pressure [Pa], tip OOP displacement [m]
tip_u3_vs_q, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS0/tip_u3_vs_q.csv", ','; header=true)
# Columns: root pitch [deg], dynamic pressure [Pa], root vertical force [N]
root_F3_vs_q, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS0/root_F3_vs_q.csv", ','; header=true)
# Columns: root pitch [deg], airspeed [m/s], LE strain [µε], TE strain [µε]
strain_vs_U, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS0/strain_vs_U.csv", ','; header=true)
# Columns: source, quantity, root pitch [deg], airspeed [m/s], value
tip_vs_U, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS0/tip_vs_U.csv", ','; header=true)
# Columns: source, dynamic pressure [Pa], tip OOP disp. [m], tip axial disp. [m], tip twist [deg], and their standard deviations
tip_disp_twist_aoam7, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS0/tip_disp_twist_aoam7.csv", ','; header=true)
# Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))

# Test 1 of https://doi.org/10.2514/1.J060621: tabled data provided by Ritter (AePW3)
tip_u3Vsq_rootPitch3_ExpTest1 = select_ref(tip_u3_vs_q, [1=>1, 2=>3], 3:4)
tip_u3Vsq_rootPitch5_ExpTest1 = select_ref(tip_u3_vs_q, [1=>1, 2=>5], 3:4)
tip_u3Vsq_rootPitch7_ExpTest1 = select_ref(tip_u3_vs_q, [1=>1, 2=>7], 3:4)
# Test 1 of https://doi.org/10.2514/1.J060621: digitized data from Fig. 32
root_F3vsq_aoa3_ExpTest1 = select_ref(root_F3_vs_q, [1=>3], 2:3)
root_F3vsq_aoa5_ExpTest1 = select_ref(root_F3_vs_q, [1=>5], 2:3)
root_F3vsq_aoa7_ExpTest1 = select_ref(root_F3_vs_q, [1=>7], 2:3)

# Test 2 of https://doi.org/10.2514/1.J060621: digitized data from Figs. 33, 34 and 36
tip_u3Vsq_rootPitchm5_ExpTest2 = select_ref(tip_u3_vs_q, [1=>2, 2=>-5], 3:4)
tip_u3Vsq_rootPitch5_ExpTest2 = select_ref(tip_u3_vs_q, [1=>2, 2=>5], 3:4)
tip_u3Vsq_rootPitch7_ExpTest2 = select_ref(tip_u3_vs_q, [1=>2, 2=>7], 3:4)
strain_aoam5_ExpTest2 = select_ref(strain_vs_U, [1=>-5], 2:4)
strain_aoa5_ExpTest2 = select_ref(strain_vs_U, [1=>5], 2:4)
strain_aoa7_ExpTest2 = select_ref(strain_vs_U, [1=>7], 2:4)

# Digitized from Fig. 12 of https://doi.org/10.2514/1.C036869 (supposed to be from test 2 of https://doi.org/10.2514/1.J060621)
tip_thetaVsU_rootPitch5_Exp = select_ref(tip_vs_U, [1=>"Exp", 2=>"tipTwist_deg", 3=>5], 4:5)
tip_thetaVsU_rootPitch7_Exp = select_ref(tip_vs_U, [1=>"Exp", 2=>"tipTwist_deg", 3=>7], 4:5)

# Experimental data provided by Ritter (AePW3) for root pitch angle -7 degrees
tipDispTwistAoAm7_MRS = select_ref(tip_disp_twist_aoam7, [1=>"MRS"], 2:8)
tipDispTwistAoAm7_S2D = select_ref(tip_disp_twist_aoam7, [1=>"S2D"], 2:8)

## Test 2 data processing
# Linear interpolation of (x,y) at the points xq (which must lie within the range of x)
function interp_linear(x,y,xq)
    return map(xq) do xi
        k = min(searchsortedlast(x,xi), length(x)-1)
        return y[k] + (y[k+1]-y[k])*(xi-x[k])/(x[k+1]-x[k])
    end
end

# Tip OOP displacement (digitized, in m) for the root pitch angle of 5 deg: average of the data for -5 and 5 deg, on the abscissas of the 5 deg data within the range of the -5 deg data
inRange = tip_u3Vsq_rootPitch5_ExpTest2[1,:] .>= tip_u3Vsq_rootPitchm5_ExpTest2[1,1]
q5_Test2 = tip_u3Vsq_rootPitch5_ExpTest2[1,inRange]
OOP5_Test2 = 1/2*(tip_u3Vsq_rootPitch5_ExpTest2[2,inRange] .+ interp_linear(tip_u3Vsq_rootPitchm5_ExpTest2[1,:],tip_u3Vsq_rootPitchm5_ExpTest2[2,:],q5_Test2))

# Strains (the data for 5 and 7 deg is negative, and is flipped to match the sign of the model's): the data for -5 deg is already positive
U5_Test2 = strain_aoa5_ExpTest2[1,:]
strainLE5_Test2 = 1/2*(-strain_aoa5_ExpTest2[2,:] .+ interp_linear(strain_aoam5_ExpTest2[1,:],strain_aoam5_ExpTest2[2,:],U5_Test2))
strainTE5_Test2 = 1/2*(-strain_aoa5_ExpTest2[3,:] .+ interp_linear(strain_aoam5_ExpTest2[1,:],strain_aoam5_ExpTest2[3,:],U5_Test2))
U7_Test2 = strain_aoa7_ExpTest2[1,:]
strainLE7_Test2 = -strain_aoa7_ExpTest2[2,:]
strainTE7_Test2 = -strain_aoa7_ExpTest2[3,:]

## Plots
# Set paths
relPath = "/dev/Pazy/S0/outputs/S0PitchRange"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Plot configurations
colors = cgrad(:rainbow,length(θRange), categorical=true)
test1marker = :diamond
test2marker = :utriangle
ts = 10
fs = 16
lfs = 10
lw = 2
ms = 3
msw = 0
gr()

# Dynamic pressure range
ρ = problem[1].model.atmosphere.ρ
qRange = 1/2*ρ*URange.^2

# Tip OOP displacement vs. dynamic pressure for root several pitch angles 
plt1 = plot(xlabel="Dynamic pressure [Pa]", ylabel="Tip OOP disp. [% semispan]", xlims=[0,2200], ylims=[0,55], tickfont=font(ts), guidefont=font(fs), legend=:topleft, legendfontsize=lfs)
plot!([NaN], [NaN], c=:black, lw=lw, ls=:solid, label="AeroBeams")
scatter!([NaN], [NaN], c=:black, shape=:diamond, ms=ms, label="Test 1 - Avin et al. (2022)")
scatter!([NaN], [NaN], c=:black, shape=:utriangle, ms=ms, label="Test 2 - Avin et al. (2022)")
for (i,θ) in enumerate(θRange)
    plot!(qRange, tip_OOP[i,:]/L*100, c=colors[i], lw=lw, ls=:solid, label=string("\$\\theta=",round(Int,rad2deg(θ)),"^\\circ\$"))
    if i==1
        scatter!(tip_u3Vsq_rootPitch3_ExpTest1[1,:], tip_u3Vsq_rootPitch3_ExpTest1[2,:]*100/L, mc=colors[i], shape=test1marker, ms=ms, msw=msw, label=false)
    elseif i==2
        scatter!(tip_u3Vsq_rootPitch5_ExpTest1[1,:], tip_u3Vsq_rootPitch5_ExpTest1[2,:]*100/L, mc=colors[i], shape=test1marker, ms=ms, msw=msw, label=false)
        scatter!(q5_Test2, OOP5_Test2*100/L, mc=colors[i], shape=test2marker, ms=ms, msw=msw, label=false)
    elseif i==3
        scatter!(tip_u3Vsq_rootPitch7_ExpTest1[1,:], tip_u3Vsq_rootPitch7_ExpTest1[2,:]*100/L, mc=colors[i], shape=test1marker, ms=ms, msw=msw, label=false)
        scatter!(tip_u3Vsq_rootPitch7_ExpTest2[1,:], tip_u3Vsq_rootPitch7_ExpTest2[2,:]*100/L, mc=colors[i], shape=test2marker, ms=ms, msw=msw, label=false)
    end
end
display(plt1)
savefig(string(absPath,"/S0$(rodModel)PitchRange_tipOOP.pdf"))

# Tip twist vs. airspeed for root several pitch angles 
plt2 = plot(xlabel="Airspeed [m/s]", ylabel="Tip twist [deg]", xlims=[0,60], tickfont=font(ts), guidefont=font(fs))
for (i,θ) in enumerate(θRange)
    plot!(URange, tip_twist[i,:], c=colors[i], lw=lw, label=false)
    if i==2
        scatter!(tip_thetaVsU_rootPitch5_Exp[1,:], tip_thetaVsU_rootPitch5_Exp[2,:], mc=colors[i], shape=test2marker, ms=ms, msw=msw, label=false)
    elseif i==3
        scatter!(tip_thetaVsU_rootPitch7_Exp[1,:], tip_thetaVsU_rootPitch7_Exp[2,:], mc=colors[i], shape=test2marker, ms=ms, msw=msw, label=false)
    end
end
display(plt2)
savefig(string(absPath,"/S0$(rodModel)PitchRange_tipTwist.pdf"))

# Root normal force vs. dynamic pressure for root several pitch angles 
plt3 = plot(xlabel="Dynamic pressure [Pa]", ylabel="Root normal force [N]", xlims=[0,2200], ylims=[0,60], tickfont=font(ts), guidefont=font(fs), legend=:topleft, legendfontsize=lfs)
plot!([NaN], [NaN], c=:black, lw=lw, ls=:solid, label=false)
scatter!([NaN], [NaN], c=:black, shape=test1marker, ms=ms, label=false)
for (i,θ) in enumerate(θRange)
    plot!(qRange, root_F3[i,:], c=colors[i], lw=lw, ls=:solid, label=false)
    if i==1
        scatter!(root_F3vsq_aoa3_ExpTest1[1,:], root_F3vsq_aoa3_ExpTest1[2,:], mc=colors[i], shape=test1marker, ms=ms, msw=msw, label=false)
    elseif i==2
        scatter!(root_F3vsq_aoa5_ExpTest1[1,:], root_F3vsq_aoa5_ExpTest1[2,:], mc=colors[i], shape=test1marker, ms=ms, msw=msw, label=false)
    elseif i==3
        scatter!(root_F3vsq_aoa7_ExpTest1[1,:], root_F3vsq_aoa7_ExpTest1[2,:], mc=colors[i], shape=test1marker, ms=ms, msw=msw, label=false)
    end
end
display(plt3)
savefig(string(absPath,"/S0$(rodModel)PitchRange_rootF3.pdf"))

# Strain at the gauge location vs. airspeed (test 2), for root pitch angles of 5 and 7 deg: LE (solid) and TE (dashed) gauges
plt4 = plot(xlabel="Airspeed [m/s]", ylabel="1/6-span strain [\$\\mu\\epsilon\$]", xlims=[0,60], tickfont=font(ts), guidefont=font(fs), legend=:topleft, legendfontsize=lfs)
plot!([NaN], [NaN], c=:black, lw=lw, ls=:solid, label="AeroBeams - LE")
plot!([NaN], [NaN], c=:black, lw=lw, ls=:dash, label="AeroBeams - TE")
scatter!([NaN], [NaN], c=:black, shape=:circle, ms=ms, label="Exp. - LE")
scatter!([NaN], [NaN], c=:black, shape=:square, ms=ms, label="Exp. - TE")
for (i,θ) in enumerate(θRange)
    if i==1
        continue
    end
    plot!(URange, eps_SGLE[i,:]*1e6, c=colors[i], lw=lw, ls=:solid, label=string("\$\\theta=",round(Int,rad2deg(θ)),"^\\circ\$"))
    plot!(URange, eps_SGTE[i,:]*1e6, c=colors[i], lw=lw, ls=:dash, label=false)
    U_Test2, LE_Test2, TE_Test2 = i==2 ? (U5_Test2,strainLE5_Test2,strainTE5_Test2) : (U7_Test2,strainLE7_Test2,strainTE7_Test2)
    scatter!(U_Test2, LE_Test2, mc=colors[i], shape=:circle, ms=ms, msw=msw, label=false)
    scatter!(U_Test2, TE_Test2, mc=colors[i], shape=:square, ms=ms, msw=msw, label=false)
end
display(plt4)
savefig(string(absPath,"/S0$(rodModel)PitchRange_strain.pdf"))

# Comparison with the AePW3 data (Ritter) for θ = 7 deg 
comparisons = [("Tip OOP disp. [% semispan]", "tipOOP_7deg", tip_OOP, 2, 5, 100/L, -100/L), ("Tip axial disp. [% semispan]", "tipaxial_7deg", tip_axial, 3, 6, 100/L, -100/L), ("Tip twist [deg]", "tipTwist_7deg", tip_twist, 4, 7, 1.0, -1.0)]
i7 = findfirst(θ -> θ ≈ deg2rad(7), θRange)
for (ylab,name,sim,rowVal,rowStd,simFactor,dataFactor) in comparisons
    plt = plot(xlabel="Dynamic pressure [Pa]", ylabel=ylab, xlims=[0,2000], tickfont=font(ts), guidefont=font(fs), legend=:topleft, legendfontsize=lfs)
    plot!(qRange, sim[i7,:]*simFactor, c=:black, lw=lw, ls=:solid, label="AeroBeams")
    scatter!(tipDispTwistAoAm7_MRS[1,:], dataFactor*tipDispTwistAoAm7_MRS[rowVal,:], yerror=abs(dataFactor)*tipDispTwistAoAm7_MRS[rowStd,:], mc=:blue, shape=:circle, ms=ms, msw=msw, label="MRS")
    scatter!(tipDispTwistAoAm7_S2D[1,:], dataFactor*tipDispTwistAoAm7_S2D[rowVal,:], yerror=abs(dataFactor)*tipDispTwistAoAm7_S2D[rowStd,:], mc=:green, shape=:square, ms=ms, msw=msw, label="S2D")
    display(plt)
    savefig(string(absPath,"/S0$(rodModel)PitchRange_$(name).pdf"))
end

println("Finished S0PitchRange.jl")