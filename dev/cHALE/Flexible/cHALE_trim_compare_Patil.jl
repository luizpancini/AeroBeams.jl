using AeroBeams, DelimitedFiles

# Aerodynamic solver
aeroSolver = Indicial()

# Options for stabilizers
stabilizersAero = false
includeVS = false

# Parasite drag coefficients
wingCd0 = stabsCd0 = 0

# Option to include induced drag
hasInducedDrag = false

# Altitude
h = 20e3

# Discretization
nElemWing = 20
nElemTailBoom = 5
nElemHorzStabilizer = 4

# Wing precurvature
k2 = 0.0

# NR system solver
relaxFactor = 0.5
maxIter = 100
displayStatus = false
NR = create_NewtonRaphson(ρ=relaxFactor,maximumIterations=maxIter,pseudoInverseMethod=:dampedLeastSquares,displayStatus=displayStatus)

# Set stiffness factor and airspeed ranges
λRange = [1; 20]
URange = collect(20:1:35)

# Dummy model
model,leftWing,rightWing,_ = create_cHALE(aeroSolver=aeroSolver,altitude=h,stiffnessFactor=1,nElemWing=nElemWing,nElemTailBoom=nElemTailBoom,nElemHorzStabilizer=nElemHorzStabilizer,stabilizersAero=stabilizersAero,includeVS=includeVS,wingCd0=wingCd0,stabsCd0=stabsCd0,hasInducedDrag=hasInducedDrag,k2=k2,airspeed=20)

# Get element ranges and nodal arclength positions of right wing
x1_0 = vcat([vcat(rightWing.elements[e].r_n1[1],rightWing.elements[e].r_n2[1]) for e in 1:rightWing.nElements]...)
x3_0 = vcat([vcat(rightWing.elements[e].r_n1[3],rightWing.elements[e].r_n2[3]) for e in 1:rightWing.nElements]...)
rWGlobalElemRange = rightWing.elementRange[1]:rightWing.elementRange[end]

# Initialize outputs
trimProblem = Array{TrimProblem}(undef,length(λRange),length(URange))
trimAoA = Array{Float64}(undef,length(λRange),length(URange))
trim_u1 = Array{Vector{Float64}}(undef,length(λRange),length(URange))
trim_u3 = Array{Vector{Float64}}(undef,length(λRange),length(URange))

# Sweep stiffness factor
for (i,λ) in enumerate(λRange)
    # Sweep airspeed
    for (j,U) in enumerate(URange)
        # Display progress
        println("Trimming for λ = $λ, U = $U m/s")
        # Model
        model,_ = create_cHALE(aeroSolver=aeroSolver,altitude=h,stiffnessFactor=λ,nElemWing=nElemWing,nElemTailBoom=nElemTailBoom,nElemHorzStabilizer=nElemHorzStabilizer,stabilizersAero=stabilizersAero,includeVS=includeVS,wingCd0=wingCd0,stabsCd0=stabsCd0,hasInducedDrag=hasInducedDrag,k2=k2,airspeed=U)
        # Set initial guess solution as previous known solution
        x0 = j == 1 ? zeros(0) : trimProblem[i,j-1].x
        # Create and solve trim problem
        trimProblem[i,j] = create_TrimProblem(model=model,systemSolver=NR,x0=x0)
        solve!(trimProblem[i,j])
        # Trim results
        trimAoA[i,j] = trimProblem[i,j].aeroVariablesOverσ[end][rWGlobalElemRange[1]].flowAnglesAndRates.αₑ*180/π
        trim_u1[i,j] = vcat([vcat(trimProblem[i,j].nodalStatesOverσ[end][e].u_n1[1],trimProblem[i,j].nodalStatesOverσ[end][e].u_n2[1]) for e in rWGlobalElemRange]...)
        trim_u3[i,j] = vcat([vcat(trimProblem[i,j].nodalStatesOverσ[end][e].u_n1[3],trimProblem[i,j].nodalStatesOverσ[end][e].u_n2[3]) for e in rWGlobalElemRange]...)
        println("AoA = $(trimAoA[i,j]) deg")
    end
end

# Load reference solutions
## Columns: quantity (trimAoA_deg: trim root AoA [deg]), configuration (elastic or rigid), airspeed [m/s], value
trim_aoa_vs_U, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/cHALE/trim_aoa_vs_U.csv", ','; header=true)
## Columns: spanwise length [m], vertical displacement [m] (deflected wingspan at U = 25 m/s)
trim_disp_U25, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/cHALE/trim_disp_U25.csv", ','; header=true)
## Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))
trimAoAERef = select_ref(trim_aoa_vs_U, [1=>"trimAoA_deg", 2=>"elastic"], 3:4)
trimAoARRef = select_ref(trim_aoa_vs_U, [1=>"trimAoA_deg", 2=>"rigid"], 3:4)
trimDispRef = permutedims(Float64.(trim_disp_U25))

using Plots, ColorSchemes

# Set paths
relPath = "/dev/cHALE/Flexible/outputs/figures/cHALE_trim_compare_Patil"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot configurations
colors = palette([:purple, :darkorange])
labels = ["Elastic" "Rigid"]
ts = 10
fs = 16
lfs = 12
lw = 2
ms = 3
msw = 0
L = 16
gr()

# Trim root angle of attack vs airspeed
plt1 = plot(xlabel="Airspeed [m/s]", ylabel="Root angle of attack [deg]", xlims=[20,35], ylims=[0,15], tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs)
plot!([NaN], [NaN], c=:black, lw=lw, label="AeroBeams")
scatter!([NaN], [NaN], c=:black, ms=ms, msw=msw, label="Patil et al. (2001)")
for (i,λ) in enumerate(λRange)
    plot!(URange, trimAoA[i,:], c=colors[i], lw=lw, label=labels[i])
    if i==1
        scatter!(trimAoAERef[1,:], trimAoAERef[2,:], c=colors[i], ms=ms, msw=msw, label=false)
    else
        scatter!(trimAoARRef[1,:], trimAoARRef[2,:], c=colors[i], ms=ms, msw=msw, label=false)
    end
end
display(plt1)
savefig(string(absPath,"/cHALE_trim_compare_Patil_AoA.pdf"))

# Trim deflected wingspan at U = 25 m/s
U2plot = 25
indU = findfirst(x->x==U2plot,URange)
if !isnothing(indU)
    plt2 = plot(xlabel="Spanwise length [m]", ylabel="Vertical displacement [m]", xlims=[0,16], ylims=[0,16], xticks=collect(0:4:16), yticks=collect(0:4:16), tickfont=font(ts), guidefont=font(fs))
    plot!(x1_0.+(trim_u1[1,indU].-trim_u1[1,indU][1]), x3_0.+trim_u3[1,indU].-trim_u3[1,indU][1], c=:black, lw=lw, label=false)
    scatter!(trimDispRef[1,:], trimDispRef[2,:], c=:black, ms=ms, msw=msw, label=false)
    display(plt2)
    savefig(string(absPath,"/cHALE_trim_compare_Patil_disp.pdf"))
end

# Trim deflected wingspan over airspeed
plt3 = plot(xlabel="Normalized spanwise length", ylabel="Vertical displacement [% semispan]", xlims=[0,1], ylims=[0,100], tickfont=font(ts), guidefont=font(fs))
for (i,U) in enumerate(URange)
    plot!((x1_0.+(trim_u1[1,i].-trim_u1[1,i][1]))/L, (x3_0.+(trim_u3[1,i].-trim_u3[1,i][1]))/L*100, lz=U, c=:rainbow, lw=lw, label=false, colorbar_title="Airspeed [m/s]")
end
display(plt3)
savefig(string(absPath,"/cHALE_trim_compare_Patil_u3OverU.pdf"))

println("Finished cHALE_trim_compare_Patil.jl")