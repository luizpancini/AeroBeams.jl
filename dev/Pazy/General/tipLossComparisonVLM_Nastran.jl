using AeroBeams

# Set comparison case
case = 1

# Airspeed range [m/s]
URange = vcat(10:10:60)

# Sweep angle
Λ = case == 1 ? 
    deg2rad(0) : 
    deg2rad(20)

# Pitch angle [rad]
θ = deg2rad(5)

# Span domain
s = 0:0.01:1

# Load reference data (from AePW4 meetings)
# Columns: sweep angle [deg], root pitch [deg], airspeed [m/s], normalized span, cnα [1/rad]
cnalpha_nastran, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/Pazy/cnalpha_nastran.csv", ','; header=true)
# Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))
Λref = case == 1 ? 0 : 20
ylim = case == 1 ? 
       7.5 : 
       6

## Plots       
# Set paths
relPath = "/dev/Pazy/General/outputs/tipLossComparisonVLM_Nastran"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot options
ts = 10
fs = 16
lfs = 10
lw = 2
ms = 10
ms2 = 4
msw = 0

# VLM data of the secant slope (cn/α_local, the load of the VLM equilibrium per local incidence, which the model reproduces by adding the induced incidence to the local incidence), at the grid conditions
vlmData, vlmHeader = readdlm(joinpath(pkgdir(AeroBeams), "test", "referenceData", "PazyVLM", string("aoa",round(Int,rad2deg(θ)),"deg"), "spanwise_cn_alpha.csv"), ',', header=true)
vlmColumn(name) = vlmData[:, findfirst(==(name), vec(vlmHeader))]

# Plot normal force distribution at the specified condition
colors = cgrad(:rainbow, length(URange), categorical=true)
plt = plot(xlims=[0,1], ylims=[0,ylim], xlabel="Normalized span", ylabel="\$C_{n_\\alpha}\$ [1/rad]", title=string("\$\\Lambda=",round(Int,rad2deg(Λ)),"^\\circ\$",", \$\\theta=",round(Int,rad2deg(θ)),"^\\circ\$"), yticks=0:1:ylim, tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=:bottomleft)
plot!([NaN], [NaN], c=:black, lw=2, label="AeroBeams-UVLM (tan)")
plot!([NaN], [NaN], c=:black, lw=2, ls=:dash, label="AeroBeams-UVLM (sec)")
scatter!([NaN], [NaN], c=:black, ms=4, msw=0, label="Nastran (Technion)")
for (i,U) in enumerate(URange)
    Wtan = tip_loss_function_Pazy(:VLM,θ,U,Λ)
    cnαVLMtan = 2π * Wtan.(s)
    rows = (vlmColumn("sweep_deg") .≈ rad2deg(Λ)) .& (vlmColumn("U_m_s") .≈ U)
    plot!(s, cnαVLMtan, c=colors[i], lw=lw, label="\$U=$U\$ m/s")
    plot!(vlmColumn("eta")[rows], vlmColumn("cn_alpha_local_per_rad")[rows], c=colors[i], lw=lw, ls=:dash, label=false)
    ref = select_ref(cnalpha_nastran, [1=>Λref, 2=>5, 3=>U], 4:5)
    scatter!(ref[1,:], ref[2,:], c=colors[i], ms=4, msw=0, label=false)
end
# if case != 1
#     plot!(legend=false)
# end
display(plt)
savefig(string(absPath,"/cnalpha_compare_VLM_Nastran_case",case,".pdf"))

println("Finished tipLossComparisonVLM_Nastran.jl")