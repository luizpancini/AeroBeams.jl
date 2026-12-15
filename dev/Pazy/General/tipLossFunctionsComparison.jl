using AeroBeams

# Sweep angle
Λ = deg2rad(20)

# Pitch angle
θ = deg2rad(3)

# Airspeed [m/s]
U = 70

# Span domain
s = 0:0.01:1

# VLM distributions: the tip loss function (tangent slope) of the model, and the secant slope (cn/α_local normalized by 2π, the load of the VLM equilibrium per local incidence) from the VLM data at the grid conditions, which the model reproduces by adding the induced incidence to the local incidence
ϖtan = tip_loss_function_Pazy(:VLM,θ,U,Λ)
vlmDir = joinpath(pkgdir(AeroBeams), "test", "referenceData", "PazyVLM", string("aoa",replace(string(round(rad2deg(θ),digits=1)),".0"=>"","."=>"p"),"deg"))
vlmData, vlmHeader = readdlm(joinpath(vlmDir, "spanwise_cn_alpha.csv"), ',', header=true)
vlmColumn(name) = vlmData[:, findfirst(==(name), vec(vlmHeader))]
vlmRows = (vlmColumn("sweep_deg") .≈ rad2deg(Λ)) .& (vlmColumn("U_m_s") .≈ U)
ηsec = vlmColumn("eta")[vlmRows]
ϖsec = vlmColumn("cn_alpha_local_per_rad")[vlmRows] / 2π

# Load reference data (from AePW4 meetings)
# Columns: sweep angle [deg], root pitch [deg], airspeed [m/s], normalized span, cnα [1/rad]
cnalpha_nastran, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/Pazy/cnalpha_nastran.csv", ','; header=true)
# Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))

# ID string
IDstr = string("Lambda",round(Int,rad2deg(Λ)),"_aoa",round(Int,rad2deg(θ)),"_U",U)

## Plots
# Set paths
relPath = "/dev/Pazy/General/outputs/tipLossFunctionsComparison"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot normalized normal force distribution at the specified condition
colors = cgrad(:rainbow, 2, categorical=true)
plt = plot(xlims=[0,1], ylims=[0,1.25], xlabel="Normalized span", ylabel="\$ W(s) = C_{n_\\alpha}/2\\pi\$", title=string("\$\\Lambda=",round(Int,rad2deg(Λ)),"^\\circ\$",", \$\\alpha_r=",round(Int,rad2deg(θ)),"^\\circ\$",", \$U=",U," \$ m/s"), tickfont=font(10), guidefont=font(16), legendfontsize=12, legend=:bottomleft)
plot!(s, ϖtan.(s), c=colors[2], lw=2, ls=:dashdot, label="AeroBeams-VLM (tan)")
plot!(ηsec, ϖsec, c=colors[1], lw=2, ls=:dash, label="AeroBeams-VLM (sec)")
if Λ ≈ deg2rad(0) && θ ≈ deg2rad(5)
    i = Int(U/10)
    ref = select_ref(cnalpha_nastran, [1=>0, 2=>5, 3=>U], 4:5)
    scatter!(ref[1,:], ref[2,:]/2π, c=:black, ms=4, msw=0, label="Nastran (Technion)")
elseif Λ ≈ deg2rad(20) && θ ≈ deg2rad(5)
    i = Int(U/10)
    ref = select_ref(cnalpha_nastran, [1=>20, 2=>5, 3=>U], 4:5)
    scatter!(ref[1,:], ref[2,:]/2π, c=:black, ms=4, msw=0, label="Nastran (Technion)")
end
display(plt)
savefig(string(absPath,"/cnalpha_",IDstr,".pdf"))

println("Finished tipLossFunctionsComparison.jl")