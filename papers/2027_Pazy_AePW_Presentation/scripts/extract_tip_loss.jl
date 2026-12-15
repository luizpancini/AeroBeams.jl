"""
Extracts the spanwise tip loss functions plotted in main.tex from test/referenceData/Pazy/tipLossFunction_VLM.csv (fixed-shape tangent slope, UVLM-based).

Run from this folder: julia scripts/extract_tip_loss.jl
Outputs (space-separated, first column is the normalized span position xi = s/15):
  data/tip_loss_sweep.dat: undeformed wings (root pitch 0 deg, U = 0.01 m/s) with 0, 10 and 20 deg of sweep
  data/tip_loss_speed.dat: S20 wing with 10 deg of root pitch at 0.01, 30, 60 and 90 m/s
"""

using Printf

root = normpath(joinpath(@__DIR__, "..", "..", ".."))
lines = filter(!isempty, strip.(readlines(joinpath(root, "test", "referenceData", "Pazy", "tipLossFunction_VLM.csv"))))
header = strip.(split(lines[1], ','))
rows = [parse.(Float64, strip.(split(line, ','))) for line in lines[2:end]]
nStations = length(header) - 3


function varpi(sweep, aoa, U)
    for r in rows
        if r[1] == sweep && r[2] == aoa && r[3] == U
            return r[4:end]
        end
    end
    error("no data for sweep=$sweep, aoa=$aoa, U=$U")
end


function write_table(path, labels, curves)
    open(path, "w") do f
        println(f, "xi ", join(labels, " "))
        for i in 1:nStations
            println(f, @sprintf("%.6f", (i - 1) / (nStations - 1)), " ", join((@sprintf("%.6f", c[i]) for c in curves), " "))
        end
    end
end


out = joinpath(@__DIR__, "..", "data")
mkpath(out)
write_table(joinpath(out, "tip_loss_sweep.dat"), ["L0", "L10", "L20"], [varpi(s, 0.0, 0.01) for s in (0.0, 10.0, 20.0)])
write_table(joinpath(out, "tip_loss_speed.dat"), ["U0", "U30", "U60", "U90"], [varpi(20.0, 10.0, U) for U in (0.01, 30.0, 60.0, 90.0)])