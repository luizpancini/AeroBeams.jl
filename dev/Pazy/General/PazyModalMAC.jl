include(joinpath(@__DIR__,"PazyModalCommon.jl"))

# Modal assurance criterion (MAC) between the first modes of AeroBeams (rows, in ascending order of frequency) and the modes of Nastran (columns, in the order of Nastran, up to the highest one that is paired with a mode of AeroBeams), for each configuration and wingtip rod model. The columns are labeled with the modes of AeroBeams they are paired with (the Hungarian method on the MAC, see `pair_modes`), which are marked with dots, so that the off-diagonal terms show the modes that are similar and could be mistaken for each other, and the modes of which the order differs between the models

# Mesh and number of modes of AeroBeams
mesh = :refined
nModes = 15

## Plots
# Set paths
relPath = "/dev/Pazy/General/outputs/PazyModalMAC"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot options
ts = 9
fs = 14
lfs = 12
ms = 3
psize = (800,1200)

# Layout of the panels: S0 and the colorbar in the first row, the S10 wings in the second and the S20 wings in the third
panelOrder = [1, 0, 2, 3, 4, 5]

for (rod,rodName) in ((true,"BeamRod"), (false,"InertiaRod"))
    panels = []
    for (p,i) in enumerate(panelOrder)
        # Panel with the colorbar
        if i == 0
            push!(panels, scatter([NaN], [NaN], zcolor=[0.0], clims=(0,1), c=:viridis, colorbar=true, colorbar_title="MAC", framestyle=:none, label=false, tickfont=font(ts), colorbar_titlefontsize=lfs))
            continue
        end
        case = pazyCases[i]
        res = modal_comparison(case,beamRod=rod,mesh=mesh,nModes=nModes)
        # Nastran modes in the matrix: from the first to the highest one paired with the modes of AeroBeams
        nNastran = maximum(res.nastranMode)
        rowLabels = mode_label.(res.types)
        colLabels = [let k = findfirst(==(j),res.nastranMode); isnothing(k) ? "NX$j" : rowLabels[k] end for j in 1:nNastran]
        plt = heatmap(1:nNastran, 1:nModes, res.MAC[:,1:nNastran], clims=(0,1), c=:viridis, yflip=true, aspect_ratio=:equal, xlims=(0.5,nNastran+0.5), ylims=(0.5,nModes+0.5), xticks=(1:nNastran,colLabels), yticks=(1:nModes,rowLabels), xrotation=60, tickfont=font(ts), title=case.name, titlefont=font(fs), colorbar=false, framestyle=:box, xlabel=p > 4 ? "Nastran" : "", ylabel=p in (1,3,5) ? "AeroBeams" : "", guidefont=font(fs), left_margin=5mm, bottom_margin=3mm)
        scatter!(res.nastranMode, 1:nModes, m=:circle, ms=ms, c=:white, msc=:black, msw=0.5, label=false)
        push!(panels,plt)
    end
    fig = plot(panels..., layout=(3,2), size=psize)
    display(fig)
    savefig(string(absPath,"/Pazy$(rodName)ModalMAC.pdf"))
end

println("Finished PazyModalMAC.jl")