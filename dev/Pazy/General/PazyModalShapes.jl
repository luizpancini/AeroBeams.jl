include(joinpath(@__DIR__,"PazyModalCommon.jl"))

# Mode shapes of the wings along the span: out-of-plane displacement of the reference axis and torsion (as the out-of-plane displacement of the section edges, half of the chord from the axis) of AeroBeams (lines) and Nastran (markers), for some modes, for each configuration and wingtip rod model. Each mode is scaled by the largest displacement of AeroBeams and the Nastran shape is scaled to match that of AeroBeams in the least-squares sense. The MAC of the OOP and of the torsion components alone are also printed, as the MAC of the complete shapes is dominated by the largest displacements

# Mesh
mesh = :refined

# Modes to show: the first modes of each wing. In the S0 the second torsion and fourth bending modes (as well as the third torsion) are mixed with the modes of the wingtip rod, so the following ones are shown instead
defaultModeTypes = ["OOP-1","OOP-2","T-1","OOP-3","T-2","OOP-4"]
modeTypesOf = Dict(case.name => case.name == "S0" ? ["OOP-1","OOP-2","T-1","OOP-3","T-2","OOP-4"] : defaultModeTypes for case in pazyCases)

## Plots
# Set paths
relPath = "/dev/Pazy/General/outputs/PazyModalShapes"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot options
ts = 11
fs = 16
lfs = 12
lw = 2
ms = 3
msw = 0
psize=(1200,800)
modeColors = cgrad(:rainbow, length(defaultModeTypes), categorical=true)

# OOP and torsion components (axis displacement and half-chord torsion) of a sampled shape vector (translations of the leading and trailing edge points of each wing element, as in `modal_comparison`)
function wing_components(v, nElements)
    zLE = [v[6(e-1)+3] for e in 1:nElements]
    zTE = [v[6(e-1)+6] for e in 1:nElements]
    return (axis=(zLE .+ zTE)/2, torsion=(zLE .- zTE)/2)
end

for case in pazyCases, (beamRod,rodModel) in ((true,"BeamRod"), (false,"InertiaRod"))

    # Solve the case
    res = modal_comparison(case,beamRod=beamRod,mesh=mesh)
    modeTypes = modeTypesOf[case.name]
    span = res.wingNodeSpans
    L = maximum(span)
    yNastran = res.wingShapesNastran[res.wingShapesNastran[:,1] .== 1,2]
    nWing = length(res.wingElements)

    # Extract the mode shapes for the current case and wingtip rod model
    shapes = []
    for (p,type) in enumerate(modeTypes)
        k = findfirst(==(type),res.types)
        isnothing(k) && continue
        beam = res.nodalShapes[k]
        # Nastran shape at the points of the data
        nastranRaw = res.wingShapesNastran[res.wingShapesNastran[:,1] .== res.nastranMode[k],:]
        zLE, zTE = nastranRaw[:,5], nastranRaw[:,8]
        nastran = (axis=(zLE .+ zTE)/2, torsion=(zLE .- zTE)/2)
        # Scale and sign
        s = maximum(abs.(vcat(beam.axis,beam.torsion)))
        nastranVector = res.nastranVectors[res.nastranMode[k]]
        α = dot(res.beamVectors[k],nastranVector)/dot(nastranVector,nastranVector) # least-squares scale of the Nastran shape to that of the beam (including the sign)
        # MAC of the components alone
        cb, cn = wing_components(res.beamVectors[k],nWing), wing_components(nastranVector,nWing)
        println(case.name, " ", rodModel, " ", rpad(mode_label(type),5), " MAC = ", round(res.macPairs[k],digits=4), ", OOP component alone = ", round(mac(cb.axis,cn.axis),digits=4), ", torsion component alone = ", round(mac(cb.torsion,cn.torsion),digits=4))
        push!(shapes,(type=type,freq=res.freqs[k],mac=res.macPairs[k],beam=beam,nastran=nastran,s=s,α=α))
    end

    # Figure with one panel per component (OOP on top, torsion below), all modes in each panel
    oopPlot = plot(xlims=(0,1), ylims=(-1.1,1.1), xlabel="", ylabel="Normalized OOP disp.", tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=:outertop, legend_columns=4, framestyle=:box, left_margin=5mm)
    torPlot = plot(xlims=(0,1), ylims=(-1.1,1.1), xlabel="Normalized span", ylabel="Normalized torsional disp.", tickfont=font(ts), guidefont=font(fs), legend=false, framestyle=:box, left_margin=5mm, bottom_margin=5mm)
    for (q,sh) in enumerate(shapes)
        c = modeColors[q]
        lbl = string(mode_label(sh.type)," (MAC ",round(sh.mac,digits=3),")")
        plot!(oopPlot, span./(res.L*cos(res.Λ)), sh.beam.axis./sh.s, c=c, lw=lw, label=lbl)
        scatter!(oopPlot, yNastran./maximum(yNastran), sh.α.*sh.nastran.axis./sh.s, c=c, ms=ms, msw=msw, label="")
        plot!(torPlot, span./(res.L*cos(res.Λ)), sh.beam.torsion./sh.s, c=c, lw=lw, label="")
        scatter!(torPlot, yNastran./maximum(yNastran), sh.α.*sh.nastran.torsion./sh.s, c=c, ms=ms, msw=msw, label="")
    end
    # Legend entries explaining the line and marker styles
    plot!(oopPlot, [], [], c=:black, lw=lw, label="AeroBeams (lines)")
    scatter!(oopPlot, [], [], c=:black, ms=ms, msw=msw, label="Nastran (markers)")
    fig = plot(oopPlot, torPlot, layout=(2,1), size=psize)
    display(fig)
    savefig(string(absPath,"/$(case.name)$(rodModel)ModalShapesComponents.pdf"))

end

println("Finished PazyModalShapes.jl")