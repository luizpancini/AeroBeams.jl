include(joinpath(@__DIR__,"PazyModalCommon.jl"))

# Difference between the natural frequencies of AeroBeams and the ground vibration tests (GVTs) for the first modes of each configuration, with the wingtip rod modeled as a beam (filled markers) or with its inertia only, with (hollow markers) and without (crosses) the ad hoc correction of the tip inertia. The wing is under gravity and with structural damping. The band highlights the maximum difference of the models with the GVTs

# Solve the cases
results = [(gvt_comparison(case,beamRod=true), gvt_comparison(case,beamRod=false,inertiaCorrection=true), gvt_comparison(case,beamRod=false,inertiaCorrection=false)) for case in pazyCases]

## Plots
# Set paths
relPath = "/dev/Pazy/General/outputs/PazyModalGVT"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot options
ts = 10
fs = 16
lfs = 12
tt = 7
lw = 1
ms = 6
msw = 1.5
alpha = 0.12
psize=(900,600)

# Maximum difference to highlight [%]
band = 4

# Rows of the plot: configuration and mode, from the top
rows = [(i,k) for i in eachindex(pazyCases) for k in eachindex(gvtModeTypes)]
yPos(i,k) = (i-1)*(length(gvtModeTypes)+1) + k # blank row between configurations
colors = cgrad(:rainbow, length(gvtModeTypes), categorical=true)

plt = plot(size=psize, xlims=(-5,12), ylims=(0,yPos(length(pazyCases),length(gvtModeTypes))+1), xticks=-4:2:12, yflip=true, xlabel="AeroBeams \$-\$ GVT [%]", yticks=(yPos.(first.(rows),last.(rows)),[string(pazyCases[i].name,"  ",mode_label(gvtModeTypes[k])) for (i,k) in rows]), tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=:topright, framestyle=:box, left_margin=4mm)

plot!([-band,band,band,-band], [-1,-1,yPos(length(pazyCases),length(gvtModeTypes))+2,yPos(length(pazyCases),length(gvtModeTypes))+2], seriestype=:shape, c=:gray, alpha=alpha, lw=0, label="\$\\pm$(band)\$%")

plot!([0,0], [0,yPos(length(pazyCases),length(gvtModeTypes))+1], c=:black, lw=1, label=false)

scatter!([NaN],[NaN], m=:circle, ms=ms, c=:black, label="Beam-rod")
scatter!([NaN],[NaN], m=:circle, ms=ms+3, c=:white, msc=:black, msw=msw, label="Inertia-rod, corrected")
scatter!([NaN],[NaN], m=:xcross, ms=ms+1, c=:black, msc=:black, msw=msw, label="Inertia-rod, uncorrected")

for (i,(beam,inertia,uncorrected)) in enumerate(results), k in eachindex(gvtModeTypes)
    y = yPos(i,k)
    errors = [beam.error[k],inertia.error[k],uncorrected.error[k]]
    plot!([minimum(errors),maximum(errors)], [y,y], c=:gray, lw=lw, label=false)
    # The larger hollow marker is drawn first, and the cross last, so that all of them are seen when the models agree
    scatter!([inertia.error[k]], [y], m=:circle, ms=ms+3, c=:white, msc=colors[k], msw=msw, label=false)
    scatter!([beam.error[k]], [y], m=:circle, ms=ms, c=colors[k], msw=0, label=false)
    scatter!([uncorrected.error[k]], [y], m=:xcross, ms=ms+1, c=colors[k], msc=colors[k], msw=msw, label=false)
end

display(plt)
savefig(string(absPath,"/PazyModalGVT.pdf"))

println("Finished PazyModalGVT.jl")