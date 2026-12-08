include(joinpath(@__DIR__,"PazyModalCommon.jl"))

# Difference between the natural frequencies of AeroBeams and Nastran over the frequency of Nastran, for all the configurations (colors), mode families (markers), meshes (rows: nominal and refined) and wingtip rod models (columns: beam-rod and inertia-rod). It replaces the tables of frequencies of each wing, showing the trend of the error with the frequency

# Maximum number of modes of each case
nModes = 15

# Family markers
familyMarkers = Dict("OOP"=>:circle, "T"=>:rect, "IP"=>:diamond, "R"=>:utriangle, "A"=>:star5)
familyNames = Dict("OOP"=>"OOP", "T"=>"T", "IP"=>"IP", "R"=>"R")
colors = cgrad(:rainbow, length(pazyCases), categorical=true)

# Solve the cases
rodModels = [(true,"Beam-rod"), (false,"Inertia-rod")]
results = Dict((case.name,rod,mesh) => modal_comparison(case,beamRod=rod,mesh=mesh,nModes=nModes) for case in pazyCases, (rod,_) in rodModels, mesh in (:nominal,:refined))

## Plots
# Set paths
relPath = "/dev/Pazy/General/outputs/PazyModalFrequencyError"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot options
ts = 14
hs = 10
fs = 20
lfs = 12
tt = 9
lw = 3
ms = 4
psize = (1200,800)
fmax = [600, 800]

# Limits and ticks of the y axis of each column (beam-rod and inertia-rod) [%]
ylimsRod = [(-5,10), (-15,25)]
yticksRod = [-5:5:10, -15:5:25]

# Limits of the error band highlighted [%]
band = 2

meshes = [(:nominal,"nominal mesh"), (:refined,"refined mesh")]

panels = []
for (r,(mesh,meshName)) in enumerate(meshes), (c,(rod,rodName)) in enumerate(rodModels)
    topLeft = r == 1 && c == 1
    bottomRow = r == length(meshes)
    plt = plot(xlims=[3,fmax[c]], ylims=ylimsRod[c], yticks=(yticksRod[c]), xscale=:log10, xticks= ([4,10,30,100,300,fmax[c]],[ "4","10","30","100","300",string(fmax[c])]), xlabel=bottomRow ? "Nastran frequency [Hz]" : "", ylabel=c == 1 ? "AB \$-\$ NX [%]" : "", title="$rodName, $meshName", tickfont=font(ts), guidefont=font(fs), titlefont=font(fs), legendfontsize=lfs, legend_columns=2, legend=topLeft ? (0.12,0.9) : false, framestyle=:box, left_margin=c == 1 ? 10mm : 0mm, bottom_margin=10mm, right_margin=5mm)
    plot!([3,fmax[c],fmax[c],3], [-band,-band,band,band], seriestype=:shape, c=:gray, alpha=0.12, lw=0, label="\$\\pm$(band)\$%")
    plot!([3,fmax[c]], [0,0], c=:black, lw=1, label=false)
    # Legend entries
    if topLeft
        # The legend is filled row by row in two columns (the band is the first entry), so the entries are interleaved to put the families in the left column and the cases in the right column
        scatter!([NaN],[NaN], m=:circle, ms=ms, c=colors[1], msw=0, label=pazyCases[1].name)
        for (family,i) in zip(["T","R","OOP","IP"], 2:5)
            scatter!([NaN],[NaN], m=familyMarkers[family], ms=ms, c=:white, mc=:white, msc=:black, label=familyNames[family])
            scatter!([NaN],[NaN], m=:circle, ms=ms, c=colors[i], msw=0, label=pazyCases[i].name)
        end
    end
    for (i,case) in enumerate(pazyCases)
        res = results[(case.name,rod,mesh)]
        for family in ["OOP","T","IP","R","A"]
            ks = [k for k in findall(res.valid) if mode_family(res.types[k]) == family]
            isempty(ks) && continue
            scatter!(res.nastranFreqs[ks], res.error[ks], m=familyMarkers[family], ms=ms, c=colors[i], msw=0.5, msc=:black, label=false)
        end
    end
    push!(panels,plt)
end
fig = plot(panels..., layout=(length(meshes),length(rodModels)), size=psize)
display(fig)
savefig(string(absPath,"/PazyModalFrequencyError.pdf"))

println("Finished PazyModalFrequencyError.jl")