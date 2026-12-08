include(joinpath(@__DIR__,"PazyModalCommon.jl"))

# Natural frequency "level diagram" of the Pazy wings: the modes of each configuration, with the wingtip rod modeled as a beam (left column) and with its inertia only (right column), at the frequency of the AeroBeams model. In the middle column, the squares are the Nastran modes (flextip reference for the beam-rod and rigidtip reference for the inertia-rod), each connected to the same mode of its AeroBeams approach, showing the shift of the torsional modes and the position of the rod modes among those of the wing

# Mesh
mesh = :refined

# Maximum number of modes of each case
nModes = 15

# MAC threshold for valid modes, and upper frequency of the plot
macThreshold = 0.8
fmax = 850

# Family colors
familyColors = Dict("OOP"=>:royalblue, "T"=>:crimson, "IP"=>:seagreen, "R"=>:darkorange, "A"=>:gray)
familyNames = Dict("OOP"=>"Out-of-plane bending", "T"=>"Torsion", "IP"=>"In-plane bending", "R"=>"Rod bending")

# Solve the cases
results = [(
    modal_comparison(case,beamRod=true,mesh=mesh,nModes=nModes,macThreshold=macThreshold),
    modal_comparison(case,beamRod=false,mesh=mesh,nModes=nModes,macThreshold=macThreshold)
    ) for case in pazyCases]

## Plots
# Set paths
relPath = "/dev/Pazy/General/outputs/PazyModalFrequencyLevels"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot options
ts = 16
hs = 10
fs = 20
lfs = 12
tt = 9
lw = 3
psize = (1200,1000)

# Horizontal position of the columns (center and half-width) and frequency limits
xOffset = 0.26
halfWidth = 0.03

# Horizontal offset of the Nastran squares from the center column, and tolerance [decades] for the labels of close frequencies
nxOffset = 0.05
labelTol = 0.04

# y-ticks and labels for the frequency axis
yticks = [4,10,30,100,300,fmax]
ytick_labels = ["4","10","30","100","300",string(fmax)]

# Vertical offsets [decades] of the labels of the frequencies `freqs`: consecutive frequencies (in sorted order) closer than `tol` decades are pushed apart, each one away from the other, until their labels are `tol` decades apart
function label_offsets(freqs; tol)
    logf = log10.(freqs)
    order = sortperm(logf)
    y = logf[order]
    for _ in 1:100
        for j in 2:length(y)
            d = y[j] - y[j-1]
            if d < tol
                y[j-1] -= (tol-d)/2
                y[j] += (tol-d)/2
            end
        end
    end
    offsets = zeros(length(freqs))
    offsets[order] = y - logf[order]
    return offsets
end

plt = plot(size=psize, xlims=(0.4,length(pazyCases)+0.6), ylims=(3,fmax), yscale=:log10, yticks=(yticks, ytick_labels), xticks=(1:length(pazyCases),[case.name for case in pazyCases]), ylabel="Natural frequency [Hz]", tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, legend=(0.12,0.27), legend_columns=3, framestyle=:box, grid=true, minorgrid=false, left_margin=10mm)
# Legend entries (placed in the band of frequencies without modes): mode families, Nastran reference and its connection to the modes of AeroBeams
for family in ["OOP","T","IP","R"]
    plot!([NaN], [NaN], lw=lw, c=familyColors[family], label=familyNames[family])
end
scatter!([NaN], [NaN], m=:square, ms=4, c=:black, msw=0, label="Nastran (NX)")
plot!([NaN], [NaN], lw=lw/3, c=:gray, label="Paired modes (MAC > " * string(macThreshold) * ")")
for (i,(beam,inertia)) in enumerate(results)
    for (res,x,halign,sgn) in ((beam,i-xOffset,:right,-1), (inertia,i+xOffset,:left,1))
        # All the modes are shown, but those with a MAC below `macThreshold` with their Nastran counterpart are faded
        shown = eachindex(res.freqs)
        offsets = label_offsets(res.freqs[shown], tol=labelTol)
        for (k,dy) in zip(shown,offsets)
            f = res.freqs[k]
            family = mode_family(res.types[k])
            plot!([x-halfWidth,x+halfWidth], [f,f], lw=lw, c=familyColors[family], label=false)
            annotate!(x+sgn*(halfWidth+0.02), f*10^dy, text(mode_label(res.types[k]), tt, halign, familyColors[family]))
        end
    end
    # Connect each mode of the two approaches to its Nastran counterpart (square in the middle column)
    for (res,x,xNx) in ((beam,i-xOffset+halfWidth,i-nxOffset), (inertia,i+xOffset-halfWidth,i+nxOffset))
        for k in findall(res.valid)
            fNx = res.nastranFreqs[k]
            plot!([x,xNx], [res.freqs[k],fNx], lw=lw/3, ls=:solid, c=:gray, label=false)
            scatter!([xNx], [fNx], m=:square, ms=4, c=:black, msw=0, label=false)
        end
    end
    annotate!(i-xOffset, 3.3, text("beam-rod", hs, :center, :black))
    annotate!(i, 3.3, text("NX", hs, :center, :black))
    annotate!(i+xOffset, 3.3, text("inertia-rod", hs, :center, :black))
end
display(plt)
savefig(string(absPath,"/PazyModalFrequencyLevels.pdf"))

println("Finished PazyModalFrequencyLevels.jl")