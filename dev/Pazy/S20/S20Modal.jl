using AeroBeams

# Sweep angle [rad]
Λ = deg2rad(20)

# Tip mass configurations
configs = [:baseline, :LE, :TE]

# Meshes: :nominal and/or :refined
meshes = [:nominal, :refined]

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Number of modes to track
nModes = 15

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = 2nModes

# Initialize outputs
cases = [(config,mesh) for config in configs for mesh in meshes]
models = Vector{Model}(undef,length(cases))
problem = Array{EigenProblem}(undef,length(cases))
eigensols = Array{EigenSolution}(undef,length(cases))
nElemWing = Vector{Int}(undef,length(cases))

# Loop configurations and meshes (in-vacuo wing)
for (i,(config,mesh)) in enumerate(cases)
    display("Solving for configuration $config, mesh $mesh")
    # Model
    models[i],nElemWing[i],_ = create_Pazy(aeroSolver=QuasiSteady(),sweepAngle=Λ,tipMassConfig=config,mesh=mesh,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=false,gravityVector=zeros(3))
    # Create and solve problem
    problem[i] = create_EigenProblem(model=models[i],eigenmethod=eigenmethod,nev=nev)
    solve!(problem[i])
    # Eigensolution
    eigensols[i] = problem[i].eigensolution
end

# Get oscillatory frequencies in Hz
freqs = [[rads2Hz.(imag(λ)) for λ in eigensols[i].λ if imag(λ) > 0][1:nModes] for i in eachindex(eigensols)]

# Mode shapes of the wing
modeShapes = [eigensols[i].modeShapes[2:2:2*nModes] for i in eachindex(eigensols)]

# Chord of the wing (along the chordwise direction of the Nastran frame) and normalized position of the reference axis
_,_,chord,referenceAxis,_ = geometrical_properties_Pazy(Λ=Λ)

# Classify the modes by their dominant displacement component, in the order of frequency. Wing modes: axial (A), in-plane bending (IP), out-of-plane bending (OOP) or torsion (T), the latter with the rotation weighted by half of the chord. Rod modes (R, only if the wingtip rod is modeled as a beam): those in which the energy of the wing (the same displacement components, summed over its elements) is less than a fraction `rodModeRatio` of that of the rod (summed over its elements, including that of the FPS weights), as the rod follows the motion of the tip of the wing in the wing modes, but with a larger energy
rodModeRatio = 0.15
function mode_types(modeShapes; nElemWing, nModes)
    names = ["A","IP","OOP","T","R"]
    counts = zeros(Int,5)
    types = String[]
    for modeShape in sort(filter(m -> m.frequency > 0, modeShapes), by=m -> m.frequency)[1:nModes]
        u = reduce(hcat, [state.nodal.u2_b for state in modeShape.state])
        p = reduce(hcat, [state.nodal.p2_b for state in modeShape.state])
        energies(elements) = [sum(abs2, u[1,elements]), sum(abs2, u[2,elements]), sum(abs2, u[3,elements]), sum(abs2, 0.5*chord*p[1,elements])]
        wingEnergies = energies(1:nElemWing)
        i = argmax(wingEnergies)
        if beamWingtipRod
            rodElements = (nElemWing+2):size(u,2) # the element after those of the wing is the rigid link
            i = sum(wingEnergies) < rodModeRatio*sum(energies(rodElements)) ? 5 : i
        end
        counts[i] += 1
        push!(types, string(names[i], counts[i]))
    end
    return types
end
modeTypes = [mode_types(eigensols[i].modeShapes, nElemWing=nElemWing[i], nModes=nModes) for i in eachindex(eigensols)]

# Load reference data: natural frequencies of the Nastran models of the wing with the tip rod, flexible or rigid for the beam or inertia-only model of the rod, respectively (SOL 103, clamped at the root, in vacuo) of each configuration, and their mode shapes: translations (Nastran basic frame: x aft along the chord, y along the span, unswept, z vertical) of the leading and trailing edge points of the sections of the spar, along the span from the root, and of the grids of the tip rod, along the chord from the leading edge of the section at the rod (see extractModeShapes.py of BeamROM)
referenceDir = joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS20")
tipID = beamWingtipRod ? "flextip" : "rigidtip"
modalFreqsNastran = Dict(config => vec(readdlm(joinpath(referenceDir,"S20_$(config)_modal_frequencies_$(tipID).csv"),',')[:,3]) for config in configs)
wingShapesNastran = Dict(config => readdlm(joinpath(referenceDir,"S20_$(config)_modal_shapes_$(tipID)_wing.csv"),',',Float64,skipstart=1) for config in configs)
rodShapesNastran = Dict(config => readdlm(joinpath(referenceDir,"S20_$(config)_modal_shapes_$(tipID)_rod.csv"),',',Float64,skipstart=1) for config in configs)

# Linear interpolation of the data `ys` at the increasing points `xs`, evaluated at `x` (constant beyond the ends)
function interpolate_data(x,xs,ys)
    x <= xs[1] && return ys[1]
    x >= xs[end] && return ys[end]
    k = searchsortedlast(xs,x)
    return ys[k] + (x-xs[k])/(xs[k+1]-xs[k]) * (ys[k+1]-ys[k])
end

# Sampling points of the beam model, at the midpoints of the elements (relative to the clamp, in basis A: a3 along the span, unswept, a2 towards the leading edge and a1 vertical): those of the wing and, if the wingtip rod is modeled as a beam, of the rod (the element after those of the wing is the rigid link). The two elements at the hinge side, with the adapter and the FPS weights, are beyond the end of the rod of the Nastran data, so they are not sampled
function sampling_elements(model,nElemWing,config)
    midpoints = [(model.assemblyData.r_n[n[1]] + model.assemblyData.r_n[n[2]])/2 for n in model.assemblyData.elementNodes]
    firstRodElement = nElemWing + 2 + (config == :LE ? 2 : 0)
    lastRodElement = model.assemblyData.nElementsTotal - (config == :TE ? 2 : 0)
    return midpoints, 1:nElemWing, beamWingtipRod ? (firstRodElement:lastRodElement) : (1:0)
end

# Translations of the leading and trailing edge points of the sections of the wing and, if modeled as a beam, of the rod, at the sampling points, for a mode of the beam model, converted from basis A to the frame of `nastran_mode_vector` (span, leading edge, vertical)
function beam_mode_vector(modeShape,wingElements,rodElements)
    toNastranBasis(w) = [w[3], w[2], -w[1]]
    v = Float64[]
    for e in wingElements
        u = modeShape.state[e].midpoint.u
        p = modeShape.state[e].midpoint.p
        for η in (referenceAxis*chord, (referenceAxis-1)*chord) # position of the leading and trailing edges along a2, from the reference axis (in the section of the Nastran frame, at constant y)
            append!(v, toNastranBasis(u + cross(p,[0,η,0])))
        end
    end
    for e in rodElements
        append!(v, toNastranBasis(modeShape.state[e].midpoint.u))
    end
    return v
end

# The same for a mode of the Nastran model of the configuration, interpolated at the sampling points and converted to the frame of `beam_mode_vector` (span, leading edge, vertical: u1 = u_y, u2 = -u_x, u3 = u_z)
function nastran_mode_vector(config,mode,midpoints,wingElements,rodElements)
    wing = wingShapesNastran[config][wingShapesNastran[config][:,1] .== mode, :]
    rod = rodShapesNastran[config][rodShapesNastran[config][:,1] .== mode, :]
    toBasisA(u) = [u[2], -u[1], u[3]]
    v = Float64[]
    for e in wingElements, columns in (3:5, 6:8)
        append!(v, toBasisA([interpolate_data(midpoints[e][3],wing[:,2],wing[:,c]) for c in columns]))
    end
    for e in rodElements
        x = referenceAxis*chord - midpoints[e][2] - tan(Λ)*midpoints[e][3] # chordwise position of the element, from the leading edge of the section at its span position (shifted by the sweep)
        append!(v, toBasisA([interpolate_data(x,rod[:,2],rod[:,c]) for c in 3:5]))
    end
    return v
end

# Modal assurance criterion between two mode shape vectors
mac(a,b) = dot(a,b)^2 / (dot(a,a)*dot(b,b))

# Pair the modes of the beam model with those of Nastran by their shapes: the pair of largest MAC among the modes not paired yet is taken, until all the modes of the beam are paired
function pair_modes(MAC)
    pairedNastran = zeros(Int,size(MAC,1))
    availableBeam = trues(size(MAC,1))
    availableNastran = trues(size(MAC,2))
    for _ in 1:min(size(MAC)...)
        _,idx = findmax(MAC .* (availableBeam * availableNastran'))
        pairedNastran[idx[1]] = idx[2]
        availableBeam[idx[1]] = false
        availableNastran[idx[2]] = false
    end
    return pairedNastran
end

# Pairing of each case: Nastran mode of each beam mode, and the MAC of the pair
nastranMode = Vector{Vector{Int}}(undef,length(cases))
macPairs = Vector{Vector{Float64}}(undef,length(cases))
for (i,(config,_)) in enumerate(cases)
    midpoints,wingElements,rodElements = sampling_elements(models[i],nElemWing[i],config)
    positiveModes = sort(filter(m -> m.frequency > 0, eigensols[i].modeShapes), by=m -> m.frequency)[1:nModes]
    beamVectors = [beam_mode_vector(m,wingElements,rodElements) for m in positiveModes]
    nNastranModes = length(modalFreqsNastran[config])
    nastranVectors = [nastran_mode_vector(config,mode,midpoints,wingElements,rodElements) for mode in 1:nNastranModes]
    MAC = [mac(a,b) for a in beamVectors, b in nastranVectors]
    nastranMode[i] = pair_modes(MAC)
    macPairs[i] = [MAC[k,nastranMode[i][k]] for k in 1:nModes]
end

# Nastran frequency corresponding to each beam mode
matchedNastranFreqs = [modalFreqsNastran[cases[i][1]][nastranMode[i]] for i in eachindex(eigensols)]

# Compute relative differences
ϵ_rel_Nastran = [freqs[i] ./ matchedNastranFreqs[i] .- 1 for i in eachindex(freqs)]

# Pretty table for modal frequency comparison
data = vcat([hcat(modeTypes[i], nastranMode[i], freqs[i], matchedNastranFreqs[i], ϵ_rel_Nastran[i] .* 100, macPairs[i]) for i in eachindex(cases)]...)
table = pretty_table(
    String,
    data;
    column_labels    = ["Mode", "Nastran mode", "AeroBeams [Hz]", "Nastran [Hz]", "Δ Nastran [%]", "MAC"],
    row_group_labels = [(i-1)*nModes + 1 => "Configuration :$(cases[i][1]), mesh :$(cases[i][2])" for i in eachindex(cases)],
    title            = "Modal Frequency Comparison",
    subtitle         = "Pazy wing with 20° of sweep and the wingtip rod modeled as $(beamWingtipRod ? "a beam" : "its inertia only"): AeroBeams vs. Nastran (modes paired by their shapes, with the modal assurance criterion)",
    formatters       = [
        (v, i, j) -> (j in (3, 4) && v isa Number) ? round(v, digits=2) : v,
        (v, i, j) -> (j == 5 && v isa Number) ? string(round(v, digits=2), " %") : v,
        (v, i, j) -> (j == 6 && v isa Number) ? round(v, digits=3) : v,
    ],
)
print(table)

## Plots
# Set paths
relPath = "/dev/Pazy/S20/outputs/S20Modal"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Plot static mode shapes
colors = cgrad(:rainbow, nModes, categorical=true)
for (i,(config,mesh)) in enumerate(cases)
    modesPlot = plot_mode_shapes(problem[i],scale=1,nModes=nModes,modeLabels=modeTypes[i],modalColorScheme=colors,view=(45,15),plotAxes=false,legendPos=(0.7,0.95),save=true,savePath=string(relPath,"/S20$(rodModel)Modal_",config,"_",mesh,".pdf"))
    display(modesPlot)
end

# Animation for each mode shape with refined mesh
for (i,(config,mesh)) in enumerate(cases)
    mesh == :refined || continue
    title = String(config) * " configuration, " * String(mesh) * " mesh "
    for mode in 1:nModes
        modeAnim = plot_mode_shapes_animation(problem[i],modeShapes=modeShapes[i][mode:mode],modeNumbers=[mode],modalColorScheme=[colors[mode]],nFramesPerCycle=21,fps=24,scale=1,view=(45,15),legendPos=:top,plotSteady=false,plotBCs=false,plotAxes=false,displayProgress=false,save=true,savePath=string(relPath,"/S20$(config)$(rodModel)Modal_mode",mode,".gif"),title=title)
        display(modeAnim)
    end
end

# Montage of the static mode shapes of the refined mesh, side by side, for the selected modes (labels as in mode_types) of S20TE
ind = 6 # Index of the case corresponding to S20TE in the `cases` array
montageLabels = ["OOP1","OOP2","T1","OOP3","IP1","R1","T2","OOP4"]
montageColors = cgrad(:rainbow, length(montageLabels), categorical=true)
orderedModeShapes = sort(filter(m -> m.frequency > 0, eigensols[ind].modeShapes), by=m -> m.frequency)[1:nModes]
cellSize = (500,500)
montageModes = [findfirst(==(label), modeTypes[ind]) for label in montageLabels]
montagePlots = map(montageModes, montageColors) do mode, color
    plot_mode_shapes(problem[ind],modeShapes=orderedModeShapes[mode:mode],modeNumbers=[mode],modalColorScheme=[color],scale=1,view=(45,15),showLegend=false,plotSteady=false,plotBCs=false,plotAxes=false,avoidDistortion=true,plotSize=cellSize)
end
montageFile = string(absPath,"/S20$(cases[ind][1])$(rodModel)ModalMontage.pdf")

# Montage with tight spacing: each panel is saved on its own (without title), trimmed on the sides and on the vertical to the extent of its content (measured with ghostscript), and the trimmed panels are placed side by side with LaTeX at a fixed gap, with their titles (label and frequency in two lines) set right above. The tools are searched in explicit directories, as the PATH of the Julia process may not include them (e.g., when Julia is started from an IDE)
montageGap = 10 # [pt] horizontal gap between the panels
montageTitleGap = 2 # [pt] gap between the title and the top of the panels
montageFontSize = 14 # [pt] font size of the titles
montageTopMargin = 4 # [pt] margin above the titles, which would otherwise be clipped by the tight page
montagePad = 5 # [pt] whitespace kept around the content of the panels
searchDirs = vcat(["/usr/local/bin","/opt/homebrew/bin","/Library/TeX/texbin"], split(get(ENV,"PATH",""),":"))
function find_tool(name)
    k = findfirst(d -> isfile(joinpath(d,name)), searchDirs)
    @assert !isnothing(k) "$name not found: install a LaTeX distribution (pdflatex) and ghostscript (gs)"
    return joinpath(searchDirs[k],name)
end
toolEnv = "PATH" => join(searchDirs,":")
gs,pdflatex = find_tool("gs"),find_tool("pdflatex")
# Bounding box [x0,y0,x1,y1] of the content of a PDF page. If ghostscript reports none (e.g., a PDF without content), the whole cell is kept, with a warning showing the output of ghostscript
function content_bbox(file)
    output = IOBuffer()
    run(pipeline(addenv(`$gs -q -dBATCH -dNOPAUSE -sDEVICE=bbox $file`,toolEnv), stdout=output, stderr=output))
    text = String(take!(output))
    m = match(r"%%HiResBoundingBox: (.*)", text)
    if isnothing(m)
        @warn "no content bounding box for $file ($(filesize(file)) bytes), keeping the whole cell. ghostscript output: $(strip(text))"
        return [0.0, 0.0, Float64(cellSize[1]), Float64(cellSize[2])]
    end
    return parse.(Float64, split(m.captures[1]))
end
mktempdir() do dir
    panelFiles = [string("panel",k,".pdf") for k in eachindex(montagePlots)]
    for (plt,file) in zip(montagePlots,panelFiles)
        savefig(plt, joinpath(dir,file))
    end
    bboxes = [content_bbox(joinpath(dir,file)) for file in panelFiles]
    # Common vertical range, so that the panels remain aligned
    y0 = max(minimum(b[2] for b in bboxes) - montagePad, 0)
    y1 = min(maximum(b[4] for b in bboxes) + montagePad, cellSize[2])
    includes = map(panelFiles, bboxes, montageLabels, montageModes) do file,b,label,mode
        x0 = max(b[1] - montagePad, 0)
        x1 = min(b[3] + montagePad, cellSize[1])
        frequency = round(orderedModeShapes[mode].frequency/(2π),digits=2)
        string("{\\fontsize{",montageFontSize,"}{",1.2*montageFontSize,"}\\selectfont\\sffamily\\shortstack{",label,"\\\\(",frequency,"\\,Hz)\\\\[",montageTitleGap,"bp]\\includegraphics[trim=",x0," ",y0," ",cellSize[1]-x1," ",cellSize[2]-y1,",clip]{",file,"}}}")
    end
    write(joinpath(dir,"montage.tex"), string("\\documentclass[border={0pt 0pt 0pt ",montageTopMargin,"pt}]{standalone}\n\\usepackage{graphicx}\n\\begin{document}%\n", join(includes, string("%\n\\hspace{",montageGap,"bp}%\n")), "%\n\\end{document}\n"))
    cd(dir) do
        run(pipeline(addenv(`$pdflatex -interaction=nonstopmode -halt-on-error montage.tex`,toolEnv), stdout=devnull))
    end
    cp(joinpath(dir,"montage.pdf"), montageFile, force=true)
end

println("Finished S20Modal.jl")