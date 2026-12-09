using AeroBeams

# Convergence study of the calibration of the wingtip rod of the Pazy wing with 20 degrees of sweep modeled as a beam (create_Pazy with beamWingtipRod=true) with respect to its number of elements (`nElementsWingtipRod`), with the natural frequencies and mode shapes of the Nastran models with the flexible tip rod (SOL 103, clamped at the root, in vacuo) of the LE and TE configurations. The calibrated parameters are the limits of the effectively rigid parts of the rod, glued to the wing along the chord, for the bending in the plane of the wing and out of it (`tied` in `wingtip_rod_Pazy`): the effective clamps of the cantilevers of the rod beyond the chord, common to both configurations. The factors of the springs around the hinge of the breaking beam (`hinge.springFactors`, of the TE configuration only, as the LE configuration of the S20 has no breaking beam: the FPS weights are rigidly attached to the rod) are not calibrated, and are 1 (the stiffness of the breaking beam): the breaking beam of the S20 is much stiffer than that of the S10 (6 mm of diameter and 2 mm of length), and the frequencies of the first 15 modes of Nastran change by less than 0.03% for 10% of change in the factors, so they do not determine them. The same goes for the spring in torsion, as the FPS weights have no inertia about the axis of the rod
# The modes of the beam model are paired with those of Nastran by their shapes (modal assurance criterion, as in S20Modal.jl), and the parameters minimize the relative errors of the frequencies of the rod modes and of the wing modes affected by the rod, with a weak prior at the starting values (Levenberg-Marquardt with finite difference Jacobian). The calibration is repeated for each number of elements of the rod, and the results are plotted against it

# Tip mass configurations, mesh and sweep angle [rad]
configs = [:LE, :TE]
mesh = :refined
Λ = deg2rad(20)

# Numbers of elements of the wingtip rod beam in the convergence study (without the extension to the FPS weights): from the minimum for this rod (see `create_wingtip_rod_beams_Pazy`) up to 30. Number of modes of the beam model to pair, and eigensolver
nElementsWingtipRodRange = 6:25
nModes = 20
nev = 2*nModes

# Nastran modes in the calibration for each configuration (the modes that the limits of the rigid parts of the rod affect, with a good pairing: the first torsion mode of the wing, the modes of the rod in the plane of the wing, and the modes of the wing and of the rod in out-of-plane bending and torsion that the rod affects) and their weights (the first mode of the rod in the plane is the one that matters most to the flutter: mode 4 of the LE configuration, in which the FPS weights move in the plane, and mode 5 of the TE one, the first in-plane mode of the wing, coupled with the rod)
calibratedModes = vcat(1:15)
weights = Dict((:LE,3) => 5, (:LE,4) => 5, (:TE,3) => 5, (:TE,5) => 5)

# Nastran modes of the convergence study of each configuration: the first torsion mode (T1) and the rod modes in the plane of the wing (R1 and R2), as paired with the beam modes in S20Modal.jl (refined mesh), and their labels in the plots
plotModes = Dict(:LE => [3,4,12], :TE => [3,5,10])
plotLabels = [string(config," ",name," (mode ",mode,")") for config in configs for (name,mode) in zip(["T1","R1","R2"],plotModes[config])]

# Starting values (the limits of the rigid parts are x-coordinates of the Nastran frame, in mm: those calibrated for the S10, relative to the leading edge of the tip section, at x = 189.74 mm, 8.3 to 81.2 mm in the plane of the wing and 13.8 to 68.1 mm out of it), their bounds, and the standard deviations of the weak prior and of the errors of the frequencies [mm, %]
parameterNames = ["inPlane start [mm]", "inPlane end [mm]", "outOfPlane start [mm]", "outOfPlane end [mm]"]
p0 = [198.04, 270.94, 203.54, 257.84]
xSpar = 0.233110959158846 # x-coordinate of the tip node of the spar [m]
xLERod, xTERod = 0.13263, 0.33202 # ends of the rod [m]
lowerBounds = [1000*xLERod+8, 1000*xSpar+8, 1000*xLERod+8, 1000*xSpar+8]
upperBounds = [1000*xSpar-8, 1000*xTERod-8, 1000*xSpar-8, 1000*xTERod-8]
priorStd = [15.0, 15.0, 15.0, 15.0]
frequencyStd = 0.5

# Load reference data: natural frequencies of the Nastran models and their mode shapes: translations (Nastran basic frame: x aft along the chord, y along the span, unswept, z vertical) of the leading and trailing edge points of the sections of the spar, along the span from the root, and of the grids of the tip rod, along the chord from the leading edge of the section at the rod (see extractModeShapes.py of BeamROM)
referenceDir = joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS20")
modalFreqsNastran = Dict(config => vec(readdlm(joinpath(referenceDir,"S20_$(config)_modal_frequencies_flextip.csv"),',')[:,3]) for config in configs)
wingShapesNastran = Dict(config => readdlm(joinpath(referenceDir,"S20_$(config)_modal_shapes_flextip_wing.csv"),',',Float64,skipstart=1) for config in configs)
rodShapesNastran = Dict(config => readdlm(joinpath(referenceDir,"S20_$(config)_modal_shapes_flextip_rod.csv"),',',Float64,skipstart=1) for config in configs)
nNastranModes = length(modalFreqsNastran[configs[1]])

# Chord of the wing and normalized position of the reference axis
_,_,chord,referenceAxis,_ = geometrical_properties_Pazy(Λ=Λ)

# Linear interpolation of the data `ys` at the increasing points `xs`, evaluated at `x` (constant beyond the ends)
function interpolate_data(x,xs,ys)
    x <= xs[1] && return ys[1]
    x >= xs[end] && return ys[end]
    k = searchsortedlast(xs,x)
    return ys[k] + (x-xs[k])/(xs[k+1]-xs[k]) * (ys[k+1]-ys[k])
end

# Modal assurance criterion between two mode shape vectors
mac(a,b) = dot(a,b)^2 / (dot(a,a)*dot(b,b))

# Pair the modes of the beam model with those of Nastran by their shapes: the pair of largest MAC among the modes not paired yet is taken, until all the modes of Nastran are paired (the modes of the beam that are not paired have a zero)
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

# Data of the rod for the parameters `p`, from the default data of `wingtip_rod_Pazy`
function rod_data(config,p)
    rod = AeroBeams.wingtip_rod_Pazy(Λ,config,:nominal)
    tied = (inPlane = (p[1]/1000 - xSpar, p[2]/1000 - xSpar), outOfPlane = (p[3]/1000 - xSpar, p[4]/1000 - xSpar))
    return merge(rod, (tied = tied,))
end

# Modes of the beam model of the configuration and mesh with the rod `rod`, paired with those of Nastran: frequency [Hz] and MAC of the beam mode paired with each Nastran mode (NaN and zero when it is not paired)
function paired_modes(config,mesh,rod,nRod)
    model,nElemWing,_ = create_Pazy(aeroSolver=QuasiSteady(),sweepAngle=Λ,tipMassConfig=config,mesh=mesh,beamWingtipRod=true,nElementsWingtipRod=nRod,wingtipRodData=rod,gravityVector=zeros(3))
    problem = create_EigenProblem(model=model,eigenmethod=:krylovkit,nev=nev)
    solve!(problem)
    modeShapes = sort(filter(m -> m.frequency > 0, problem.eigensolution.modeShapes), by=m -> m.frequency)[1:nModes]
    # Sampling points: midpoints of the elements of the wing and of the rod (relative to the clamp, in basis A), without the elements of the extension of the rod at the FPS weights side (two with a breaking beam, one without it), beyond the end of the rod of the Nastran data
    midpoints = [(model.assemblyData.r_n[n[1]] + model.assemblyData.r_n[n[2]])/2 for n in model.assemblyData.elementNodes]
    wingElements = 1:nElemWing
    nExtensionElements = rod.hinge.bbLength > 0 ? 2 : 1
    rodElements = (nElemWing + 2 + (config == :LE ? nExtensionElements : 0)):(model.assemblyData.nElementsTotal - (config == :TE ? nExtensionElements : 0))
    # Translations of the leading and trailing edge points of the wing and of the rod at the sampling points, for the beam (converted from basis A to the frame of the Nastran vectors: span, leading edge, vertical) and for the Nastran modes
    toNastranBasis(w) = [w[3], w[2], -w[1]]
    beam_vector(m) = vcat([vcat([toNastranBasis(m.state[e].midpoint.u + cross(m.state[e].midpoint.p,[0,η,0])) for η in (referenceAxis*chord, (referenceAxis-1)*chord)]...) for e in wingElements]..., [toNastranBasis(m.state[e].midpoint.u) for e in rodElements]...)
    function nastran_vector(mode)
        wing = wingShapesNastran[config][wingShapesNastran[config][:,1] .== mode, :]
        rodShape = rodShapesNastran[config][rodShapesNastran[config][:,1] .== mode, :]
        toBasisA(u) = [u[2], -u[1], u[3]]
        v = Float64[]
        for e in wingElements, columns in (3:5, 6:8)
            append!(v, toBasisA([interpolate_data(midpoints[e][3],wing[:,2],wing[:,c]) for c in columns]))
        end
        for e in rodElements
            x = referenceAxis*chord - midpoints[e][2] - tan(Λ)*midpoints[e][3]
            append!(v, toBasisA([interpolate_data(x,rodShape[:,2],rodShape[:,c]) for c in 3:5]))
        end
        return v
    end
    beamVectors = [beam_vector(m) for m in modeShapes]
    nastranVectors = [nastran_vector(mode) for mode in 1:nNastranModes]
    MAC = [mac(a,b) for a in beamVectors, b in nastranVectors]
    pairing = pair_modes(MAC)
    freqs = fill(NaN,nNastranModes)
    macs = zeros(nNastranModes)
    for (k,mode) in enumerate(pairing)
        mode == 0 && continue
        freqs[mode] = rads2Hz(modeShapes[k].frequency)
        macs[mode] = MAC[k,mode]
    end
    return freqs,macs
end

# Residuals of the calibration for the parameters `p` and the number of elements `nRod` of the rod: weighted relative errors [%] of the frequencies of the calibrated modes, divided by their standard deviation, and the weak prior
function residuals(p,nRod)
    r = Float64[]
    for config in configs
        freqs,_ = paired_modes(config,mesh,rod_data(config,p),nRod)
        for mode in calibratedModes
            error = isnan(freqs[mode]) ? 20.0 : 100*log(freqs[mode]/modalFreqsNastran[config][mode])
            push!(r, get(weights,(config,mode),1.0) * error / frequencyStd)
        end
    end
    return vcat(r, (p .- p0) ./ priorStd)
end

# Levenberg-Marquardt, with the finite difference Jacobian and the parameters within their bounds
function levenberg_marquardt(p,nRod; maxIterations=30, steps=[0.2,0.2,0.2,0.2])
    λ = 1.0
    r = residuals(p,nRod)
    cost = sum(abs2,r)
    println("nElementsWingtipRod = ", nRod, ": start, cost = ", round(cost,digits=2))
    for iteration in 1:maxIterations
        previousCost = cost
        J = hcat([(residuals(p + steps[j]*(1:length(p) .== j),nRod) - r) / steps[j] for j in eachindex(p)]...)
        H = J'*J
        g = J'*r
        improved = false
        for _ in 1:8
            δ = -(H + λ*Diagonal([H[i,i] + 1e-8 for i in axes(H,1)])) \ g
            pNew = clamp.(p + δ, lowerBounds, upperBounds)
            rNew = residuals(pNew,nRod)
            if sum(abs2,rNew) < cost
                p, r, cost = pNew, rNew, sum(abs2,rNew)
                λ = max(λ/3, 1e-6)
                improved = true
                break
            end
            λ *= 4
        end
        println("nElementsWingtipRod = ", nRod, ", iteration ", iteration, ": cost = ", round(cost,digits=3), ", parameters = ", round.(p,digits=2))
        (improved && previousCost - cost > 1e-5*previousCost) || break
    end
    return p, cost
end

# Calibration for each number of elements of the rod, from the starting values, and frequencies of the modes of the study with the calibrated parameters
nRodCases = length(nElementsWingtipRodRange)
pOpts = zeros(nRodCases,length(p0))
costs = zeros(nRodCases)
freqsCalibrated = fill(NaN,nRodCases,length(configs),nNastranModes)
for (k,nRod) in enumerate(nElementsWingtipRodRange)
    pOpts[k,:], costs[k] = levenberg_marquardt(copy(p0), nRod)
    for (c,config) in enumerate(configs)
        freqsCalibrated[k,c,:], _ = paired_modes(config, mesh, rod_data(config,pOpts[k,:]), nRod)
    end
end

# Differences [%] between the frequencies of AeroBeams and Nastran of T1 and of the rod modes of each configuration (in the order of `plotLabels`)
differences = hcat([100 .* (freqsCalibrated[:,c,plotModes[config]] ./ modalFreqsNastran[config][plotModes[config]]' .- 1) for (c,config) in enumerate(configs)]...)

# Table of the calibrated parameters and the cost for each number of elements of the rod
data = hcat(collect(nElementsWingtipRodRange), pOpts, costs)
table = pretty_table(
    String,
    data;
    column_labels = ["Elements of the rod", "IP start [mm]", "IP end [mm]", "OOP start [mm]", "OOP end [mm]", "Cost"],
    title         = "Convergence of the Calibration of the Wingtip Rod with the Number of Elements",
    subtitle      = "Calibrated parameters, common to the LE and TE configurations",
    formatters    = [
        (v, i, j) -> (j == 1 && v isa Number) ? Int(v) : v,
        (v, i, j) -> (j > 1 && v isa Number) ? round(v, digits=2) : v,
    ],
)
print(table)

# Table of the differences of the frequencies AeroBeams-Nastran for each number of elements of the rod
data = hcat(collect(nElementsWingtipRodRange), differences)
table = pretty_table(
    String,
    data;
    column_labels = vcat("Elements of the rod", plotLabels),
    title         = "Differences of the Frequencies AeroBeams-Nastran with the Number of Elements",
    subtitle      = "First torsion mode (T1) and rod modes (R1 and R2) of each configuration, with the calibrated parameters",
    formatters    = [
        (v, i, j) -> (j == 1 && v isa Number) ? Int(v) : v,
        (v, i, j) -> (j > 1 && v isa Number) ? round(v, digits=2) : v,
    ],
)
print(table)

## Plots
# Set paths
relPath = "/dev/Pazy/S20/outputs/S20RodCalibration"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot options
parameterNamesLabels = ["IP start", "IP end", "OOP start", "OOP end"]
ts = 10
fs = 13
lfs = 12
lw = 2
ms = 5
msw = 1

# Optimized parameters against the number of elements of the rod
plt_parameters = plot(nElementsWingtipRodRange, pOpts .- 1e3*(xSpar - xLERod), label=permutedims(parameterNamesLabels), tickfont=font(ts), guidefont=font(fs), marker=:circle, legend=:right, ylabel="Optimized parameters [mm]", legendfontsize=lfs, lw=lw, ms=ms, msw=msw)

# Differences of the frequencies AeroBeams-Nastran of T1 and of the rod modes against the number of elements of the rod
plt_frequencies = plot(nElementsWingtipRodRange, differences, label=permutedims(plotLabels), tickfont=font(ts), guidefont=font(fs), marker=:circle, legend=:topright, xlabel="Number of elements of the wingtip rod", ylabel="AeroBeams-Nastran [%]", legendfontsize=lfs, lw=lw, ms=ms, msw=msw, bottom_margin=5mm)
plot!(plt_frequencies, nElementsWingtipRodRange, zeros(length(nElementsWingtipRodRange)), c=:gray, ls=:dash, label=false)

# Plot as subfigures
psize=(900,650)
plt = plot(plt_parameters, plt_frequencies, layout=(2,1), size=psize)
display(plt)
savefig(plt, string(absPath,"/S20RodCalibration.pdf"))

println("Finished S20RodCalibration.jl")