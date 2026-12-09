using AeroBeams

# Convergence study of the calibration of the wingtip rod of the straight Pazy wing modeled as a beam (create_Pazy with beamWingtipRod=true) with respect to its number of elements (`nElementsWingtipRod`), with the natural frequencies and mode shapes of the Nastran models with the flexible tip rod (SOL 103, clamped at the root, in vacuo). The calibrated parameters are the limits of the effectively rigid parts of the rod, glued to the wing along the chord, for the bending in the plane of the wing and out of it (`tied` in `wingtip_rod_Pazy`): the effective clamps of the cantilevers of the rod beyond the chord
# The modes of the beam model are paired with those of Nastran by their shapes (modal assurance criterion, as in S0Modal.jl), and the parameters minimize the relative errors of the frequencies of the rod modes and of the wing modes affected by the rod, with a weak prior at the starting values (Levenberg-Marquardt with finite difference Jacobian). The calibration is repeated for each number of elements of the rod, and the results are plotted against it

# Mesh of the wing
mesh = :refined

# Numbers of elements of the wingtip rod beam in the convergence study: from the minimum for this rod (four of its segments are rigid, and at least two more elements are needed beyond them, see `create_wingtip_rod_beams_Pazy`) up to 30. Number of modes of the beam model to pair, and eigensolver
nElementsWingtipRodRange = 6:25
nModes = 20
nev = 2*nModes

# Nastran modes in the calibration for each configuration (the first torsion mode of the wing, the modes of the rod in the plane of the wing, in which the FPS weights move against it, and the modes of the wing and of the rod in out-of-plane bending and torsion that are affected by them) and their weights (the first mode of the rod in the plane, mode 8, is the one that matters most to the flutter)
calibratedModes = vcat(1:15)
weights = Dict(3 => 5, 8 => 5)

# Nastran modes of the convergence study: the first torsion mode (T1) and the rod modes in the plane of the wing (R1 and R2), as labeled in S0Modal.jl for the refined mesh, and their labels in the plots
plotModes = [3, 8, 10]
plotLabels = ["T1 (mode 3)", "R1 (mode 8)", "R2 (mode 10)"]

# Starting values (the limits of the rigid parts are x-coordinates of the Nastran frame, in mm, x = 0 to 98.9 for both planes; the springs are the nominal ones, with factors of 1, whose logarithms are used), their bounds, and the standard deviations of the weak prior and of the errors of the frequencies [mm, log of the factors, %]
parameterNames = ["inPlane start [mm]", "inPlane end [mm]", "outOfPlane start [mm]", "outOfPlane end [mm]"]
chord = AeroBeams.chord_Pazy(0)
sc = AeroBeams.shear_center_Pazy(0)
p0 = [7, 85.4, 10.86, 74.19]
xSpar = chord * sc # x-coordinate of the tip node of the spar [m]
xLERod, xTERod = -0.0841, 0.1841 # ends of the rod [m]
lowerBounds = [1000*xLERod+8, 1000*xSpar+8, 1000*xLERod+8, 1000*xSpar+8]
upperBounds = [1000*xSpar-8, 1000*xTERod-8, 1000*xSpar-8, 1000*xTERod-8]
priorStd = [15.0, 15.0, 15.0, 15.0]
frequencyStd = 0.5

# Load reference data: natural frequencies of the Nastran models and their mode shapes: translations (Nastran basic frame: x aft along the chord, y along the span, unswept, z vertical) of the leading and trailing edge points of the sections of the spar, along the span from the root, and of the grids of the tip rod, along the chord from the leading edge of the section at the rod (see extractModeShapes.py of BeamROM)
referenceDir = joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS0")
modalFreqsNastran = vec(readdlm(joinpath(referenceDir,"S0_modal_frequencies_flextip.csv"),',')[:,3])
wingShapesNastran = readdlm(joinpath(referenceDir,"S0_modal_shapes_flextip_wing.csv"),',',Float64,skipstart=1)
rodShapesNastran = readdlm(joinpath(referenceDir,"S0_modal_shapes_flextip_rod.csv"),',',Float64,skipstart=1)
nNastranModes = length(modalFreqsNastran)

# Chord of the wing and normalized position of the reference axis
_,_,chord,referenceAxis,_ = geometrical_properties_Pazy()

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
function rod_data(p)
    rod = AeroBeams.wingtip_rod_Pazy(0,:baseline,:nominal)
    tied = (inPlane = (p[1]/1000 - xSpar, p[2]/1000 - xSpar), outOfPlane = (p[3]/1000 - xSpar, p[4]/1000 - xSpar))
    return merge(rod, (tied = tied,))
end

# Modes of the beam model of the configuration and mesh with the rod `rod`, paired with those of Nastran: frequency [Hz] and MAC of the beam mode paired with each Nastran mode (NaN and zero when it is not paired)
function paired_modes(mesh,rod,nRod)
    model,nElemWing,_ = create_Pazy(aeroSolver=QuasiSteady(),mesh=mesh,beamWingtipRod=true,nElementsWingtipRod=nRod,wingtipRodData=rod,gravityVector=zeros(3))
    problem = create_EigenProblem(model=model,eigenmethod=:krylovkit,nev=nev)
    solve!(problem)
    modeShapes = sort(filter(m -> m.frequency > 0, problem.eigensolution.modeShapes), by=m -> m.frequency)[1:nModes]
    # Sampling points: midpoints of the elements of the wing and of the rod (relative to the clamp, in basis A: a3 along the span, unswept, a2 towards the leading edge and a1 vertical)
    midpoints = [(model.assemblyData.r_n[n[1]] + model.assemblyData.r_n[n[2]])/2 for n in model.assemblyData.elementNodes]
    wingElements = 1:nElemWing
    rodElements = (nElemWing + 2):(model.assemblyData.nElementsTotal)
    # Translations of the leading and trailing edge points of the wing and of the rod at the sampling points, for the beam (converted from basis A to the frame of the Nastran vectors: span, leading edge, vertical) and for the Nastran modes
    toNastranBasis(w) = [w[3], w[2], -w[1]]
    beam_vector(m) = vcat([vcat([toNastranBasis(m.state[e].midpoint.u + cross(m.state[e].midpoint.p,[0,η,0])) for η in (referenceAxis*chord, (referenceAxis-1)*chord)]...) for e in wingElements]..., [toNastranBasis(m.state[e].midpoint.u) for e in rodElements]...)
    function nastran_vector(mode)
        wing = wingShapesNastran[wingShapesNastran[:,1] .== mode, :]
        rodShape = rodShapesNastran[rodShapesNastran[:,1] .== mode, :]
        toBasisA(u) = [u[2], -u[1], u[3]]
        v = Float64[]
        for e in wingElements, columns in (3:5, 6:8)
            append!(v, toBasisA([interpolate_data(midpoints[e][3],wing[:,2],wing[:,c]) for c in columns]))
        end
        for e in rodElements
            x = referenceAxis*chord - midpoints[e][2]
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
    freqs,_ = paired_modes(mesh,rod_data(p),nRod)
    for mode in calibratedModes
        error = isnan(freqs[mode]) ? 20.0 : 100*log(freqs[mode]/modalFreqsNastran[mode])
        push!(r, get(weights,mode,1.0) * error / frequencyStd)
    end
    return vcat(r, (p .- p0) ./ priorStd)
end

# Levenberg-Marquardt, with the finite difference Jacobian and the parameters within their bounds
function levenberg_marquardt(p,nRod; maxIterations=30, steps=[0.2,0.2,0.2,0.2,0.01,0.01,0.01,0.01])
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
freqsCalibrated = fill(NaN,nRodCases,nNastranModes)
for (k,nRod) in enumerate(nElementsWingtipRodRange)
    pOpts[k,:], costs[k] = levenberg_marquardt(copy(p0), nRod)
    freqsCalibrated[k,:], _ = paired_modes(mesh, rod_data(pOpts[k,:]), nRod)
end

# Differences [%] between the frequencies of AeroBeams and Nastran of the modes of the study
differences = 100 .* (freqsCalibrated[:,plotModes] ./ modalFreqsNastran[plotModes]' .- 1)

# Table of the calibrated parameters, the differences and the cost for each number of elements of the rod
data = hcat(collect(nElementsWingtipRodRange), pOpts, differences, costs)
table = pretty_table(
    String,
    data;
    column_labels = ["Elements of the rod", "IP start [mm]", "IP end [mm]", "OOP start [mm]", "OOP end [mm]", "T1 Δ [%]", "R1 Δ [%]", "R2 Δ [%]", "Cost"],
    title         = "Convergence of the Calibration of the Wingtip Rod with the Number of Elements",
    subtitle      = "Differences of the frequencies AeroBeams-Nastran of the first torsion mode (T1) and of the rod modes (R1 and R2), with the calibrated parameters",
    formatters    = [
        (v, i, j) -> (j == 1 && v isa Number) ? Int(v) : v,
        (v, i, j) -> (j > 1 && v isa Number) ? round(v, digits=2) : v,
    ],
)
print(table)

## Plots
# Set paths
relPath = "/dev/Pazy/S0/outputs/S0RodCalibration"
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
plt_parameters = plot(nElementsWingtipRodRange, pOpts, label=permutedims(parameterNamesLabels), tickfont=font(ts), guidefont=font(fs), marker=:circle, legend=:right, ylabel="Optimized parameters [mm]", legendfontsize=lfs, lw=lw, ms=ms, msw=msw)

# Differences of the frequencies AeroBeams-Nastran of T1 and of the rod modes against the number of elements of the rod
plt_frequencies = plot(nElementsWingtipRodRange, differences, label=permutedims(plotLabels), tickfont=font(ts), guidefont=font(fs), marker=:circle, xlabel="Number of elements of the wingtip rod", ylabel="AeroBeams-Nastran [%]", legendfontsize=lfs, lw=lw, ms=ms, msw=msw, bottom_margin=5mm)
plot!(plt_frequencies, nElementsWingtipRodRange, zeros(length(nElementsWingtipRodRange)), c=:gray, ls=:dash, label=false)

# Plot as subfigures
psize=(900,650)
plt = plot(plt_parameters, plt_frequencies, layout=(2,1), size=psize)
display(plt)
savefig(plt, string(absPath,"/S0RodCalibration.pdf"))

println("Finished S0RodCalibration.jl")