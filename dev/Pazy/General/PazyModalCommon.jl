using AeroBeams

# Shared functions for the modal figures of the Pazy wings (included by the PazyModal*.jl scripts): in-vacuo modal analysis of each configuration (straight and swept wings, with the tip masses at the leading or trailing edge), with the wingtip rod modeled as a beam or with its inertia only, mode classification and pairing with the Nastran modes by their shapes (modal assurance criterion), and the ground vibration test (GVT) frequencies

# Configurations of the wings: name, sweep angle [deg] and tip mass configuration
pazyCases = [
    (name="S0",    sweep=0,  config=:baseline),
    (name="S10LE", sweep=10, config=:LE),
    (name="S10TE", sweep=10, config=:TE),
    (name="S20LE", sweep=20, config=:LE),
    (name="S20TE", sweep=20, config=:TE),
]

# GVT frequencies [Hz] of the first four modes (OOP1, OOP2, T1, OOP3), from the S0ModalGVT.jl, S10ModalGVT.jl and S20ModalGVT.jl scripts
gvtModeTypes = ["OOP-1","OOP-2","T-1","OOP-3"]
gvtFreqs = Dict(
    "S0"    => [4.26, 28.50, 42.00, 81.50],
    "S10LE" => [4.3, 28.9, 37.5, 86.2],
    "S10TE" => [4.3, 27.4, 38.7, 85.2],
    "S20LE" => [4.2, 28.4, 34.0, 84.4],
    "S20TE" => [4.1, 25.1, 38.1, 83.8],
)

# Directory of the reference (Nastran) data and prefix of the files of a case
reference_dir(case) = joinpath(pkgdir(AeroBeams),"test","referenceData","PazyS$(case.sweep)")
reference_prefix(case) = case.sweep == 0 ? "S0" : string("S",case.sweep,"_",case.config)

# Fraction of the modal content (sum of the squared displacements and half-chord-scaled rotations of the elements, see `mode_types`) that must be in the wingtip rod for a mode to be considered a rod mode
rodModeFraction = 0.85

# Solve the modal problem of a case: the in-vacuo wing, or the wing under gravity and with structural damping (as in the GVTs), returning the first `nModes` oscillatory modes in ascending order of frequency
# The ad hoc correction of the tip inertia of the inertia-rod model (`inertiaCorrection`) is applied by default only in the conditions of the GVTs (it cannot be applied to the beam-rod model)
function solve_modal(case; beamRod, mesh=:refined, nModes=15, gvt=false, nElementsWingtipRod=16, μWing=5e-6, μRod=5e-5, inertiaCorrection=gvt && !beamRod)
    kwargs = gvt ? (μWing=μWing, μRod=μRod, tipRodInertiaCorrection=inertiaCorrection) : (gravityVector=zeros(3), tipRodInertiaCorrection=inertiaCorrection)
    model,nElemWing,_ = create_Pazy(aeroSolver=QuasiSteady(),sweepAngle=deg2rad(case.sweep),tipMassConfig=case.config,mesh=mesh,beamWingtipRod=beamRod,nElementsWingtipRod=nElementsWingtipRod; kwargs...)
    problem = create_EigenProblem(model=model,eigenmethod=:krylovkit,nev=2nModes)
    solve!(problem)
    modeShapes = sort(filter(m -> m.frequency > eps() && abs(m.damping) < m.frequency, problem.eigensolution.modeShapes), by=m -> m.frequency)[1:nModes]
    return model,nElemWing,problem,modeShapes
end

# Classify the modes by their dominant displacement component, in the order of frequency (see S0Modal.jl): axial (A), in-plane bending (IP), out-of-plane bending (OOP), torsion (T) and, if the rod is modeled as a beam, rod bending (R)
function mode_types(modeShapes; nElemWing, chord, beamRod)
    names = ["A","IP","OOP","T","R"]
    counts = zeros(Int,5)
    types = String[]
    for modeShape in modeShapes
        u = reduce(hcat, [state.nodal.u2_b for state in modeShape.state])
        p = reduce(hcat, [state.nodal.p2_b for state in modeShape.state])
        energies(elements) = [sum(abs2, u[1,elements]), sum(abs2, u[2,elements]), sum(abs2, u[3,elements]), sum(abs2, 0.5*chord*p[1,elements])]
        wingEnergies = energies(1:nElemWing)
        i = argmax(wingEnergies)
        if beamRod
            rodElements = (nElemWing+2):size(u,2) # the element after those of the wing is the rigid link
            rodEnergies = energies(rodElements)
            i = sum(rodEnergies)/(sum(wingEnergies)+sum(rodEnergies)) > rodModeFraction ? 5 : i
        end
        counts[i] += 1
        push!(types, string(names[i], "-", counts[i]))
    end
    return types
end

# Linear interpolation of the data `ys` at the increasing points `xs`, evaluated at `x` (constant beyond the ends)
function interpolate_data(x,xs,ys)
    x <= xs[1] && return ys[1]
    x >= xs[end] && return ys[end]
    k = searchsortedlast(xs,x)
    return ys[k] + (x-xs[k])/(xs[k+1]-xs[k]) * (ys[k+1]-ys[k])
end

# Modal assurance criterion between two mode shape vectors
mac(a,b) = dot(a,b)^2 / (dot(a,a)*dot(b,b))

# Pair the modes of the beam model (rows of the MAC matrix) with those of Nastran (columns) by their shapes, with the Hungarian method on the cost 1 - MAC plus a small penalty `β` on the log-ratio of the frequencies, which only breaks the ties between modes of similar shapes (as the first and second bending modes of the same arm of the rod). Every mode of the beam is paired with a different mode of Nastran
function pair_modes(MAC, freqs, nastranFreqs; β=0.05)
    cost = (1 .- MAC) .+ β .* abs.(log.(freqs ./ nastranFreqs'))
    pairedNastran,_ = AeroBeams.Hungarian.hungarian(cost)
    return pairedNastran
end

# Modal comparison of a case with its Nastran counterpart. Returns the frequencies [Hz], types, paired Nastran modes and frequencies [Hz], MAC (all pairs of modes, and of the paired ones) and the sampled mode shapes (see S0Modal.jl, S10Modal.jl and S20Modal.jl). The modes of which the MAC with the paired mode is above `macThreshold` are flagged as `valid`
function modal_comparison(case; beamRod, mesh=:refined, nModes=15, macThreshold=0.8)
    model,nElemWing,problem,modeShapes = solve_modal(case,beamRod=beamRod,mesh=mesh,nModes=nModes)
    Λ = deg2rad(case.sweep)
    _,L,chord,referenceAxis,_ = geometrical_properties_Pazy(Λ=Λ)
    types = mode_types(modeShapes,nElemWing=nElemWing,chord=chord,beamRod=beamRod)
    freqs = rads2Hz.([m.frequency for m in modeShapes])

    # Reference data (the Nastran basic frame: x aft along the chord, y along the span, unswept, z vertical)
    tipID = beamRod ? "flextip" : "rigidtip"
    prefix = reference_prefix(case)
    modalFreqsNastran = vec(readdlm(joinpath(reference_dir(case),"$(prefix)_modal_frequencies_$(tipID).csv"),',')[:,3])
    wingShapesNastran = readdlm(joinpath(reference_dir(case),"$(prefix)_modal_shapes_$(tipID)_wing.csv"),',',Float64,skipstart=1)
    rodShapesNastran = readdlm(joinpath(reference_dir(case),"$(prefix)_modal_shapes_$(tipID)_rod.csv"),',',Float64,skipstart=1)

    # Sampling points of the beam model, at the midpoints of the elements: those of the wing and of the rod (if modeled as a beam; the elements of the adapter and FPS weights, beyond the end of the rod of the Nastran data, are not sampled)
    midpoints = [(model.assemblyData.r_n[n[1]] + model.assemblyData.r_n[n[2]])/2 for n in model.assemblyData.elementNodes]
    wingElements = 1:nElemWing
    firstRodElement = nElemWing + 2 + (case.config == :LE ? 2 : 0)
    lastRodElement = model.assemblyData.nElementsTotal - (case.config == :TE ? 2 : 0)
    rodElements = beamRod ? (firstRodElement:lastRodElement) : (1:0)

    # Translations of the leading and trailing edge points of the sections of the wing, and of the rod, in the frame (span, leading edge, vertical)
    toNastranBasis(w) = [w[3], w[2], -w[1]]
    function beam_mode_vector(modeShape)
        v = Float64[]
        for e in wingElements
            u = modeShape.state[e].midpoint.u
            p = modeShape.state[e].midpoint.p
            for η in (referenceAxis*chord, (referenceAxis-1)*chord)
                append!(v, toNastranBasis(u + cross(p,[0,η,0])))
            end
        end
        for e in rodElements
            append!(v, toNastranBasis(modeShape.state[e].midpoint.u))
        end
        return v
    end
    toBasisA(u) = [u[2], -u[1], u[3]]
    function nastran_mode_vector(mode)
        wing = wingShapesNastran[wingShapesNastran[:,1] .== mode, :]
        rod = rodShapesNastran[rodShapesNastran[:,1] .== mode, :]
        v = Float64[]
        for e in wingElements, columns in (3:5, 6:8)
            append!(v, toBasisA([interpolate_data(midpoints[e][3],wing[:,2],wing[:,c]) for c in columns]))
        end
        for e in rodElements
            x = referenceAxis*chord - midpoints[e][2] - tan(Λ)*midpoints[e][3]
            append!(v, toBasisA([interpolate_data(x,rod[:,2],rod[:,c]) for c in 3:5]))
        end
        return v
    end
    beamVectors = [beam_mode_vector(m) for m in modeShapes]
    nNastranModes = length(modalFreqsNastran)
    nastranVectors = [nastran_mode_vector(mode) for mode in 1:nNastranModes]
    MAC = [mac(a,b) for a in beamVectors, b in nastranVectors]
    nastranMode = pair_modes(MAC,freqs,modalFreqsNastran)
    macPairs = [MAC[k,nastranMode[k]] for k in 1:nModes]
    nastranFreqs = modalFreqsNastran[nastranMode]

    # Nodal span coordinates of the wing (the first node of each wing element, and the tip node of the last one) and, for each mode, the nodal vertical displacements of the axis and of the half-chord torsion (same definitions as in the beam vectors)
    wingNodes = [model.assemblyData.elementNodes[e][1] for e in wingElements]
    push!(wingNodes, model.assemblyData.elementNodes[nElemWing][2])
    wingNodeSpans = [model.assemblyData.r_n[n][3] for n in wingNodes]
    function nodal_vertical(modeShape)
        nodalStates = [(modeShape.state[e].nodal.u1, modeShape.state[e].nodal.p1) for e in wingElements]
        push!(nodalStates, (modeShape.state[nElemWing].nodal.u2, modeShape.state[nElemWing].nodal.p2))
        z(η) = [toNastranBasis(u + cross(p,[0,η,0]))[3] for (u,p) in nodalStates]
        zLE, zTE = z(referenceAxis*chord), z((referenceAxis-1)*chord)
        return (axis=(zLE .+ zTE)/2, torsion=(zLE .- zTE)/2)
    end
    nodalShapes = [nodal_vertical(m) for m in modeShapes]

    valid = macPairs .> macThreshold

    return (case=case, beamRod=beamRod, mesh=mesh, freqs=freqs, types=types, nastranMode=nastranMode, nastranFreqs=nastranFreqs, nastranAllFreqs=modalFreqsNastran, error=100 .* (freqs ./ nastranFreqs .- 1), valid=valid, MAC=MAC, macPairs=macPairs, midpoints=midpoints, wingElements=wingElements, beamVectors=beamVectors, wingNodeSpans=wingNodeSpans, nodalShapes=nodalShapes, wingShapesNastran=wingShapesNastran, nastranVectors=nastranVectors, chord=chord,L=L,Λ=Λ)
end

# Frequencies [Hz] of the first modes of the wing under gravity and with structural damping, as in the GVTs, for the modes in `gvtModeTypes` (the inertia-rod model with or without the correction of the tip inertia)
function gvt_comparison(case; beamRod, mesh=:refined, nModes=10, inertiaCorrection=!beamRod)
    _,nElemWing,_,modeShapes = solve_modal(case,beamRod=beamRod,mesh=mesh,nModes=nModes,gvt=true,inertiaCorrection=inertiaCorrection)
    _,_,chord,_,_ = geometrical_properties_Pazy(Λ=deg2rad(case.sweep))
    types = mode_types(modeShapes,nElemWing=nElemWing,chord=chord,beamRod=beamRod)
    freqs = rads2Hz.([m.frequency for m in modeShapes])
    modelFreqs = [freqs[findfirst(==(t),types)] for t in gvtModeTypes]
    return (case=case, beamRod=beamRod, inertiaCorrection=inertiaCorrection, freqs=modelFreqs, gvt=gvtFreqs[case.name], error=100 .* (modelFreqs ./ gvtFreqs[case.name] .- 1))
end

# Family of a mode type (e.g. "OOP" for "OOP-2") and its label (e.g. "OOP2")
mode_family(type) = first(split(type,"-"))
mode_label(type) = replace(type,"-" => "")