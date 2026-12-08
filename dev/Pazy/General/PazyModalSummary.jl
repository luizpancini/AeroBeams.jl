include(joinpath(@__DIR__,"PazyModalCommon.jl"))

# Numbers quoted in the text of the modal matching section of papers/2027_Pazy/main.tex: statistics of the frequency differences to Nastran, the rod modes of each configuration (and the arm of the rod that moves in them), the effect of the gravity on the first frequencies, and the modes of the beam-rod model that have a counterpart in the inertia-rod model (cross MAC of the shapes of the wing, as the inertia-rod model has no rod), which show that the beyond the first few modes the correspondence between the two models is not one-to-one

nModes = 15
errorThreshold = 2
macThreshold = 0.8

println("=== Statistics of the differences to Nastran (modes with MAC > $(macThreshold)) ===")
for rod in (true,false), mesh in (:nominal,:refined)
    n = 0; nAbove = 0; worst = (0.0,"",0.0,"")
    for case in pazyCases
        res = modal_comparison(case,beamRod=rod,mesh=mesh,nModes=nModes)
        for k in findall(res.valid)
            n += 1
            abs(res.error[k]) > errorThreshold && (nAbove += 1)
            abs(res.error[k]) > abs(worst[1]) && (worst = (res.error[k], case.name, res.nastranFreqs[k], mode_label(res.types[k])))
        end
    end
    println(rod ? "beam-rod " : "inertia-rod ", mesh, ": ", n, " modes, ", nAbove, " above ", errorThreshold, "%, worst: ", round(worst[1],digits=2), "% (", worst[2], " ", worst[4], ", ", round(worst[3],digits=1), " Hz)")
end

println("\n=== Beam-rod, refined mesh: all modes with their types, frequencies, differences and MAC ===")
res = Dict()
for case in pazyCases
    r = modal_comparison(case,beamRod=true,mesh=:refined,nModes=nModes)
    res[case.name] = r
    println(case.name, ": ", join([string(mode_label(r.types[k]), " ", round(r.freqs[k],digits=1), " (", round(r.error[k],digits=2), "%, MAC ", round(r.macPairs[k],digits=3), ")") for k in 1:nModes], "; "))
    println("   Nastran modes paired: ", r.nastranMode)
end

println("\n=== Rod modes: arm of the rod that moves (u2 of the rod elements, LE to TE) ===")
for case in pazyCases
    model,nElemWing,_,modeShapes = solve_modal(case,beamRod=true,mesh=:refined,nModes=nModes)
    _,_,chord,_,_ = geometrical_properties_Pazy(Λ=deg2rad(case.sweep))
    types = mode_types(modeShapes,nElemWing=nElemWing,chord=chord,beamRod=true)
    nElements = sum(length(b.elements) for b in model.beams)
    rodElements = (nElemWing+2):nElements
    for k in findall(t -> startswith(t,"R"), types)
        u = reduce(hcat, [s.nodal.u2_b for s in modeShapes[k].state])
        profile = u[2,rodElements] ./ maximum(abs.(u[2,rodElements]))
        # Energy of the rod modeled as the sum of the squared displacements in each half of the elements before and after the attachment (the rod elements go from the LE to the TE)
        half = length(rodElements) ÷ 2
        eLE, eTE = sum(abs2,u[2,rodElements[1:half]]), sum(abs2,u[2,rodElements[half+1:end]])
        println(case.name, " ", types[k], " ", round(rads2Hz(modeShapes[k].frequency),digits=1), " Hz: LE half ", round(100*eLE/(eLE+eTE),digits=0), "%, TE half ", round(100*eTE/(eLE+eTE),digits=0), "%")
    end
end

println("\n=== Effect of the gravity (GVT settings) on the first frequencies, beam-rod ===")
for case in pazyCases
    _,_,_,ms0 = solve_modal(case,beamRod=true,mesh=:refined,nModes=4)
    _,_,_,ms1 = solve_modal(case,beamRod=true,mesh=:refined,nModes=4,gvt=true)
    f0, f1 = rads2Hz.([m.frequency for m in ms0]), rads2Hz.([m.frequency for m in ms1])
    println(case.name, " in vacuo: ", round.(f0,digits=2), ", under gravity: ", round.(f1,digits=2), ", change [%]: ", round.(100 .* (f1 ./ f0 .- 1),digits=2))
end

println("\n=== Cross MAC of the shapes of the wing: modes of the beam-rod model and their best match in the inertia-rod model ===")
for case in pazyCases
    rb = res[case.name]
    ri = modal_comparison(case,beamRod=false,mesh=:refined,nModes=25)
    nWingVector = 6*length(rb.wingElements)
    A = [v[1:nWingVector] for v in rb.beamVectors]
    B = [v[1:nWingVector] for v in ri.beamVectors]
    X = [mac(a,b) for a in A, b in B]
    println(case.name)
    for k in 1:nModes
        j = argmax(X[k,:])
        println("   beam-rod ", rpad(mode_label(rb.types[k]),5), rpad(round(rb.freqs[k],digits=1),7), " best match inertia-rod ", rpad(mode_label(ri.types[j]),5), rpad(round(ri.freqs[j],digits=1),7), " cross MAC = ", rpad(round(X[k,j],digits=3),6), " frequency change = ", round(100*(ri.freqs[j]/rb.freqs[k]-1),digits=1), "%")
    end
end

println("Finished PazyModalSummary.jl")
