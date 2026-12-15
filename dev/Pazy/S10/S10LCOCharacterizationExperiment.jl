using AeroBeams, JLD2, LinearAlgebra, Printf
include(joinpath(@__DIR__,"..","General","LCOCharacterizationTools.jl"))

# Characterization of the LCO measured in a run of the S10 wing with the tools of S10LCOCharacterization.jl, over a window of nearly constant airspeed, and comparison with the simulation of S10LCOCharacterization.jl at the same condition: the same analysis of the same signals (strains of the gauges at the root, g7 and g10 - the camera data, tip displacement and twist, is not available in the window, and the ranges of the IMUs are exceeded by the LCO), and the operational deflection shapes (ODS) of the spectral lines at the strain gauges, compared with those of the simulation and with the aeroelastic modes (MAC). The findings are summarized in dev/Pazy/S10/outputs/S10LCOCharacterization/README.md

# Reference data ID and window of the analysis [s] (airspeed between 42.06 and 42.75 m/s, mean of 42.34 m/s, in ID 5209)
refID = 5209
tStart, tEnd = 46, 70

# Simulations compared (cases of S10LCOCharacterization.jl, whose data must have been saved; the first one is compared in detail, and the others, numerical experiments with the same condition, by the main indicators) and start of their analysis windows [s]
sim_case_file(rodModel, tf, suffix="") = string("S10", rodModel, "LCOCharacterization_LE_FPSnone_Theta10.0_U42.3_tf", tf, "_Indicial_refined_mesh_μWing5.0e-6_μRod5.0e-5", suffix)
simCases = [
    (label="beam rod (actual wing)", file=sim_case_file("BeamRod", 40)),
    (label="wing EI3 x0.3", file=sim_case_file("BeamRod", 30, "_IPStiffness0.3")),
    (label="wing EI3 x3", file=sim_case_file("BeamRod", 30, "_IPStiffness3.0")),
    (label="rod E x0.5", file=sim_case_file("BeamRod", 30, "_RodStiffness0.5")),
    (label="rod E x10", file=sim_case_file("BeamRod", 30, "_RodStiffness10.0")),
    (label="inertia rod + inertia corr.", file=sim_case_file("InertiaRod", 30)),
    (label="inertia rod, no inertia corr.", file=sim_case_file("InertiaRod", 30, "_noTipInertiaCorrection")),
]
simTStart = 15

# Limits of the spectral lines of the experiment (level under the maximum of the combined spectrum [dB] and order of the combinations), above its noise floor, and cutoff frequency of the low-pass filter applied to the measured strains [Hz] (the dynamics of interest is below it)
dBbelowMaxExp = 45
nmaxExp = 8
fCutExp = 150

# Model of the simulation, for the modal strains at the gauges (as in S10LCOCharacterization.jl)
Λ = deg2rad(10)
tipMassConfig = :LE
fps = :none
mesh = :refined
nElementsWingtipRod = 16
μWing = 5e-6
μRod = 5e-5
Unom = 42.3

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x2SG_TE = -50e-3/2   # x2-position: on TE
x3SG = 2.25e-3/2     # x3-position: on top

# Paths
relPath = "/dev/Pazy/S10/outputs/S10LCOCharacterization"
absPath = string(pwd(),relPath)
mkpath(absPath)
figName(s) = string(absPath,"/S10ExperimentLCOCharacterization_ID",refID,"_",s,".pdf")

# Load reference data (https://zenodo.org/communities/technion_ae_lab/records?q=&l=list&p=1&s=10): strains of the gauges at the root, g7 and g10, on the LE and TE [με], sampled at 1 kHz, and the elements of the refined mesh at the gauges
data = load(pkgdir(AeroBeams)*"/test/referenceData/PazyS10/ID_"*string(refID)*".jld2")
θ = data["aoa"]
t = data["t"]
gaugeElems = data["strain_element_fine"]
strainsExp = reduce(hcat, [lowpass(data[k], 1/(t[2]-t[1]), fCutExp) for k in ("strain_LE_root", "strain_TE_root", "strain_LE_g7", "strain_TE_g7", "strain_LE_g10", "strain_TE_g10")])
iW = findall(tStart .<= t .<= tEnd)
summary = IOBuffer()
logln(summary, "Experiment: ID $refID, $(data["tip_weight_config"]), root pitch angle $(θ) deg; window $(tStart)-$(tEnd) s, airspeed $(round(minimum(data["V"][iW]),digits=2))-$(round(maximum(data["V"][iW]),digits=2)) m/s (mean $(round(mean_(data["V"][iW]),digits=2)) m/s)")

# Signals from the strains of the gauges (columns: root LE, root TE, g7 LE, g7 TE, g10 LE, g10 TE): at the root, (LE+TE)/2 is due to the out-of-plane bending and (LE-TE)/2 to the in-plane bending. Reference signal for the phase of the LCO: g7 TE strain (the gauge with the lowest noise); OOP signal for the Poincaré section: root OOP strain; IP signal: root IP strain
strain_signals(E) = [
    (name="Root OOP strain (LE+TE)/2 [\$\\mu\\epsilon\$]", short="rootOOP", x=(E[:,1]+E[:,2])/2),
    (name="Root IP strain (LE-TE)/2 [\$\\mu\\epsilon\$]", short="rootIP", x=(E[:,1]-E[:,2])/2),
    (name="g7 LE strain [\$\\mu\\epsilon\$]", short="g7LE", x=E[:,3]),
    (name="g7 TE strain [\$\\mu\\epsilon\$]", short="g7TE", x=E[:,4]),
    (name="g10 LE strain [\$\\mu\\epsilon\$]", short="g10LE", x=E[:,5]),
    (name="g10 TE strain [\$\\mu\\epsilon\$]", short="g10TE", x=E[:,6]),
]
iRef, iOOP, iIP = 4, 1, 2
channelNames = ["root LE", "root TE", "g7 LE", "g7 TE", "g10 LE", "g10 TE"]

# Strains of the simulations at the gauges, from the curvatures of their elements (without the axial strain, whose effect is checked at g7, where the full strain is saved)
gauge_strains(K) = reduce(hcat, [-(K[:,3(e-1)+2]*x3SG + K[:,3(e-1)+3]*x2) * 1e6 for e in gaugeElems for x2 in (x2SG_LE, x2SG_TE)])
@assert gaugeElems[2] == 12 "the gauge g7 is expected at the element 12 of the refined mesh, where the full strain of the simulation is saved"
simData = load(string(absPath,"/",simCases[1].file,".jld2"))
tSim = simData["t"]
strainsSim = gauge_strains(simData["K"])
iSim = findall(simTStart .<= tSim)
logln(summary, @sprintf("Simulation: %s, window %d-%d s. Effect of the axial strain (omitted at the root and g10) at g7: rms of the LCO, %.1f με (LE) and %.1f με (TE), with %.1f and %.1f με of difference", simCases[1].file, simTStart, tSim[end], sqrt(mean_(center(simData["epsSGLE"][iSim]*1e6).^2)), sqrt(mean_(center(simData["epsSGTE"][iSim]*1e6).^2)), sqrt(mean_(center(simData["epsSGLE"][iSim]*1e6 - strainsSim[iSim,3]).^2)), sqrt(mean_(center(simData["epsSGTE"][iSim]*1e6 - strainsSim[iSim,4]).^2))))
logln(summary, @sprintf("Mean strains in the windows (exp./sim.) [με]: %s", join([@sprintf("%s %.0f/%.0f", channelNames[c], mean_(strainsExp[iW,c]), mean_(strainsSim[iSim,c])) for c in 1:6], ", ")))

# Aeroelastic modes of the simulation (labels from its data) and their strains at the gauges (from the modal strains of the elements)
tipMasses, ηtipMasses, tipMassesInertias = pazy_fixed_tip_inertias(Λ=Λ, tipMassConfig=tipMassConfig, fps=fps, beamWingtipRod=true)
eigenModel = first(create_Pazy(aeroSolver=Indicial(),sweepAngle=Λ,mesh=mesh,tipMassConfig=tipMassConfig,fps=fps,beamWingtipRod=true,nElementsWingtipRod=nElementsWingtipRod,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias,pitchAngle=deg2rad(θ),airspeed=Unom,μWing=μWing,μRod=μRod))
eigenProblem = create_EigenProblem(model=eigenModel, eigenmethod=:krylovkit, nev=70)
solve!(eigenProblem)
λ = eigenProblem.eigensolution.λ
ia = sort(filter(j -> 2π*0.5 < imag(λ[j]) < 2π*150, eachindex(λ)), by=j -> imag(λ[j]))
modeFreqs = rads2Hz.(imag.(λ[ia]))
@assert isapprox(modeFreqs, simData["modeFreqs"]; rtol=1e-3) "the aeroelastic modes differ from those of the simulation"
modeLabels = map(eachindex(modeFreqs)) do k
    macs = simData["modeVacuoMACs"][k]
    parts = [simData["vacuoLabels"][j] for j in sortperm(macs, rev=true) if macs[j] >= 0.2]
    string(round(modeFreqs[k],digits=1), " Hz (", isempty(parts) ? "?" : join(parts,"+"), ")")
end
function modal_gauge_strains(problem, v)
    elements = problem.model.assemblyData.elements
    forceScaling = problem.model.assemblyData.forceScaling
    strain(s, x2) = s.midpoint.γ[1] - s.midpoint.κ[2]*x3SG - s.midpoint.κ[3]*x2
    ε = ComplexF64[]
    for e in gaugeElems
        re, im_ = AeroBeams.ModalState(), AeroBeams.ModalState()
        AeroBeams.element_modal_states!(elements[e], re, real.(v), forceScaling)
        AeroBeams.element_modal_states!(elements[e], im_, imag.(v), forceScaling)
        append!(ε, [strain(re, x2) + im*strain(im_, x2) for x2 in (x2SG_LE, x2SG_TE)])
    end
    return ε
end
modeStrains = [modal_gauge_strains(eigenProblem, eigenProblem.eigensolution.V[:,j]) for j in ia]

## --- Characterization of the experiment and of the simulation (same signals) ---
signalsExp = strain_signals(strainsExp)
signalsSim = strain_signals(strainsSim)
logln(summary, "\n===== Experiment =====")
rExp = characterize_LCO(t, signalsExp; tStart=tStart, tEnd=tEnd, iRef=iRef, iOOP=iOOP, iIP=iIP, io=summary, slowMode=(f=modeFreqs[1], ζ=-real(λ[ia[1]])/abs(λ[ia[1]])), dBbelowMax=dBbelowMaxExp, nmax=nmaxExp)
simSummary = IOBuffer()
rSim = characterize_LCO(tSim, signalsSim; tStart=simTStart, iRef=iRef, iOOP=iOOP, iIP=iIP, io=simSummary, verbose=false)

# Comparison of the main indicators
logln(summary, "\n===== Experiment vs simulation (same signals) =====")
logln(summary, @sprintf("f1 = %.3f / %.3f Hz, f2 = %.3f / %.3f Hz, f1/f2 = %.3f / %.3f, 0-1 test K = %.3f / %.3f", rExp.f1, rSim.f1, rExp.f2, rSim.f2, rExp.f1/rExp.f2, rSim.f1/rSim.f2, rExp.K01, rSim.K01))
for i in eachindex(signalsExp)
    ind(r) = (A1 = abs.(r.z1[i][r.inner]); A2 = abs.(r.z2[i][r.inner]); (A1=mean_(A1), d1=sqrt(mean_(center(A1).^2))/mean_(A1), A2=mean_(A2), d2=sqrt(mean_(center(A2).^2))/mean_(A2), c=cor_(A1,A2), plv=plv(r.ψ[i][r.inner])))
    e, s = ind(rExp), ind(rSim)
    logln(summary, @sprintf("  %-8s A1 = %6.1f / %6.1f με (depth %4.1f / %4.1f%%), A2/A1 = %.3f / %.3f (depth %4.1f / %4.1f%%), corr(A1,A2) = %+.2f / %+.2f, ψ PLV = %.2f / %.2f", signalsExp[i].short, e.A1, s.A1, 100e.d1, 100s.d1, e.A2/e.A1, s.A2/s.A1, 100e.d2, 100s.d2, e.c, s.c, e.plv, s.plv))
end

# ODS of the strongest lines of the experiment at the strain gauges, compared with the ODS of the simulation at the line with the same combination of its base frequencies, and with the strains of the aeroelastic modes at the gauges (MAC)
Ec = strainsExp[rExp.iA,:] .- sum(strainsExp[rExp.iA,:],dims=1)/length(rExp.iA)
Sc = strainsSim[rSim.iA,:] .- sum(strainsSim[rSim.iA,:],dims=1)/length(rSim.iA)
nODS = min(14, length(rExp.lines))
odsLines = sort(sort(rExp.lines, by=l -> -l.dB)[1:nODS], by=l -> l.f)
odsCombs = [combination(l.f, rExp.f1, rExp.f2; tol=rExp.tolLine, nmax=rExp.nmax) for l in odsLines]
odsLabels = [string(round(l.f,digits=2), " Hz (", combination_label(c), ")") for (l,c) in zip(odsLines,odsCombs)]
odsExp = [fourier_coefficient(Ec, rExp.tA, l.f) for l in odsLines]
simLineFreq(c) = isnothing(c) ? NaN : c.m*rSim.f1 + (c.n == 0 ? 0.0 : c.n*rSim.f2)
odsMAC = [mac(odsExp[i], φ) for i in 1:nODS, φ in modeStrains]
simMAC = [isnan(simLineFreq(c)) ? NaN : mac(odsExp[i], fourier_coefficient(Sc, rSim.tA, simLineFreq(c))) for (i,c) in enumerate(odsCombs)]
logln(summary, "\nODS of the strongest lines of the experiment at the gauges (root, g7, g10, LE and TE): MAC with the ODS of the simulation at the same combination of its base frequencies, and with the aeroelastic modes (largest two). Amplitudes (exp.) [με]: root LE, root TE, g7 LE, g7 TE, g10 LE, g10 TE")
for i in 1:nODS
    order = sortperm(odsMAC[i,:], rev=true)
    logln(summary, @sprintf("  %-22s %5.1f dB | sim. %6.2f Hz: MAC %.2f | %s | %s", odsLabels[i], odsLines[i].dB, simLineFreq(odsCombs[i]), simMAC[i], join([@sprintf("%s: %.2f", modeLabels[k], odsMAC[i,k]) for k in order[1:2]], ", "), join([@sprintf("%.0f", abs(x)) for x in odsExp[i]], " ")))
end

# Main indicators of the experiment and of the simulated cases (same signals): frequencies, depth of the modulation of the LCO (A1 of g7TE), and the 2nd group of the root IP strain (T1+IP1 mode): ratio to the 1st group, correlation of their envelopes and locking of its phase to twice that of the LCO
indicators(r) = (A1 = abs.(r.z1[iRef][r.inner]); A1ip = abs.(r.z1[iIP][r.inner]); A2ip = abs.(r.z2[iIP][r.inner]); (f1=r.f1, f2=r.f2, depth=sqrt(mean_(center(A1).^2))/mean_(A1), ratio=mean_(A2ip)/mean_(A1ip), c=cor_(A1ip,A2ip), plv=plv(r.ψ[iIP][r.inner]), K=r.K01))
logln(summary, "\nMain indicators (A1: 1st group of g7TE; A2/A1, corr and PLV: root IP strain):")
logln(summary, "  case                            f1 [Hz]  f2 [Hz]  f1/f2   depth A1  A2/A1  corr(A1,A2)  PLV ψ   K (0-1)")
row(label, x) = logln(summary, @sprintf("  %-30s %7.3f  %7s  %6s  %6.1f%%   %5.2f   %+5.2f        %4.2f   %+5.2f", label, x.f1, isnan(x.f2) ? "-" : @sprintf("%.3f", x.f2), isnan(x.f2) ? "-" : @sprintf("%.3f", x.f1/x.f2), 100x.depth, x.ratio, x.c, x.plv, x.K))
row("experiment ID $refID", indicators(rExp))
for case in simCases
    file = string(absPath,"/",case.file,".jld2")
    if !isfile(file)
        logln(summary, "  $(case.label): data not available ($(case.file).jld2)")
        continue
    end
    d = load(file)
    r = characterize_LCO(d["t"], strain_signals(gauge_strains(d["K"])); tStart=simTStart, iRef=iRef, iOOP=iOOP, iIP=iIP, io=IOBuffer(), verbose=false)
    row(case.label, indicators(r))
end

# Save summary
write(string(absPath,"/S10ExperimentLCOCharacterization_ID",refID,"_summary.txt"), String(take!(copy(summary))))

## --- Plots ---
title = "ID $refID ($(data["tip_weight_config"]), $(θ) deg), $(tStart)-$(tEnd) s"
plot_LCO_characterization(rExp, t, signalsExp; figName=figName, modeFreqs=modeFreqs, slowModeFreq=modeFreqs[1], title=title)

# PSDs of the experiment and of the simulation (each normalized by its maximum)
plt_cmp = plot(layout=(3,2), size=(1000,780), plot_title="Experiment ID $refID vs simulation (normalized PSDs)", plot_titlefontsize=10)
for i in eachindex(signalsExp)
    for (r,c,lab) in ((rExp,:black,"Experiment"), (rSim,:red,"AeroBeams"))
        f,P = r.psds[i]
        mask = 0 .< f .<= 130
        plot!(plt_cmp[i], f[mask], 10*log10.(P[mask]/maximum(P[mask])), lw=1, c=c, alpha=0.7, label=i == 1 ? lab : false, title=signalsExp[i].name, titlefontsize=10, xlabel=i > 4 ? "Frequency [Hz]" : "", ylabel="PSD [dB]", xlims=[0,130], ylims=[-100,5], legend=:topright, legendfontsize=8)
    end
end
savefig(plt_cmp, figName("PSDcomparison"))

# MAC of the ODS of the experiment at the gauges with the aeroelastic modes and with the ODS of the simulation (cells drawn as shapes)
columns = vcat(modeLabels, "simulation (same line)")
M = hcat(odsMAC, simMAC)
plt_mac = plot(xticks=(1:length(columns), columns), yticks=(1:nODS, odsLabels), xrotation=45, xlims=[0.5,length(columns)+0.5], ylims=[0.5,nODS+0.5], size=(950,650), tickfont=font(8), title="ODS of the experiment at the strain gauges (ID $refID) vs aeroelastic modes and simulation", titlefontsize=10, bottom_margin=12mm, left_margin=5mm, grid=false)
for i in 1:nODS, k in eachindex(columns)
    v = M[i,k]
    plot!(plt_mac, Shape([k-0.5,k+0.5,k+0.5,k-0.5], [i-0.5,i-0.5,i+0.5,i+0.5]), fillcolor=isnan(v) ? :lightgray : get(AeroBeams.ColorSchemes.viridis, v), lw=0, label=false)
    isnan(v) || annotate!(plt_mac, k, i, text(@sprintf("%.2f", v), 7, v > 0.5 ? :black : :white))
end
scatter!(plt_mac, [NaN,NaN], [NaN,NaN], zcolor=[0,1], clims=(0,1), c=:viridis, colorbar_title="MAC", label=false)
savefig(plt_mac, figName("ODS_MAC"))

println("Finished S10LCOCharacterizationExperiment.jl")