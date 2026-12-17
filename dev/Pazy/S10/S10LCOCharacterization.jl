using AeroBeams, Random, JLD2, LinearAlgebra, Printf
include(joinpath(@__DIR__,"..","General","LCOCharacterizationTools.jl"))

# Characterization of the LCO of S10ConstantAirspeed.jl (approximately the condition of most of the run of ID 5209 of S10MatchingAirspeedSweep.jl) with tools of nonlinear dynamics (see dev/Pazy/General/LCOCharacterizationTools.jl): identification of the spectral lines as combinations of base frequencies, operational deflection shapes (ODS) of the lines compared with the aeroelastic modes about the steady state (MAC), envelopes and phases of the harmonic groups (Hilbert transform), slow (modulation) dynamics, Poincaré section, return map, autocorrelation, bicoherence, the 0-1 test for chaos and the growth of the modulation. The response is simulated once and saved (set `rerun` to simulate again). The findings are summarized in dev/Pazy/S10/outputs/S10LCOCharacterization/README.md

# Angle of sweep [rad]
Λ = deg2rad(10)

# Tip mass configuration (:LE or :TE) and flutter protection system setting
tipMassConfig = :LE
fps = :none

# Root pitch angle [rad]
θ = deg2rad(10)

# Nominal (constant) airspeed [m/s]
Unom = 42.3

# Time variables [s]: the response is saved every saveΔt (only the midpoint states of all elements are tracked)
tf = 30
Δt = 1e-4
saveΔt = 1e-3
trackingFrequency = round(Int, saveΔt/Δt)

# Airspeed profile: constant at Unom, with a small random noise to induce flutter (as in S10ConstantAirspeed.jl)
σn = 1e-3 * Unom
rng = Xoshiro(1234)
smoothingWindow = Int(1e4)
noiseRaw = σn .* randn(rng, round(Int, tf/Δt) + 1)
noise = moving_average(noiseRaw, smoothingWindow)
U = t -> Unom + noise[clamp(round(Int, t/Δt) + 1, 1, length(noise))]

# Time integration method for the dynamic solver
integrationMethod = GeneralizedAlpha(ρ∞=0.8)

# Mesh: :nominal or :refined
mesh = :refined

# Flag to model the wingtip rod as a beam (true) or with its inertia only (false)
beamWingtipRod = true

# Number of elements of the wingtip rod beam (used only if beamWingtipRod is true)
nElementsWingtipRod = 16

# Flag for the ad hoc correction of the torsional inertia of the tip with the rod modeled by its inertia
tipRodInertiaCorrection = !beamWingtipRod

# Structural damping coefficients for the wing and wingtip rod
μWing = 5e-6
μRod = 5e-5

# Aerodynamic solver
aeroSolver = Indicial()

# Factor on the in-plane bending stiffness of the main wing (1 for the actual wing). Numerical experiment to detune the mode that results from the coupling of the first torsion and in-plane bending (by the static deflection) from the second harmonic of the LCO
wingIPStiffnessFactor = 1.0

# Factor on the elastic moduli (E and G) of the wingtip rod modeled as a beam (1 for the actual rod). Numerical experiment on the effect of the flexibility of the rod
rodStiffnessFactor = 1.0

# System solver for the dynamic problem
systemSolver = create_NLsolver(method=:newton,linesearch=false,displayStatus=false,parallel=true)

# Flag to simulate the response even if its data is saved
rerun = true

# Start of the time window of the analysis, after the transient [s]
tStart = 15

# Maximum frequency of the aeroelastic modes compared with the ODS [Hz]
fmaxModes = 150

# Strain gauge coordinates on the cross-section (the spar cs is 60 x 2.25 mm)
x2SG_LE = 50e-3/2    # x2-position: on LE
x2SG_TE = -50e-3/2   # x2-position: on TE
x3SG = 2.25e-3/2     # x3-position: on top

# Geometric properties
nElem,L,chord,referenceAxis,nodalPositions = geometrical_properties_Pazy(Λ=Λ,mesh=mesh)

# Element whose midpoint is closest to the strain gauge g7 (≈40% of the semispan, 225 mm from the root)
tMid = (nodalPositions[1:end-1] .+ nodalPositions[2:end])/2 * L
SGelem = argmin(abs.(tMid .- 0.225))

# Get tip masses and inertias for the current configuration
tipMasses, ηtipMasses, tipMassesInertias = pazy_fixed_tip_inertias(Λ=Λ, tipMassConfig=tipMassConfig, fps=fps, beamWingtipRod=beamWingtipRod)

# Name of the wingtip rod model, for the outputs
rodModel = beamWingtipRod ? "BeamRod" : "InertiaRod"

# Case ID
idString = string(tipMassConfig, "_FPS", fps, "_Theta", round(rad2deg(θ),digits=1), "_U", Unom, "_tf", tf, "_", aeroSolver.name, "_" , String(mesh), "_mesh", "_μWing", μWing, "_μRod", μRod, wingIPStiffnessFactor == 1 ? "" : string("_IPStiffness", wingIPStiffnessFactor), rodStiffnessFactor == 1 ? "" : string("_RodStiffness", rodStiffnessFactor), !beamWingtipRod && !tipRodInertiaCorrection ? "_noTipInertiaCorrection" : "")

# Set paths
relPath = "/dev/Pazy/S10/outputs/S10LCOCharacterization"
absPath = string(pwd(),relPath)
mkpath(absPath)
dataFile = string(absPath,"/S10",rodModel,"LCOCharacterization_",idString,".jld2")

# Scales the in-plane bending stiffness of the elements of the main wing by `factor`: the diagonal term of the curvature κ3 by factor and its couplings by sqrt(factor), which preserves positive definiteness
function scale_wing_inplane_stiffness!(model, factor)
    factor == 1 && return model
    @assert model.beams[1].name == "mainWing"
    for element in model.beams[1].elements
        s = element.sectional
        d = Diagonal([1,1,1,1,1,sqrt(factor)])
        C = AeroBeams.SMatrix{6,6,Float64}(inv(d*inv(Matrix(s.C))*d))
        setfield!(element, :sectional, AeroBeams.ElementSectional(C, s.I, C[1:3,1:3], C[1:3,4:6], C[4:6,1:3], C[4:6,4:6], s.I_11, s.I_12, s.I_21, s.I_22, s.ηtilde, s.μ, s.μd, s.μd11, s.μd12, s.μd21, s.μd22, s.hasDamping))
    end
    return model
end

# Data of the wingtip rod with the elastic moduli scaled by rodStiffnessFactor (keyword arguments of create_Pazy: with the data of the rod given, its fps is set by the data and create_Pazy requires fps=:nominal)
@assert rodStiffnessFactor == 1 || beamWingtipRod "rodStiffnessFactor requires beamWingtipRod=true"
rodKwargs = rodStiffnessFactor == 1 ? (fps=fps,) : let rod = AeroBeams.wingtip_rod_Pazy(Λ,tipMassConfig,fps)
    (fps=:nominal, wingtipRodData=merge(rod, (E=rodStiffnessFactor*rod.E, G=rodStiffnessFactor*rod.G)))
end

# Model of the wing for the given airspeed (constant or function of time) and aerodynamic solver
pazy_model(airspeed; aeroSolver=aeroSolver, gravityVector=[0,0,-9.80665], tipLossFunctionIsAirspeedDependent=false) = scale_wing_inplane_stiffness!(first(create_Pazy(; aeroSolver=aeroSolver,sweepAngle=Λ,mesh=mesh,tipMassConfig=tipMassConfig,beamWingtipRod=beamWingtipRod,nElementsWingtipRod=nElementsWingtipRod,tipRodInertiaCorrection=tipRodInertiaCorrection,tipMasses=tipMasses,ηtipMasses=ηtipMasses,tipMassesInertias=tipMassesInertias,pitchAngle=θ,airspeed=airspeed,gravityVector=gravityVector,tipLossFunctionIsAirspeedDependent=tipLossFunctionIsAirspeedDependent,μWing=μWing,μRod=μRod,rodKwargs...)), wingIPStiffnessFactor)

# Field of displacements and rotations of the midpoints of all elements (wing, rigid link and rod): u and p*c/2, resolved in basis A (the rotation parameters are scaled by half of the chord, to be comparable to the displacements)
field(u,p) = vcat(u, chord/2*p)
state_field(states) = reduce(vcat, [field(s.midpoint.u, s.midpoint.p) for s in states])

# Complex field of the mode of eigenvector v of the problem (linearized about its steady state)
function mode_field(problem, v)
    elements = problem.model.assemblyData.elements
    forceScaling = problem.model.assemblyData.forceScaling
    φ = ComplexF64[]
    for element in elements
        re, im_ = AeroBeams.ModalState(), AeroBeams.ModalState()
        AeroBeams.element_modal_states!(element, re, real.(v), forceScaling)
        AeroBeams.element_modal_states!(element, im_, imag.(v), forceScaling)
        append!(φ, field(re.midpoint.u, re.midpoint.p) .+ im .* field(im_.midpoint.u, im_.midpoint.p))
    end
    return φ
end

# Fraction of the energy of the main wing's displacements in a mode (axial, in-plane, out-of-plane, torsion), from the complex field of the mode
function wing_energies(φ, problem)
    elements = problem.model.assemblyData.elements
    E = zeros(4)
    for e in 1:nElem
        R0 = elements[e].geometry.R0
        ub = R0' * φ[6(e-1)+1:6(e-1)+3]
        pb = R0' * φ[6(e-1)+4:6e]
        E .+= abs2.([ub[1], ub[2], ub[3], pb[1]])
    end
    return E / sum(E)
end

## --- Simulate (or load) the response ---
if rerun || !isfile(dataFile)
    # In vacuo modes (zero airspeed and gravity), labeled by the dominant displacement component of the wing (A, IP, OOP or T) or as rod (R) modes when the energy of the wing is small
    println("Solving in vacuo eigenproblem")
    vacuoProblem = create_EigenProblem(model=pazy_model(0; aeroSolver=QuasiSteady(), gravityVector=zeros(3)), eigenmethod=:krylovkit, nev=40)
    solve!(vacuoProblem)
    λv = vacuoProblem.eigensolution.λ
    iv = sort(filter(j -> 0 < imag(λv[j]) < 2π*fmaxModes, eachindex(λv)), by=j -> imag(λv[j]))
    vacuoFreqs = rads2Hz.(imag.(λv[iv]))
    vacuoFields = [mode_field(vacuoProblem, vacuoProblem.eigensolution.V[:,j]) for j in iv]
    vacuoLabels = String[]
    let counts = Dict{String,Int}()
        for φ in vacuoFields
            E = wing_energies(φ, vacuoProblem)
            rodEnergy = beamWingtipRod ? sum(abs2, φ[6nElem+1:end]) : 0.0
            wingEnergy = sum(abs2, φ[1:6nElem])
            name = wingEnergy < 0.15*rodEnergy ? "R" : ["A","IP","OOP","T"][argmax(E)]
            counts[name] = get(counts, name, 0) + 1
            push!(vacuoLabels, string(name, counts[name]))
        end
    end
    println("In vacuo modes: ", join([@sprintf("%s %.2f Hz", l, f) for (l,f) in zip(vacuoLabels,vacuoFreqs)], ", "))

    # Aeroelastic modes about the steady state at the nominal airspeed
    println("Solving aeroelastic eigenproblem at U = $Unom m/s")
    eigenProblem = create_EigenProblem(model=pazy_model(Unom), eigenmethod=:krylovkit, nev=70)
    solve!(eigenProblem)
    λa = eigenProblem.eigensolution.λ
    ia = sort(filter(j -> 2π*0.5 < imag(λa[j]) < 2π*fmaxModes, eachindex(λa)), by=j -> imag(λa[j]))
    modeFreqs = rads2Hz.(imag.(λa[ia]))
    modeDampings = real.(λa[ia]) ./ abs.(λa[ia])
    modeFields = [mode_field(eigenProblem, eigenProblem.eigensolution.V[:,j]) for j in ia]
    modeWingEnergies = [wing_energies(φ, eigenProblem) for φ in modeFields]
    modeVacuoMACs = [[mac(φ,ϕ) for ϕ in vacuoFields] for φ in modeFields]
    steadyEigenField = state_field([e.state for e in eigenProblem.model.assemblyData.elements])

    # Dynamic problem
    println("Solving dynamic problem")
    dynModel = pazy_model(U; tipLossFunctionIsAirspeedDependent=true)
    steadyProblem = create_SteadyProblem(model=dynModel)
    solve!(steadyProblem)
    # Quantities saved at each tracked time step (tip kinematics and strains at the gauge g7), so that only the midpoint states are tracked in full
    probes = (
        tipOOP = elements -> -elements[nElem].state.nodal.u2[1],
        tipTwist = elements -> twist_angle(elements[nElem].state.nodal.p2_b),
        tipAoA = elements -> elements[nElem].aero.stateCache.attachedVars.unsteadyKin.αₑ,
        ϵ11SG = elements -> elements[SGelem].state.midpoint.γ[1],
        κ2SG = elements -> elements[SGelem].state.midpoint.κ[2],
        κ3SG = elements -> elements[SGelem].state.midpoint.κ[3],
    )
    dynamicProblem = create_DynamicProblem(model=dynModel,integrationMethod=integrationMethod,finalTime=tf,Δt=Δt,systemSolver=systemSolver,x0=steadyProblem.systemArrays.x,trackingFrequency=trackingFrequency,trackedData=[:midpoint],probes=probes,probesFrequency=trackingFrequency)
    solve!(dynamicProblem)

    # Unpack the saved response: fields of displacements and rotations, curvatures of all elements, tip kinematics and strains at the gauge g7
    sol = dynamicProblem.solutionHistory
    nT = sol.index - 1
    t = sol.t[1:nT]
    Ut = U.(t)
    states = sol.states[1:nT]
    nElemAll = length(states[1])
    Y = reduce(hcat, [state_field(s) for s in states])'
    K = reduce(hcat, [reduce(vcat, [s.midpoint.κ for s in st]) for st in states])'
    tipOOP = sol.probes[:tipOOP][1:nT]
    tipTwist = sol.probes[:tipTwist][1:nT]
    tipAoA = sol.probes[:tipAoA][1:nT]
    ϵ11SG = sol.probes[:ϵ11SG][1:nT]
    κ2SG = sol.probes[:κ2SG][1:nT]
    κ3SG = sol.probes[:κ3SG][1:nT]
    epsSGLE = ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_LE
    epsSGTE = ϵ11SG .- κ2SG*x3SG .- κ3SG*x2SG_TE
    states = nothing; sol = nothing; dynamicProblem = nothing; GC.gc()

    # Save
    jldsave(dataFile; t, Ut, Y=Matrix(Y), K=Matrix(K), tipOOP, tipTwist, tipAoA, epsSGLE, epsSGTE, nElemAll, vacuoFreqs, vacuoLabels, vacuoFields, modeFreqs, modeDampings, modeFields, modeWingEnergies, modeVacuoMACs, steadyEigenField)
    println("Saved response to $dataFile")
end

# Load
data = load(dataFile)
t, Ut, Y, K = data["t"], data["Ut"], data["Y"], data["K"]
tipOOP, tipTwist, tipAoA, epsSGLE, epsSGTE = data["tipOOP"], data["tipTwist"], data["tipAoA"], data["epsSGLE"], data["epsSGTE"]
nElemAll = data["nElemAll"]
vacuoFreqs, vacuoLabels, vacuoFields = data["vacuoFreqs"], data["vacuoLabels"], data["vacuoFields"]
modeFreqs, modeDampings, modeFields, modeWingEnergies, modeVacuoMACs = data["modeFreqs"], data["modeDampings"], data["modeFields"], data["modeWingEnergies"], data["modeVacuoMACs"]
steadyEigenField = data["steadyEigenField"]

## --- Analysis ---
# Signals (common to the experiments: tip OOP displacement and twist, and strains of the gauges g7 and at the root, in which (LE+TE)/2 is due to the out-of-plane bending and (LE-TE)/2 to the in-plane bending; those at the root are computed from the curvatures of the root element, without the axial strain), and the torsional curvature of the root element. Reference signal for the phase of the LCO: g7 TE strain (the gauge with the lowest noise in the experiments); OOP signal for the Poincaré section: tip OOP displacement; IP signal: root IP strain
signals = [
    (name="Tip OOP disp. [% semispan]", short="tipOOP", x=tipOOP/L*100),
    (name="Tip twist [deg]", short="tipTwist", x=tipTwist),
    (name="g7 LE strain [\$\\mu\\epsilon\$]", short="g7LE", x=epsSGLE*1e6),
    (name="g7 TE strain [\$\\mu\\epsilon\$]", short="g7TE", x=epsSGTE*1e6),
    (name="Root OOP strain (LE+TE)/2 [\$\\mu\\epsilon\$]", short="rootOOP", x=-K[:,2]*x3SG*1e6),
    (name="Root IP strain (LE-TE)/2 [\$\\mu\\epsilon\$]", short="rootIP", x=-K[:,3]*x2SG_LE*1e6),
    (name="Root torsion curvature \$\\kappa_1\$ [1/m]", short="kappa1", x=K[:,1]),
]
iRef, iOOP, iIP = 4, 1, 6

# Labels of the aeroelastic modes: frequency and the in vacuo modes with MAC above 0.2 (in decreasing order)
modeLabels = map(eachindex(modeFreqs)) do k
    order = sortperm(modeVacuoMACs[k], rev=true)
    parts = [vacuoLabels[j] for j in order if modeVacuoMACs[k][j] >= 0.2]
    string(round(modeFreqs[k],digits=1), " Hz (", isempty(parts) ? "?" : join(parts,"+"), ")")
end
summary = IOBuffer()
logln(summary, "Case: ", idString)
logln(summary, "Aeroelastic modes at U = $Unom m/s (wing energy fractions A, IP, OOP, T):")
for k in eachindex(modeFreqs)
    logln(summary, @sprintf("  %-28s ζ = %+.4f   (%.2f, %.2f, %.2f, %.2f)", modeLabels[k], modeDampings[k], modeWingEnergies[k]...))
end

# Mean deflection: steady state vs mean of the LCO (OOP displacement of the midpoint of the tip element of the wing)
iA = findall(tStart .<= t)
iOOPfield = 6(nElem-1)+1
logln(summary, @sprintf("OOP disp. of the tip element's midpoint: steady (U = Unom) = %.2f%% semispan, LCO mean = %.2f%%, LCO range = [%.2f, %.2f]%%", -steadyEigenField[iOOPfield]/L*100, -mean_(Y[iA,iOOPfield])/L*100, extrema(-Y[iA,iOOPfield]/L*100)...))

# Characterization of the LCO, with the slow dynamics compared with the first aeroelastic mode (OOP1)
r = characterize_LCO(t, signals; tStart=tStart, iRef=iRef, iOOP=iOOP, iIP=iIP, io=summary, slowMode=(f=modeFreqs[1], ζ=-modeDampings[1]))

# Operational deflection shapes of the strongest lines (in the field of all elements), and their MAC with the aeroelastic modes
Yc = Y[iA,:] .- sum(Y[iA,:],dims=1)/length(iA)
nODS = min(16, length(r.lines))
odsLines = sort(sort(r.lines, by=l -> -l.dB)[1:nODS], by=l -> l.f)
odsLabels = [string(round(l.f,digits=2), " Hz (", combination_label(combination(l.f, r.f1, r.f2; tol=r.tolLine)), ")") for l in odsLines]
odsMAC = [mac(fourier_coefficient(Yc, r.tA, l.f), φ) for l in odsLines, φ in modeFields]
logln(summary, "MAC between the ODS of the strongest lines and the aeroelastic modes (largest two):")
for (i,l) in enumerate(odsLines)
    order = sortperm(odsMAC[i,:], rev=true)
    logln(summary, @sprintf("  %-26s %5.1f dB: %s", odsLabels[i], l.dB, join([@sprintf("%s: %.2f", modeLabels[k], odsMAC[i,k]) for k in order[1:2]], ", ")))
end

# Save summary
write(string(absPath,"/S10",rodModel,"LCOCharacterization_",idString,"_summary.txt"), String(take!(copy(summary))))

## --- Plots ---
figName(s) = string(absPath,"/S10",rodModel,"LCOCharacterization_",idString,"_",s,".pdf")
caseTitle = string("S10", tipMassConfig, ", FPS ", fps, ", ", rodModel, !beamWingtipRod && !tipRodInertiaCorrection ? " (no inertia corr.)" : "", ", U = ", Unom, " m/s", wingIPStiffnessFactor == 1 ? "" : ", EI3 x$(wingIPStiffnessFactor)", rodStiffnessFactor == 1 ? "" : ", rod E x$(rodStiffnessFactor)")
plot_LCO_characterization(r, t, signals; figName=figName, modeFreqs=modeFreqs, slowModeFreq=modeFreqs[1], title=caseTitle)

# MAC between the ODS of the strongest lines and the aeroelastic modes (cells drawn as shapes, which are not smoothed by PDF viewers)
plt_mac = plot(xticks=(1:length(modeFields), modeLabels), yticks=(1:nODS, odsLabels), xrotation=45, xlims=[0.5,length(modeFields)+0.5], ylims=[0.5,nODS+0.5], size=(900,650), tickfont=font(8), title="ODS of the spectral lines vs aeroelastic modes ($caseTitle)", titlefontsize=10, bottom_margin=10mm, left_margin=5mm, grid=false)
for i in 1:nODS, k in eachindex(modeFields)
    plot!(plt_mac, Shape([k-0.5,k+0.5,k+0.5,k-0.5], [i-0.5,i-0.5,i+0.5,i+0.5]), fillcolor=get(AeroBeams.ColorSchemes.viridis, odsMAC[i,k]), lw=0, label=false)
    annotate!(plt_mac, k, i, text(@sprintf("%.2f", odsMAC[i,k]), 7, odsMAC[i,k] > 0.5 ? :black : :white))
end
scatter!(plt_mac, [NaN,NaN], [NaN,NaN], zcolor=[0,1], clims=(0,1), c=:viridis, colorbar_title="MAC", label=false)
savefig(plt_mac, figName("ODS_MAC"))

println("Finished S10LCOCharacterization.jl")