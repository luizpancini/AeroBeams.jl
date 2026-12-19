# This script is used to calibrate the T1 mode by adjusting the factor applied when applyTipInertiaCorrection=true, correcting Iyy[end], in inertia_matrices_Pazy for the S10 LE Pazy model with the fixed weights (fps=:none) and the rod lumped in the tip (beamWingtipRod=false, inertia-rod approach). The factor of the wing with the FPS is calibrated in S10TipInertiaCalibration.jl. Set the result in tip_inertia_factor_Pazy (src/SampleModels.jl)
using AeroBeams

# Sweep angle [rad]
Λ = deg2rad(10)

# Tip mass configuration
tipMassConfig = :LE

# Mesh
mesh = :refined

# Number of modes to track
nModes = 4

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = mesh == :nominal ? 45 : 60

# Index of the T1 mode among the tracked ones, and the tolerance of its frequency [Hz]
iT1 = 3
tol = 5e-3

# Mode labels
modeLabels = ["OOP1", "OOP2", "T1", "OOP3"]

# Load NASTRAN reference data (Nastran model with the flexible tip rod and the fixed weights)
nastranS10LEF = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS10/S10_LE_fixedWeight_modal_frequencies_flextip.csv", ',')[1:nModes,3]

# Torsional inertia of the tip node in the data of the model [kg m²]
file = AeroBeams.Pazy_data_file(:inertia, Λ, mesh; config=tipMassConfig, fixedWeight=true)
data, header = readdlm(file, ','; header=true)
IyyTip = Float64.(data[end, findfirst(==("Iyy"), vec(header))])

# Modal frequencies [Hz] of the wing with the tip inertia factor given by `factor` on the Iyy of the tip node. The factor is applied as a point inertia with the corresponding increment, with no mass, at the tip node, so that it can be varied without changing the data
function modal_frequencies(factor)
    δ = (factor - 1)*IyyTip
    model,_ = create_Pazy(aeroSolver=QuasiSteady(),sweepAngle=Λ,mesh=mesh,tipMassConfig=tipMassConfig,fps=:none,beamWingtipRod=false,tipMasses=[0.0],ηtipMasses=[zeros(3)],tipMassesInertias=[Matrix(Diagonal([0.0,δ,0.0]))],gravityVector=zeros(3))
    problem = create_EigenProblem(model=model,eigenmethod=eigenmethod,nev=nev)
    solve!(problem)
    freqsOsc,_ = filter_tracked_modes(rads2Hz.(imag.(problem.eigensolution.λ)); fmin=eps(), maxTracks=nModes)
    return vec(freqsOsc)
end

# Frequency error of the T1 mode relative to Nastran [Hz]
T1_error(factor) = modal_frequencies(factor)[iT1] - nastranS10LEF[iT1]

# Secant method for the factor that matches the T1 frequency of Nastran
factors = [1.0, 1.2]
errors = T1_error.(factors)
for k in 1:10
    display("factor = $(round(factors[end],digits=4)): T1 error = $(round(errors[end],digits=4)) Hz")
    abs(errors[end]) < tol && break
    push!(factors, factors[end] - errors[end]*(factors[end]-factors[end-1])/(errors[end]-errors[end-1]))
    push!(errors, T1_error(factors[end]))
end
factorCalibrated = factors[end]

# Frequencies without the factor and with the calibrated one
freqsNoFactor = modal_frequencies(1.0)
freqsCalibrated = modal_frequencies(factorCalibrated)

# Pretty tables for modal frequency comparison
for (label, freqs) in (("factor = 1", freqsNoFactor), ("factor = $(round(factorCalibrated,digits=4))", freqsCalibrated))
    table = pretty_table(
        String,
        hcat(modeLabels, freqs, nastranS10LEF, 100*(freqs ./ nastranS10LEF .- 1));
        column_labels    = ["Mode", 
                            "AeroBeams [Hz]", 
                            "Nastran [Hz]",
                            "Δ Nastran [%]"],
        title            = "Modal Frequency Comparison - S10 LE, fixed weights, $label",
        formatters       = [
        (v, i, j) -> (j in (2, 3) && v isa Number) ? round(v, digits=2) : v,
        (v, i, j) -> (j in (4) && v isa Number) ? string(round(v, digits=2), " %") : v,
        ],
    )
    print(table)
end

println("Calibrated tip inertia factor (Iyy of the tip node): ", round(factorCalibrated,digits=3))
println("Finished S10LEFixedWeightTipInertiaCalibration.jl")