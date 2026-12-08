# This script is used to calibrate the T1 mode by adjusting the factors applied when applyTipInertiaCorrection=true, correcting Iyy[end], in inertia_matrices_Pazy for the S0 Pazy model
using AeroBeams

# Mesh
mesh = :refined

# Number of modes to track
nModes = 4

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :krylovkit
nev = mesh == :nominal ? 45 : 60

# Model
model,_ = create_Pazy(aeroSolver=QuasiSteady(),mesh=mesh,tipRodInertiaCorrection=true,gravityVector=zeros(3))

# Create and solve problem
problem = create_EigenProblem(model=model,eigenmethod=eigenmethod,nev=nev)
solve!(problem)

# Eigensolution
eigensol = problem.eigensolution
# Modal frequencies
freqs = imag.(eigensol.λ)
# Oscillatory frequencies in Hz
freqsOsc,_ = filter_tracked_modes(rads2Hz.(freqs); fmin=eps(), maxTracks=nModes)

# Load NASTRAN reference data (derived from https://doi.org/10.2514/1.J066240)
nastranS0F = readdlm(pkgdir(AeroBeams)*"/test/referenceData/PazyS0/S0_modal_frequencies_flextip.csv", ',')[[1,2,3,4],3]

# Compute relative differences [%]
ϵ = 100*(freqsOsc ./ nastranS0F .- 1)

# Mode labels
modeLabels = ["OOP1", "OOP2", "T1", "OOP3"]

# Pretty table for modal frequency comparison
data = hcat(
    [modeLabels[i] for i in 1:nModes], 
    freqsOsc,
    nastranS0F,
    ϵ,
    )

table = pretty_table(
    String,
    data;
    column_labels    = ["Mode", 
                        "AeroBeams [Hz]", 
                        "Nastran [Hz]",
                        "Δ Nastran [%]"],
    title            = "Modal Frequency Comparison",
    formatters       = [
    (v, i, j) -> (j in (2, 3) && v isa Number) ? round(v, digits=2) : v,
    (v, i, j) -> (j in (4) && v isa Number) ? string(round(v, digits=2), " %") : v,
    ],
)
print(table)

println("Finished S0TipInertiaCalibration.jl")