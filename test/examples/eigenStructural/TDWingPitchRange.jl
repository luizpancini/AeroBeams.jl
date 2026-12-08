using AeroBeams

# Pitch angle range [rad]
θRange = LinRange(0,π/2,21)

# Discretization
nElem = 20

# Initialize model
TDWingPitchRange = create_TDWing(nElem=nElem)

# Number of modes to track
nModes = 4

# Eigensolver method and minimum number of eigenvalues to be computed
eigenmethod = :arnoldi
nev = 40

# Initialize outputs
eigensols = Array{EigenSolution}(undef,length(θRange))
tip_u2 = Array{Float64}(undef,length(θRange))
tip_u3 = Array{Float64}(undef,length(θRange))
tip_twist = Array{Float64}(undef,length(θRange))

# Loop configurations
for (i,θ) in enumerate(θRange)
    display("Solving for root angle = $(round(θ*180/π,digits=3)) deg")
    # Update wing pitch angle
    update_beam_orientation!(TDWingPitchRange; beam=TDWingPitchRange.beams[1],p0=transform_to_WM([0; 0; θ],from=:E321))
    # Create and solve problem
    problem = create_EigenProblem(model=TDWingPitchRange,eigenmethod=eigenmethod,nev=nev)
    solve!(problem)
    # Eigensolution
    eigensols[i] = problem.eigensolution
    # Get outputs
    lastNodeFinalState = problem.loadstepHistory.states[end][nElem].nodal
    tip_u2[i] = lastNodeFinalState.u2_b[2]
    tip_u3[i] = lastNodeFinalState.u2_b[3]
    tip_twist[i] = twist_angle(lastNodeFinalState.p2_b)
end

# Apply mode tracking
freqs,_ = mode_tracking(eigensols)

# Get frequencies of oscillatory modes in Hz
freqs,_ = filter_tracked_modes(rads2Hz.(freqs); fmin=eps(), maxTracks=nModes)

# Load reference solutions
# Columns: source (Exp or Num), quantity (tipU3_m: tip flapwise displacement [m], tipU2_m: tip chordwise displacement [m], tipTwist_deg: tip twist [deg]), root angle [deg], value
tip_vs_root_angle, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/TDWing/structural_tip_vs_root_angle.csv", ','; header=true)
# Columns: source (Exp or Num), mode (1: flapwise bending, 2: chordwise bending, 4: torsion), root angle [deg], frequency [Hz]
structural_freqs, _ = readdlm(pkgdir(AeroBeams)*"/test/referenceData/TDWing/structural_freqs.csv", ','; header=true)
# Reference data (one row per column in `columns`, one column per point) of the rows of `data` satisfying the conditions (column => value)
select_ref(data, conditions, columns) = permutedims(Float64.(data[reduce(.&, [data[:,c] .== v for (c,v) in conditions]), columns]))
u2_exp = select_ref(tip_vs_root_angle, [1=>"Exp", 2=>"tipU2_m"], 3:4)
u3_exp = select_ref(tip_vs_root_angle, [1=>"Exp", 2=>"tipU3_m"], 3:4)
th_exp = select_ref(tip_vs_root_angle, [1=>"Exp", 2=>"tipTwist_deg"], 3:4)
u2_num = select_ref(tip_vs_root_angle, [1=>"Num", 2=>"tipU2_m"], 3:4)
u3_num = select_ref(tip_vs_root_angle, [1=>"Num", 2=>"tipU3_m"], 3:4)
th_num = select_ref(tip_vs_root_angle, [1=>"Num", 2=>"tipTwist_deg"], 3:4)
# Experimental frequencies: first row is the root angle, the next rows are those of modes 1, 2 and 4
freqs_exp = vcat(select_ref(structural_freqs, [1=>"Exp", 2=>1], 3:3), [select_ref(structural_freqs, [1=>"Exp", 2=>m], 4:4) for m in [1,2,4]]...)
freqs_num = [select_ref(structural_freqs, [1=>"Num", 2=>m], 3:4) for m in [1,2,4]]

## Plots
# Set paths
relPath = "/test/outputs/figures/eigenStructural/TDWingPitchRange"
absPath = string(pwd(),relPath)
mkpath(absPath)

# Plot configurations
colors = cgrad(:darkrainbow, 3, categorical=true)
lw = 2
ms = 5
msw = 0
gr()

# Tip flapwise displacement
plt1 = plot(xlabel="Root angle [deg]", ylabel="Tip flapwise displacement [m]", xticks=collect(0:15:90))
plot!(rad2deg.(θRange), -tip_u3, c=:black, lw=lw, ls=:solid, label="AeroBeams")
plot!(u3_num[1,:], u3_num[2,:], c=:black, lw=lw, ls=:dash, label="Tang & Dowell (2001) - Num.")
scatter!(u3_exp[1,:], u3_exp[2,:], mc=:black, ms=ms, msw=msw, label="Tang & Dowell (2001) - Exp.")
display(plt1)
savefig(string(absPath,"/TDWingPitchRange_u3.pdf"))

# Tip chordwise displacement
plt2 = plot(xlabel="Root angle [deg]", ylabel="Tip chordwise displacement [m]", xticks=collect(0:15:90))
plot!(rad2deg.(θRange),-tip_u2, c=:black, lw=lw, ls=:solid, label="AeroBeams")
plot!(u2_num[1,:],u2_num[2,:], c=:black, lw=lw, ls=:dash, label="Tang & Dowell (2001) - Num.")
scatter!(u2_exp[1,:],u2_exp[2,:], mc=:black, ms=ms, msw=msw, label="Tang & Dowell (2001) - Exp.")
display(plt2)
savefig(string(absPath,"/TDWingPitchRange_u2.pdf"))

# Tip twist
plt3 = plot(xlabel="Root angle [deg]", ylabel="Tip twist [deg]", xticks=collect(0:15:90), legend=:bottom)
plot!(rad2deg.(θRange),-tip_twist, c=:black, lw=lw, ls=:solid, label="AeroBeams")
plot!(th_num[1,:],th_num[2,:], c=:black, lw=lw, ls=:dash, label="Tang & Dowell (2001) - Num.")
scatter!(th_exp[1,:],th_exp[2,:], mc=:black, ms=ms, msw=msw, label="Tang & Dowell (2001) - Exp.")
display(plt3)
savefig(string(absPath,"/TDWingPitchRange_twist.pdf"))

# Structural frequencies 
plt4 = plot(xlabel="Root angle [deg]", ylabel="Frequency [Hz]", legend=:outertop, xticks=collect(0:15:90), ylims=[0,30])
modeLabels = ["Flapwise bending" "Chordwise bending" "Torsion"]
plot!([NaN],[NaN], c=:black, lw=lw, ls=:solid, label="AeroBeams")
plot!([NaN],[NaN], c=:black, lw=lw, ls=:dash, label="Tang & Dowell (2001) - Num.")
scatter!([NaN],[NaN], mc=:black, ms=ms, msw=msw, label="Tang & Dowell (2001) - Exp.")
for (m,mode) in enumerate([1,2,4])
    plot!(rad2deg.(θRange), freqs[mode,:], c=colors[m], lw=lw, ls=:solid, label=false)
    plot!(freqs_num[m][1,:],freqs_num[m][2,:], c=colors[m], lw=lw, ls=:dash, label=false)
    scatter!(freqs_exp[1,:],freqs_exp[1+m,:], mc=colors[m], ms=ms, msw=msw, label=false)
    isfinite(freqs[mode,1]) && annotate!(30, freqs[mode,1], text(modeLabels[m], :bottom, colors[m]))
end
display(plt4)
savefig(string(absPath,"/TDWingPitchRange_freqs.pdf"))

println("Finished TDWingPitchRange.jl")
