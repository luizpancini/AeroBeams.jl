using AeroBeams, JLD2, FFTW, LinearAlgebra, Statistics, Printf

# Comparison of the flutter oscillations of the S10 Pazy simulations (S10ConstantAirspeed.jl) with those of the flutter tests: amplitude and frequency of the terms of the sum-of-sinusoids fits of the strains, as functions of the total amplitude of the oscillations
# The tests are the .jld2 files of the fits (test/referenceData/sweptPazyS10/flutter_fit), made by analysis_flutter_fit.jl (SweptPazyData/S10), where the fit procedure is described in detail. Each test (ID) is a combination of tip mass configuration (LE or TE), FPS (nominal, thicker or none, i.e. fixed tip masses) and root angle of attack. The simulations are the .jld2 files with the time histories saved by S10ConstantAirspeed.jl, one per combination of those arguments (and airspeed); their strains are fitted here with the same procedure
# The simulated oscillations start from a very small amplitude (airspeed noise), so the fits start when the amplitude (rms of the standard deviations of the root LE and TE strains in bins of env_dt) first reaches sim_amp_min, and end at the end of the time history (or before the first non-finite value)
# One figure is made for each group (tip mass at the LE or at the TE) and strain channel, with one panel per class of term (1×, 2×, 3×, low, other) and the amplitude (first row) and frequency (second row) of the terms against the total amplitude of the oscillations. The colors are the configurations (all_*) or the angles of attack (aoa_*); the tests are the filled markers and the simulations the crosses. At the end, the panels of the channel panelChannel are also saved and displayed as separate figures

## --- Configuration ---
# .jld2 files of S10ConstantAirspeed.jl
simDir = joinpath(pkgdir(AeroBeams),"dev","Pazy","S10","outputs","S10ConstantAirspeed","data")
# .jld2 files of the fits of the tests
refDir = joinpath(pkgdir(AeroBeams),"test","referenceData","sweptPazyS10","flutter_fit")
# Output directory for the comparison results (figures and data)
outDir = joinpath(pkgdir(AeroBeams),"dev","Pazy","S10","outputs","S10FlutterFitComparison")
# Directory for the figures
figDir = joinpath(outDir,"figures")
# Fits of the simulations (reused in the next executions, unless refit)
fitDir = joinpath(outDir,"data")
# If not empty, only the simulations whose file name contains one of these strings (e.g. ["LE_FPSnominal_BeamRod_AoA3.0"])
onlySims = String[]
# If not empty, only the tests whose file name contains one of these strings (e.g. ["ID_4032"])
onlyTests = String[]
# Fit the simulations again even if their fits are saved
refit = false
# Channels to analyze (strain measurements at different locations)
channels = ["strain_LE_root", "strain_TE_root", "strain_LE_g7", "strain_TE_g7", "strain_LE_g10", "strain_TE_g10"]
# Figure options
logAxes = false
showFigs = true
saveFigs = true
# Fonts (ticks, guides and legend) of the panels plotted separately, as in the other scripts of dev/Pazy
ts, fs, lfs = 10, 14, 10
# Tip mass configurations (LE or TE, as in configNames) of the panels plotted separately
panelGroups = ["LE"]
# Quantities of the panels plotted separately: "A" (amplitude), "f" (frequency) or both
panelQuantities = ["A"]
# Channel whose panels are also plotted as separate figures (one of channels, or empty to skip)
panelChannel = "strain_TE_root"
# Limits of the axes of each panel plotted separately, by its name without the channel (e.g. "all_LE_A_1x" for the amplitude of the 1× terms of the LE group, all configurations); panels without an entry are automatic. E.g. panelXlims = Dict("all_LE_A_1x" => (0, 100)), panelYlims = Dict("all_LE_A_1x" => (0, 50))
panelXlims = Dict("all_LE_A_2x" => (0, 600),
                  "aoa_LE_A_2x" => (0, 600), 
                  "all_LE_A_3x" => (0, 600),
                  "aoa_LE_A_3x" => (0, 600)
                  )
panelYlims = Dict("all_LE_A_2x" => (0, 100), 
                  "aoa_LE_A_2x" => (0, 100),
                  "all_LE_A_3x" => (0, 100),
                  "aoa_LE_A_3x" => (0, 100)
                  )

# Names (as in the files of the tests) of the tip weight configurations, given the tip mass configuration and FPS of the simulations
configNames = Dict((:TE,:nominal) => "FPS TE 10g", (:LE,:nominal) => "FPS LE 10g", (:LE,:thicker) => "Thicker FPS LE", (:LE,:none) => "Fixed 10g LE")

# Simulations: sampling interval [s] of the fitted signals (the tests were sampled at 1 kHz) and amplitude [µε] at which the fits start
simFitDt = 1e-3
simAmpMin = 20.0
envDt = 0.5

# Window and fit parameters (same as in SweptPazyData/S10/analysis_flutter_fit.jl)
nTerms = 4
windowS = 0.8
windowMinS = 0.25
ampBlocks = 4
maxAmpChange = 0.3
hopFrac = 0.5
fMin = 3.0
fMax = 120.0
peakSep = 3.0
maxDf = 1.0
nfftFactor = 16
flutterFreqGuess = (LE=30.0, TE=17.0)
flutterBand = 0.3
harmTol = 0.05
lowRatio = 0.6
classLabels = ["1×", "2×", "3×", "low", "other"]
minFitWindows = 3

# Colors: the first slots of a categorical palette (blue, orange, aqua) for the configurations of a group; by AoA there are up to six categories, so each one also has its own marker
surface, ink2, gridgray = "#fcfcfb", "#52514e", "#e6e5e1"
configColors = ["#2a78d6", "#eb6834", "#1baf7a"]
aoaColors = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#a0a0a0", "#6250d6", "#ff00ff"]
aoaMarkers = [:circle, :utriangle, :square, :diamond, :dtriangle, :hexagon, :star5, :pentagon]

## --- Fit functions (from SweptPazyData/S10/analysis_flutter_fit.jl) ---

# Standard deviation of X (one column per signal; samples at the times t) in consecutive bins of width dt, averaged over the columns as an rms: bin centres and values. Bins with few samples are discarded
function binned_std(t, X, dt)
    tb, A = Float64[], Float64[]
    for lo in t[1]:dt:t[end]-dt
        i, j = searchsortedfirst(t, lo), searchsortedfirst(t, lo + dt) - 1
        j - i + 1 >= 10 || continue
        push!(tb, lo + dt / 2)
        push!(A, sqrt(mean(var(@view X[i:j, c]) for c in axes(X, 2))))
    end
    return tb, A
end

# Linear trend (least squares line) removed from y, sampled at τ
function detrend(τ, y)
    τm = mean(τ)
    return y .- mean(y) .- (dot(τ .- τm, y) / sum(abs2, τ .- τm)) .* (τ .- τm)
end

# Frequencies [Hz] of the n largest peaks of the amplitude spectrum of y (sampled at dt; Hann window, zero-padded to nfft) in fMin ... fMax, at least peakSep apart, ordered by amplitude
function spectrum_peaks(y, dt, n)
    N = length(y)
    w = [0.5 - 0.5cos(2π * (k - 0.5) / N) for k in 1:N]
    nfft = nextpow(2, nfftFactor * N)
    buf = zeros(ComplexF64, nfft)
    buf[1:N] .= y .* w
    fft!(buf)
    df = 1 / (nfft * dt)
    ks = max(2, ceil(Int, fMin / df) + 1):min(nfft ÷ 2 - 1, floor(Int, fMax / df) + 1)
    S = [2abs(buf[k]) / sum(w) for k in 1:nfft÷2]
    cand = sort(filter(k -> S[k] > S[k-1] && S[k] >= S[k+1], collect(ks)); by=k -> -S[k])
    sel = Int[]
    for k in cand
        all(abs(k - q) * df >= peakSep for q in sel) && push!(sel, k)
        length(sel) == n && break
    end
    return (sel .- 1) .* df, S[sel]
end

# Matrix of the model c0 + c1 τ + Σ a_k cos(2π f_k τ) + b_k sin(2π f_k τ), columns [1, τ, cos..., sin...]
function basis(τ, f)
    K = length(f)
    B = ones(length(τ), 2 + 2K)
    B[:, 2] = τ
    for (k, fk) in enumerate(f)
        B[:, 2+k] = cos.(2π * fk .* τ)
        B[:, 2+K+k] = sin.(2π * fk .* τ)
    end
    return B
end

# Sum-of-sinusoids fit of y(τ): the linear parameters are first found for the initial frequencies f0, then all the parameters are refined (Levenberg-Marquardt) with every frequency within maxDf of f0. a cos(ωτ) + b sin(ωτ) = A cos(ωτ + φ)
function fit_sines(τ, y, f0)
    K = length(f0)
    p = basis(τ, f0) \ y
    θ = [p; f0]
    resid(θ) = y .- basis(τ, θ[2K+3:end]) * θ[1:2K+2]
    function jacobian(θ)
        f, a, b = θ[2K+3:end], θ[3:K+2], θ[K+3:2K+2]
        J = [basis(τ, f) zeros(length(τ), K)]
        for k in 1:K
            J[:, 2K+2+k] = 2π .* τ .* (-a[k] .* sin.(2π * f[k] .* τ) .+ b[k] .* cos.(2π * f[k] .* τ))
        end
        return J
    end
    cost(r) = sum(abs2, r)
    r = resid(θ)
    λ = 1e-3
    for _ in 1:50
        J = jacobian(θ)
        H, g = J' * J, J' * r
        step = (H + λ * Diagonal(diag(H))) \ g
        θn = θ + step
        θn[2K+3:end] .= clamp.(θn[2K+3:end], f0 .- maxDf, f0 .+ maxDf)
        rn = resid(θn)
        if cost(rn) < cost(r)
            done = cost(r) - cost(rn) < 1e-10 * cost(r)
            θ, r, λ = θn, rn, λ / 3
            done && break
        else
            λ *= 5
            λ > 1e8 && break
        end
    end
    f, a, b = θ[2K+3:end], θ[3:K+2], θ[K+3:2K+2]
    return (; c0=θ[1], c1=θ[2], f, A=hypot.(a, b), φ=atan.(-b, a), r)
end

wrap_angle(x) = mod(x + π, 2π) - π

# Class of a term of frequency f given the frequency f_d of the flutter term: 1, 2, 3 (harmonic n of f_d), 4 (low) or 5 (other)
function term_class(f, f_d)
    for n in 1:3
        abs(f - n * f_d) < harmTol * n * f_d && return n
    end
    return f < lowRatio * f_d ? 4 : 5
end

# Variation of the amplitude along y: (max - min) / mean of the std of ampBlocks consecutive blocks of y
function amp_change(y)
    m = length(y) ÷ ampBlocks
    A = [std(@view y[(b-1)*m+1:b*m]) for b in 1:ampBlocks]
    return (maximum(A) - minimum(A)) / mean(A)
end

# Fits of the signal y (uniform time vector t) from tOnset to tEnd, in windows of nearly constant amplitude; also returns the number of positions skipped
function fit_flutter(t, y, tOnset, tEnd)
    dt = (t[end] - t[1]) / (length(t) - 1)
    nMax, nMin = round(Int, windowS / dt), round(Int, windowMinS / dt)
    i = searchsortedfirst(t, tOnset)
    iEnd = searchsortedlast(t, tEnd)
    wins = NamedTuple[]
    skipped = 0
    while i + nMin <= iEnd
        n = min(nMax, iEnd - i + 1)
        while n >= nMin && amp_change(detrend(@view(t[i:i+n-1]), @view(y[i:i+n-1]))) > maxAmpChange
            n = floor(Int, 0.9n)
        end
        if n < nMin
            skipped += 1
            i += max(1, nMin ÷ 2)
            continue
        end
        idx = i:i+n-1
        τ = t[idx] .- mean(t[idx])
        yw = y[idx]
        yd = detrend(τ, yw)
        f0, _ = any(isnan, yw) ? (Float64[], Float64[]) : spectrum_peaks(yd, dt, nTerms)
        if length(f0) == nTerms
            fit = fit_sines(τ, yw, f0)
            push!(wins, (; i, n, t=mean(t[idx]), amp=(maximum(yd) - minimum(yd)) / 2, rms=std(yd), change=amp_change(yd),
                fit.c0, fit.c1, fit.f, fit.A, fit.φ, unexplained=sqrt(sum(abs2, fit.r) / sum(abs2, yd)), f0))
        else
            skipped += 1
        end
        i += max(1, round(Int, hopFrac * n))
    end
    return wins, skipped
end

# Flutter frequency of a test: median frequency of the largest term within flutterBand of the expected frequency fGuess, in the windows with at least half of the largest amplitude (fGuess if no window has such a term)
function flutter_frequency(wins, fGuess)
    amax = maximum(w.amp for w in wins)
    fs = Float64[]
    for w in wins
        w.amp >= amax / 2 || continue
        inband = findall(f -> abs(f - fGuess) <= flutterBand * fGuess, w.f)
        isempty(inband) || push!(fs, w.f[inband[argmax(w.A[inband])]])
    end
    return isempty(fs) ? fGuess : median(fs)
end

# Adds to each window the index d of its flutter term (largest one within flutterBand of fFlutter; 0 if there is none), the class of each term and the phase ψ of each term when the flutter term is at its maximum (NaN if d = 0)
function classify(wins, fFlutter)
    return map(wins) do w
        inband = findall(f -> abs(f - fFlutter) <= flutterBand * fFlutter, w.f)
        d = isempty(inband) ? 0 : inband[argmax(w.A[inband])]
        f_d = d == 0 ? fFlutter : w.f[d]
        ψ = d == 0 ? fill(NaN, length(w.f)) : wrap_angle.(w.φ .- w.f ./ f_d .* w.φ[d])
        (; w..., d, cls=term_class.(w.f, f_d), ψ)
    end
end

## --- Fits of the simulations ---

# Fits of all the channels of a simulation (file of S10ConstantAirspeed.jl): returns the dictionary of results, with the same keys as the files of the tests, or nothing if the oscillations never reach simAmpMin
function fit_simulation(file, group)
    println("Fitting ", basename(file))
    d = load(file)
    # Time history up to the first non-finite value, decimated to the sampling interval of the fits
    ndata = something(findfirst(i -> any(ch -> !isfinite(d[ch][i]), channels), eachindex(d["t"])), length(d["t"]) + 1) - 1
    stride = max(1, round(Int, simFitDt / (d["t"][2] - d["t"][1])))
    keep = 1:stride:ndata
    t = d["t"][keep]
    # Start of the fits: first time the amplitude of the root strains reaches simAmpMin
    tb, A = binned_std(t, hcat(d["strain_LE_root"][keep], d["strain_TE_root"][keep]), envDt)
    k = findfirst(>=(simAmpMin), A)
    if isnothing(k)
        println("the amplitude of the oscillations (max. $(round(maximum(A),digits=1)) µε) never reaches $(simAmpMin) µε, skipped")
        return nothing
    end
    tOnset, tEnd = tb[k] - envDt / 2, t[end]
    saved = Dict{String,Any}("env_t" => tb, "env" => A)
    for ch in channels
        wins, skipped = fit_flutter(t, d[ch][keep], tOnset, tEnd)
        if length(wins) < minFitWindows
            println(rpad(ch, 16), @sprintf("onset %7.2f s, end %7.2f s: only %d windows fitted (%d skipped), not saved", tOnset, tEnd, length(wins), skipped))
            continue
        end
        fFlutter = flutter_frequency(wins, flutterFreqGuess[Symbol(group)])
        wins = classify(wins, fFlutter)
        println(rpad(ch, 16), @sprintf("onset %7.2f s, end %7.2f s: %3d windows fitted, %3d skipped; f_flutter %5.1f Hz, median unexplained %.3f, amplitude %.0f ... %.0f µε",
            tOnset, tEnd, length(wins), skipped, fFlutter, median(w.unexplained for w in wins), extrema(w.amp for w in wins)...))
        # one row per window; the terms (columns) are in the order of the initial spectral peaks (largest first)
        col(f) = permutedims(reduce(hcat, [f(w) for w in wins]))
        for (name, f) in pairs((; t=w -> w.t, n_samples=w -> w.n, amp_total=w -> w.amp, rms=w -> w.rms, amp_change=w -> w.change, unexplained=w -> w.unexplained, c0=w -> w.c0, c1=w -> w.c1, flutter_term=w -> w.d))
            saved[string(ch, "_", name)] = [f(w) for w in wins]
        end
        for (name, f) in pairs((; f=w -> w.f, f_seed=w -> w.f0, A=w -> w.A, phase=w -> w.φ, phase_flutter=w -> w.ψ, class=w -> w.cls))
            saved[string(ch, "_", name)] = col(f)
        end
        saved[string(ch, "_f_flutter")] = fFlutter
    end
    merge!(saved, Dict("t_onset" => tOnset, "t_end" => tEnd, "n_terms" => nTerms), Dict(key => d[key] for key in ("tipMassConfig", "fps", "aoa", "Unom")))
    return saved
end

## --- Read the tests and the simulations ---
# Entries: kind (:test or :sim), name, group (LE or TE), configuration, AoA [deg] and dictionary of the fits
entries = NamedTuple[]

testFiles = sort(filter(f -> endswith(f, ".jld2"), readdir(refDir)))
isempty(onlyTests) || filter!(f -> any(s -> occursin(s, f), onlyTests), testFiles)
for f in testFiles
    d = load(joinpath(refDir, f))
    m = match(r"\b(LE|TE)\b", d["tip_weight_config"])
    isnothing(m) && error("tip weight configuration \"$(d["tip_weight_config"])\" is not at the LE or TE")
    push!(entries, (; kind=:test, name="ID $(d["id"])", group=m[1], config=d["tip_weight_config"], aoa=d["aoa"], d))
end

simFiles = isdir(simDir) ? sort(filter(f -> endswith(f, ".jld2"), readdir(simDir))) : String[]
isempty(onlySims) || filter!(f -> any(s -> occursin(s, f), onlySims), simFiles)
isempty(simFiles) && @warn "no simulations found in $simDir (run S10ConstantAirspeed.jl first): only the tests are plotted"
mkpath(fitDir)
for f in simFiles
    fitFile = joinpath(fitDir, f)
    meta = load(joinpath(simDir, f), "tipMassConfig", "fps", "aoa", "Unom")
    group = meta[1]
    if !refit && isfile(fitFile) && mtime(fitFile) > mtime(joinpath(simDir, f))
        d = load(fitFile)
    else
        d = fit_simulation(joinpath(simDir, f), group)
        isnothing(d) && continue
        jldsave(fitFile; (Symbol(k) => v for (k, v) in d)...)
    end
    config = get(configNames, (Symbol(meta[1]), Symbol(meta[2])), "$(meta[1]), FPS $(meta[2])")
    push!(entries, (; kind=:sim, name="$(replace(f, ".jld2" => ""))", group, config, aoa=meta[3], d))
end
isempty(entries) && error("no tests or simulations to plot")

## --- Plots ---
saveFigs && mkpath(figDir)
tests = filter(e -> e.kind == :test, entries)
sims = filter(e -> e.kind == :sim, entries)

# Rows of the figures: name of the quantity in the fits (A amplitude, f frequency) and its label
quantities = [("A", "Amplitude of the term [\$\\mu\\varepsilon\$]"), ("f", "Frequency of the term [Hz]")]

# Scatter of the terms of class c (quantity name) of a channel in a panel: one color and marker per category (key), the tests as filled markers and the simulations as crosses of size ms + 1
function scatter_panel!(p, sel, ch, name, c, cats, key, keylabel, colors, markers, ms)
    for (k, cat) in enumerate(cats), kind in (:test, :sim)
        xs, ys = Float64[], Float64[]
        for e in filter(e -> e.kind == kind && key(e) == cat, sel)
            amp, cls, val = e.d[ch * "_amp_total"], e.d[ch * "_class"], e.d[ch * "_" * name]
            for w in eachindex(amp), j in axes(cls, 2)
                cls[w, j] == c || continue
                push!(xs, amp[w])
                push!(ys, val[w, j])
            end
        end
        if isempty(xs)
            kind == :sim && continue
            xs, ys = [NaN], [NaN]  # keeps the entry of the test in the legend
        end
        if kind == :test
            scatter!(p, xs, ys; label=keylabel(cat), color=colors[k], marker=markers[k], markersize=ms, markerstrokecolor=surface, markerstrokewidth=0)
        else
            scatter!(p, xs, ys; label=keylabel(cat) * " (sim)", color=colors[k], marker=:x, markersize=ms + 1, markerstrokecolor=colors[k], markerstrokewidth=1.5)
        end
    end
    return p
end

# Splits of the entries of a group: file prefix, category (key) of each entry, its label and the colors and markers of the categories
splits = [("all", e -> e.config, identity, configColors, fill(:circle, length(configColors))), ("aoa", e -> e.aoa, a -> "AoA $(round(a,digits=1))°", aoaColors, aoaMarkers)]
for (prefix, key, keylabel, colors, markers) in splits, group in ["LE", "TE"], ch in channels
    sel = filter(e -> e.group == group && haskey(e.d, ch * "_A"), entries)
    isempty(sel) && continue
    cats = sort(unique(key.(sel)))
    length(cats) <= length(colors) || error("$group has $(length(cats)) categories, more than the colors available")
    kw = (; titlefontsize=10, legendfontsize=7, guidefontsize=9, tickfontsize=8, background_color=surface, foreground_color=ink2, gridcolor=gridgray, gridalpha=1.0, gridlinewidth=1, minorgrid=false, foreground_color_legend=nothing, background_color_legend=surface, left_margin=12mm, bottom_margin=9mm, xscale=logAxes ? :log10 : :identity, yscale=logAxes ? :log10 : :identity)
    panels = []
    for (row, (name, ylabel)) in enumerate(quantities), (c, label) in enumerate(classLabels)
        p = plot(; title=row == 1 ? label : "", xlabel=row == 2 ? "Total amplitude of the oscillations [\$\\mu\\varepsilon\$]" : "", ylabel=c == 1 ? ylabel : "", legend=(row == 1 && c == 1) ? :topleft : false, kw...)
        scatter_panel!(p, sel, ch, name, c, cats, key, keylabel, colors, markers, 3)
        push!(panels, p)
    end
    ids = join(unique(e.name for e in sel if e.kind == :test), ", ")
    nSims = count(e -> e.kind == :sim, sel)
    fig = plot(panels...; layout=(2, length(classLabels)), size=(2000, 800), plot_title="$ch, tip weight at the $group (tests: $ids; $nSims simulations)", plot_titlefontsize=12)
    saveFigs && savefig(fig, joinpath(figDir, "$(prefix)_$(group)_$ch.pdf"))
    showFigs && display(fig)
    println(rpad("$prefix $group $ch", 30), count(e -> e.kind == :test, sel), " tests, ", nSims, " simulations; windows: ", join(["$(keylabel(cat)) $(sum(length(e.d[ch*"_amp_total"]) for e in sel if key(e) == cat && e.kind == :test; init=0))/$(sum(length(e.d[ch*"_amp_total"]) for e in sel if key(e) == cat && e.kind == :sim; init=0)) (tests/sims)" for cat in cats], ", "))
end
saveFigs && println("Figures saved to ", figDir)

## --- Panels of panelChannel as separate figures ---
# Each panel of the figures of panelChannel (both splits and groups) is also saved and displayed as its own figure, with the fonts and size of the other scripts of dev/Pazy
if isempty(panelChannel)
    println("No panels plotted")
else
    panelChannel in channels || error("panelChannel \"$panelChannel\" is not one of the channels")
    ch = panelChannel
    gr()
    panelDir = joinpath(figDir, "panels")
    saveFigs && mkpath(panelDir)
    for (prefix, key, keylabel, colors, markers) in splits, group in panelGroups
        sel = filter(e -> e.group == group && haskey(e.d, ch * "_A"), entries)
        isempty(sel) && continue
        cats = sort(unique(key.(sel)))
        nTests, nSims = count(e -> e.kind == :test, sel), count(e -> e.kind == :sim, sel)
        for (name, ylabel) in filter(q -> q[1] in panelQuantities, quantities), (c, label) in enumerate(classLabels)
            fileLabel = replace(label, "×" => "x")
            stem = "$(prefix)_$(group)_$(name)_$(fileLabel)"
            p = plot(; title="$ch, tip weight at the $group, $label term ($nTests tests, $nSims simulations)", xlabel="Total amplitude of the oscillations [\$\\mu\\varepsilon\$]", ylabel=ylabel, legend=:best, size=(800, 600), tickfont=font(ts), guidefont=font(fs), legendfontsize=lfs, xscale=logAxes ? :log10 : :identity, yscale=logAxes ? :log10 : :identity, xlims=get(panelXlims, stem, :auto), ylims=get(panelYlims, stem, :auto))
            scatter_panel!(p, sel, ch, name, c, cats, key, keylabel, colors, markers, 5)
            saveFigs && savefig(p, joinpath(panelDir, "$(prefix)_$(group)_$(ch)_$(name)_$(fileLabel).pdf"))
            showFigs && display(p)
        end
    end
    saveFigs && println("Panels of $ch saved to ", panelDir)
end

println("Finished S10FlutterFitComparison.jl")