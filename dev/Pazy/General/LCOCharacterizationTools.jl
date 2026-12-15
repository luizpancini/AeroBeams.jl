# Tools for the characterization of limit cycle oscillations (LCOs) with methods of nonlinear dynamics, shared by the scripts of simulated and experimental responses (e.g. dev/Pazy/S10/S10LCOCharacterization.jl and dev/Pazy/S10/S10LCOCharacterizationExperiment.jl): identification of the spectral lines as combinations of base frequencies, envelopes and phases of the harmonic groups (Hilbert transform), slow (modulation) dynamics, Poincaré section, return map, 0-1 test for chaos, autocorrelation, bicoherence and growth of the modulation (secondary Hopf bifurcation of the LCO). The signals are given as a vector of named tuples (name, short, x), sampled at the uniform time vector t
using AeroBeams, Random, Printf
import FFTW

## --- Basic tools ---
mean_(x) = sum(x)/length(x)
center(x) = x .- mean_(x)
cor_(x,y) = (xc = center(x); yc = center(y); sum(xc.*yc)/sqrt(sum(abs2,xc)*sum(abs2,yc)))
median_(x) = (s = sort(x); n = length(s); isodd(n) ? s[(n+1)÷2] : (s[n÷2]+s[n÷2+1])/2)
quantile_(x, p) = (s = sort(filter(!isnan, x)); s[clamp(round(Int, p*length(s)), 1, length(s))])
hann(n) = [0.5 - 0.5*cos(2π*k/(n-1)) for k in 0:n-1]
wrap(φ) = mod(φ+π, 2π) - π
function unwrap_phase(φ)
    out = copy(φ)
    for k in 2:length(φ)
        out[k] = out[k-1] + wrap(φ[k] - φ[k-1])
    end
    return out
end

# Writes a line to the standard output and to the summary buffer io
logln(io, s...) = (println(s...); println(io, s...))

# Modal assurance criterion between two (complex) vectors
mac(a,b) = abs2(dot(a,b)) / (real(dot(a,a))*real(dot(b,b)))

# One-sided PSD of the whole signal with a Hann window [unit²/Hz]
function psd_hann(x, fs)
    w = hann(length(x))
    X = FFTW.rfft(w .* center(x))
    P = abs2.(X) / (fs*sum(abs2,w))
    P[2:end-1] .*= 2
    return collect(0:length(X)-1) * fs/length(x), P
end

# Spectral lines: local maxima within ±halfWidth [Hz] above the level dBbelowMax under the maximum, with the frequency and level refined by parabolic interpolation of the spectrum in dB
function find_lines(f, P; fmin=0.5, fmax=150, halfWidth=0.4, dBbelowMax=70)
    df = f[2]-f[1]
    m = max(1, round(Int, halfWidth/df))
    PdB = 10*log10.(P .+ eps())
    sel = findall(fmin .<= f .<= fmax)
    top = maximum(PdB[sel])
    lines = NamedTuple{(:f,:dB),Tuple{Float64,Float64}}[]
    for k in sel
        (k-m < 1 || k+m > length(P) || PdB[k] < top-dBbelowMax || PdB[k] < maximum(PdB[k-m:k+m])) && continue
        a, b, c = PdB[k-1], PdB[k], PdB[k+1]
        δ = 0.5*(a-c)/(a-2b+c)
        push!(lines, (f=f[k]+δ*df, dB=b-0.25*(a-c)*δ-top))
    end
    return lines
end

# Lowest-order combination m*f1 + n*f2 (m ≥ 0) within the tolerance of the frequency f, or nothing (only harmonics of f1 if f2 is NaN)
function combination(f, f1, f2; tol, mmax=6, nmax=20)
    best = nothing
    for m in 0:mmax, n in (isnan(f2) ? (0:0) : (-nmax:nmax))
        (m == 0 && n <= 0) && continue
        r = f - (m*f1 + (n == 0 ? 0.0 : n*f2))
        abs(r) > tol && continue
        order = m + abs(n)
        if isnothing(best) || order < best.order || (order == best.order && abs(r) < abs(best.r))
            best = (m=m, n=n, order=order, r=r)
        end
    end
    return best
end

# Label of a combination of the base frequencies (e.g. "2f1-f2")
combination_label(c) = isnothing(c) ? "?" : string(c.m == 0 ? "" : string(c.m == 1 ? "" : c.m, "f1"), c.n == 0 ? "" : string(c.m == 0 ? "" : (c.n > 0 ? "+" : "-"), abs(c.n) == 1 ? "" : abs(c.n), "f2"))

# Least-squares refinement of the base frequencies (f1,f2) from the lines identified as their combinations
function refine_base_frequencies(lines, f1, f2; tol, nmax=20, iterations=2)
    for _ in 1:iterations
        comb = [combination(l.f, f1, f2; tol=tol, nmax=nmax) for l in lines]
        ok = findall(!isnothing, comb)
        f1, f2 = hcat([comb[i].m for i in ok], [comb[i].n for i in ok]) \ [lines[i].f for i in ok]
    end
    return f1, f2
end

# Best rational approximation p/q (q ≤ qmax) of x
function rational_approximation(x; qmax=6)
    best = (p=0, q=1, err=Inf)
    for q in 1:qmax
        p = round(Int, x*q)
        err = abs(x - p/q)
        err < best.err - 1e-12 && (best = (p=p, q=q, err=err))
    end
    return best
end

# Zero-phase FFT filters: analytic signal of the band [flo,fhi] (cosine tapers of width `taper` [Hz] centered at the edges) and low-pass at fc
function band_weight(f, flo, fhi, taper)
    f < flo - taper/2 || f > fhi + taper/2 ? 0.0 :
    f < flo + taper/2 ? 0.5*(1 - cos(π*(f-flo+taper/2)/taper)) :
    f > fhi - taper/2 ? 0.5*(1 + cos(π*(f-fhi+taper/2)/taper)) : 1.0
end
function band_analytic(x, fs, flo, fhi; taper=1.0)
    f = FFTW.fftfreq(length(x), fs)
    H = [fk > 0 ? 2*band_weight(fk, flo, fhi, taper) : 0.0 for fk in f]
    return FFTW.ifft(H .* FFTW.fft(center(x)))
end
function lowpass(x, fs, fc; taper=1.0)
    f = abs.(FFTW.fftfreq(length(x), fs))
    H = [band_weight(fk, -Inf, fc, taper) for fk in f]
    return real.(FFTW.ifft(H .* FFTW.fft(center(x)))) .+ mean_(x)
end

# Band-limited resampling of the uniformly sampled signal x to n samples (zero-padding or truncation of its spectrum)
function resample_fft(x, n)
    X = FFTW.rfft(center(x))
    Y = zeros(ComplexF64, n÷2+1)
    k = min(length(X), length(Y))
    Y[1:k] .= X[1:k]
    return FFTW.irfft(Y, n) * n/length(x) .+ mean_(x)
end

# Fourier coefficient at frequency f of the columns of the centered matrix (or vector) Xc, with a Hann window (operational deflection shape for a field)
fourier_coefficient(Xc, tt, f) = transpose(Xc) * (hann(length(tt)) .* cis.(-2π*f .* (tt .- tt[1]))) * 2/sum(hann(length(tt)))

# Normalized (unbiased) autocorrelation function for lags 0:nlag
function autocorrelation(x, nlag)
    n = length(x)
    X = FFTW.fft(vcat(center(x), zeros(n)))
    r = real.(FFTW.ifft(abs2.(X)))[1:nlag+1] ./ (n .- (0:nlag))
    return r / r[1]
end

# Auto-bicoherence b²(fa,fb) (fmin ≤ fb ≤ fa ≤ fmax), averaged over Hann-windowed segments of nseg samples with step hop, masked (NaN) where the power of any of the three components is below minPowerdB of the maximum
function bicoherence(x, fs; nseg=2048, hop=512, fmin=1, fmax=100, minPowerdB=-70)
    w = hann(nseg)
    starts = 1:hop:length(x)-nseg+1
    kmax = floor(Int, fmax*nseg/fs) + 1
    nb = nseg ÷ 2 + 1
    B = zeros(ComplexF64, kmax, kmax); N1 = zeros(kmax, kmax); N2 = zeros(kmax, kmax); Pw = zeros(nb)
    for s in starts
        X = FFTW.rfft(w .* center(x[s:s+nseg-1]))
        Pw .+= abs2.(X)
        for k in 1:kmax, l in 1:k
            kl = k + l - 1
            kl > nb && continue
            xx = X[k]*X[l]
            B[k,l] += xx*conj(X[kl]); N1[k,l] += abs2(xx); N2[k,l] += abs2(X[kl])
        end
    end
    PdB = 10*log10.(Pw/maximum(Pw[2:end]) .+ eps())
    b2 = fill(NaN, kmax, kmax)
    kmin = ceil(Int, fmin*nseg/fs) + 1
    for k in kmin:kmax, l in kmin:k
        kl = k + l - 1
        (kl > nb || min(PdB[k], PdB[l], PdB[kl]) < minPowerdB) && continue
        b2[k,l] = abs2(B[k,l]) / (N1[k,l]*N2[k,l])
    end
    return collect(0:kmax-1)*fs/nseg, b2, length(starts)
end

# 0-1 test for chaos (Gottwald & Melbourne, 2009, correlation method): K ≈ 0 for regular (periodic or quasi-periodic) and K ≈ 1 for chaotic dynamics
function test01(x; nc=100, rng=Xoshiro(0))
    N = length(x)
    ncut = N ÷ 10
    m = mean_(x)
    Ks = Float64[]
    for c in π/5 .+ 3π/5 .* rand(rng, nc)
        p = cumsum(x .* cos.((1:N) .* c))
        q = cumsum(x .* sin.((1:N) .* c))
        M = [sum((p[j+n]-p[j])^2 + (q[j+n]-q[j])^2 for j in 1:N-ncut)/(N-ncut) for n in 1:ncut]
        D = M .- m^2 .* (1 .- cos.((1:ncut) .* c)) ./ (1 - cos(c))
        push!(Ks, cor_(collect(1.0:ncut), D))
    end
    return median_(Ks)
end

# Phase-locking value |mean(exp(iψ))| (1: constant ψ, 0: uniformly drifting ψ) and maximum deviation of ψ from its circular mean
plv(ψ) = abs(mean_(cis.(ψ)))
maxdev(ψ) = maximum(abs.(wrap.(ψ .- angle(mean_(cis.(ψ))))))

## --- Characterization ---
"""
    characterize_LCO(t, signals; tStart, tEnd, iRef, iOOP, iIP, io, slowMode, verbose) -> NamedTuple

Characterizes the LCO in the signals (named tuples (name, short, x) sampled at the uniform times t) over the window [tStart,tEnd]: spectral lines of the combined spectrum (sum of the spectra normalized by their maxima) and their identification as combinations m*f1 + n*f2 of the frequency f1 of the LCO (strongest line between 10 and 50 Hz) and the frequency f2 of the modulation (strongest line below 0.45 f1, if any); harmonic groups m = 1, 2 (bands around m*f1) and slow component (below f1/2) of the signals, with the phase of the first group of the reference signal `iRef` as phase of the LCO; slow (modulation) dynamics at f2; Poincaré section at the phase of the LCO (coordinates: the signal `iOOP` and its rate, and the signals `iRef` and `iIP`); return map of the maxima of `iOOP`; 0-1 test for chaos; autocorrelation; bicoherence of `iRef` and `iIP`; and growth of the modulation over the whole record. `slowMode` = (f=damped frequency [Hz], ζ=damping ratio) of a mode compared with the slow dynamics (e.g. OOP1). The lines are those above `dBbelowMax` under the maximum of the combined spectrum, and the combinations have |n| ≤ `nmax` (for measured signals, with a noise floor, these limits should be lower). The results are written to the buffer io (and to the standard output, if `verbose`)
"""
function characterize_LCO(t, signals; tStart, tEnd=t[end], iRef, iOOP, iIP, io, slowMode=nothing, verbose=true, dBbelowMax=70, nmax=20)

    logln(io, s...) = verbose ? (println(s...); println(io, s...)) : println(io, s...)
    fs = 1/(t[2]-t[1])
    iA = findall(tStart .<= t .<= tEnd)
    tA = t[iA]

    # Spectral lines of the combined spectrum
    psds = [psd_hann(s.x[iA], fs) for s in signals]
    fPSD = psds[1][1]
    df = fPSD[2]-fPSD[1]
    lines = find_lines(fPSD, sum(P/maximum(P[2:end]) for (_,P) in psds); dBbelowMax=dBbelowMax)
    tolLine = 3df

    # Base frequencies, phase locking (f1/f2 equal to a low-order rational p/q, q ≤ 6, within a third of the frequency resolution: periodic response, with fundamental frequency f2/q = f1/p) and least-squares refinement otherwise
    f1 = lines[argmax([10 < l.f < 50 ? l.dB : -Inf for l in lines])].f
    slowLines = findall(l -> l.f < 0.45*f1, lines)
    hasModulation = !isempty(slowLines)
    f2 = hasModulation ? lines[slowLines[argmax([lines[i].dB for i in slowLines])]].f : NaN
    if hasModulation
        ratio = rational_approximation(f1/f2)
        locked = abs(f1 - ratio.p/ratio.q*f2) <= df/3
        locked || ((f1, f2) = refine_base_frequencies(lines, f1, f2; tol=tolLine, nmax=nmax))
        logln(io, @sprintf("Base frequencies: f1 = %.3f Hz, f2 = %.3f Hz, f1/f2 = %.4f (closest p/q with q ≤ 6: %d/%d, |f1 - p/q f2| = %.4f Hz, frequency resolution = %.4f Hz)", f1, f2, f1/f2, ratio.p, ratio.q, abs(f1 - ratio.p/ratio.q*f2), df))
        logln(io, locked ? @sprintf("f1/f2 is a low-order rational within the resolution: periodic (phase-locked) response with fundamental f2/%d = f1/%d = %.3f Hz", ratio.q, ratio.p, f2/ratio.q) :
                           "f1/f2 is not a low-order rational: the lines are combinations of two incommensurate frequencies (2-torus)")
    else
        locked = true
        logln(io, @sprintf("No spectral line below f1/2: periodic LCO with fundamental f1 = %.3f Hz", f1))
    end
    combs = [combination(l.f, f1, f2; tol=tolLine, nmax=nmax) for l in lines]
    fMod = hasModulation ? f2 : f1/8
    logln(io, "Spectral lines (combined spectrum, level relative to the maximum, combination m*f1 + n*f2, residual): $(length(lines)) lines, $(count(isnothing, combs)) not explained by the combinations")
    for (l,c) in zip(lines,combs)
        logln(io, @sprintf("  %8.3f Hz  %6.1f dB  %s", l.f, l.dB, isnothing(c) ? "unexplained" : @sprintf("%-9s m = %d, n = %+d, residual = %+.3f Hz", combination_label(c), c.m, c.n, c.r)))
    end

    # Harmonic groups (bands around m*f1), their envelopes and phases (Hilbert transform), and slow components (below f1/2). The phase of the LCO, φ1, is that of the first group of the reference signal, and ψ = φ2 - 2φ1 is the relative phase of the second group of each signal (bounded oscillation: 2:1 phase-locked modulated motion; drift: no locking)
    group(x, m) = band_analytic(x, fs, max(m-0.5,0.05)*f1, (m+0.5)*f1)
    z1 = [group(s.x[iA], 1) for s in signals]
    z2 = [group(s.x[iA], 2) for s in signals]
    slow = [lowpass(s.x[iA], fs, 0.5*f1) for s in signals]
    φ1 = unwrap_phase(angle.(z1[iRef]))
    fInst1 = vcat(diff(φ1)*fs/(2π), NaN)
    ψ = [wrap.(unwrap_phase(angle.(z2[i])) .- 2φ1) for i in eachindex(signals)]
    edge = round(Int, 0.5*fs)
    inner = edge+1:length(tA)-edge
    logln(io, "Harmonic groups (inner analysis window): mean envelope of the 1st and 2nd groups, modulation depth (std/mean), correlation of the envelopes, and locking of the phase of the 2nd group to twice that of the 1st group of $(signals[iRef].short) (ψ = φ2 - 2φ1)")
    for (i,s) in enumerate(signals)
        A1, A2 = abs.(z1[i][inner]), abs.(z2[i][inner])
        logln(io, @sprintf("  %-9s A1 = %.4g (%.1f%%), A2 = %.4g (%.1f%%), A2/A1 = %.3f, corr(A1,A2) = %+.2f, ψ: PLV = %.3f, max. deviation = %.0f deg", s.short, mean_(A1), 100*sqrt(mean_(center(A1).^2))/mean_(A1), mean_(A2), 100*sqrt(mean_(center(A2).^2))/mean_(A2), mean_(A2)/mean_(A1), cor_(A1,A2), plv(ψ[i][inner]), rad2deg(maxdev(ψ[i][inner]))))
    end
    logln(io, @sprintf("Instantaneous frequency of the 1st group of %s: mean = %.3f Hz, 1%%-99%% range = [%.3f, %.3f] Hz", signals[iRef].short, mean_(fInst1[inner]), quantile_(fInst1[inner], 0.01), quantile_(fInst1[inner], 0.99)))

    # Slow (modulation) dynamics: Fourier coefficients at f2 of the slow variables (envelopes, slow component of iOOP, instantaneous frequency and relative phase of the 2nd group of iIP), as amplitude (relative to the mean for the envelopes) and phase relative to the envelope of the 1st group of the reference signal
    slowVariables = [
        (name="A1 of $(signals[iRef].short)", x=abs.(z1[iRef]), relative=true),
        (name="A1 of $(signals[iIP].short)", x=abs.(z1[iIP]), relative=true),
        (name="A2 of $(signals[iRef].short)", x=abs.(z2[iRef]), relative=true),
        (name="A2 of $(signals[iIP].short)", x=abs.(z2[iIP]), relative=true),
        (name="slow $(signals[iOOP].short)", x=slow[iOOP], relative=false),
        (name="inst. freq. of LCO [Hz]", x=fInst1, relative=false),
        (name="ψ of $(signals[iIP].short) [deg]", x=rad2deg.(unwrap_phase(ψ[iIP])), relative=false),
    ]
    slowCoefficients = Dict{String,ComplexF64}()
    if hasModulation
        logln(io, @sprintf("Slow dynamics at f2 = %.3f Hz (amplitude of the oscillation, relative to the mean for the envelopes; phase relative to A1 of %s):", f2, signals[iRef].short))
        cRef = fourier_coefficient(center(abs.(z1[iRef][inner])), tA[inner], f2)
        for v in slowVariables
            c = fourier_coefficient(center(v.x[inner]), tA[inner], f2)
            slowCoefficients[v.name] = c
            logln(io, @sprintf("  %-34s amplitude = %.4g%s, phase = %+6.1f deg", v.name, abs(c)/(v.relative ? mean_(v.x[inner]) : 1), v.relative ? " (relative)" : "", rad2deg(angle(c/cRef))))
        end
        if !isnothing(slowMode)
            fn = slowMode.f/sqrt(1-slowMode.ζ^2)
            r = f2/fn
            logln(io, @sprintf("Mode compared with the slow dynamics: fn = %.3f Hz (undamped), ζ = %.3f. At f2: f2/fn = %.3f; a linear oscillator with these properties, forced at f2, lags the force by %.1f deg; for it to oscillate freely at f2, the coupling with the LCO must change its stiffness by %+.1f%% and cancel its damping", fn, slowMode.ζ, r, rad2deg(atan(2slowMode.ζ*r, 1-r^2)), 100*(r^2-1)))
        end
    end

    # Poincaré section: instants at which φ1 crosses multiples of 2π, and the signals at those instants (linear interpolation)
    nCycles = floor.(Int, φ1/(2π))
    iCross = findall(diff(nCycles) .> 0)
    iCross = iCross[edge .< iCross .< length(tA)-edge]
    wCross = [(2π*nCycles[i+1] - φ1[i])/(φ1[i+1]-φ1[i]) for i in iCross]
    section(x) = [(1-w)*x[i] + w*x[i+1] for (i,w) in zip(iCross,wCross)]
    rate(x) = vcat(diff(x)*fs, NaN)
    secOOP = section(signals[iOOP].x[iA])
    secOOPrate = section(rate(signals[iOOP].x[iA]))
    secRef = section(signals[iRef].x[iA])
    secIP = section(signals[iIP].x[iA])
    tSec = section(tA)
    maxOOP = [maximum(signals[iOOP].x[iA][iCross[k]:iCross[k+1]]) for k in 1:length(iCross)-1]
    K01 = test01(secOOP)
    logln(io, @sprintf("Poincaré section: %d points; 0-1 test for chaos (%s on the section): K = %.3f", length(secOOP), signals[iOOP].short, K01))

    # Autocorrelation functions
    nlag = round(Int, min(5, (tA[end]-tA[1])/3)*fs)
    lags = (0:nlag)/fs
    acfSignals = unique([iOOP, iRef, iIP])
    acfs = [autocorrelation(signals[i].x[iA], nlag) for i in acfSignals]
    acfEnv = [abs.(band_analytic(r, fs, 0.5*f1, 1.5*f1)) for r in acfs]
    for (j,i) in enumerate(acfSignals)
        logln(io, @sprintf("ACF of %s: maximum over the second half of the lags (%.1f-%.1f s) = %.3f", signals[i].short, lags[end]/2, lags[end], maximum(acfs[j][lags .>= lags[end]/2])))
    end

    # Bicoherence of the reference signal and of iIP, at the main pairs of lines
    bicSignals = unique([iRef, iIP])
    bic = [bicoherence(signals[i].x[iA], fs) for i in bicSignals]
    logln(io, "Bicoherence (segments: $(bic[1][3])), at the main pairs of lines:")
    for (j,i) in enumerate(bicSignals), (fa,fb,name) in ((f1,f1,"(f1,f1)"), (f1,f2,"(f1,f2)"), (2f1,f2,"(2f1,f2)"), (f2,f2,"(f2,f2)"), (2f1,f1,"(2f1,f1)"))
        isnan(fa + fb) && continue
        fb_, b2 = bic[j][1], bic[j][2]
        k = argmin(abs.(fb_ .- max(fa,fb))); l = argmin(abs.(fb_ .- min(fa,fb)))
        win = [b2[kk,ll] for kk in max(k-1,1):min(k+1,size(b2,1)), ll in max(l-1,1):min(l+1,size(b2,2)) if ll <= kk && !isnan(b2[kk,ll])]
        logln(io, @sprintf("  %-9s %-9s b² = %s", signals[i].short, name, isempty(win) ? "masked" : @sprintf("%.3f", maximum(win))))
    end

    # Onset of the modulation (secondary Hopf/Neimark-Sacker bifurcation of the LCO): exponential growth of the band of f2 of iOOP over the whole record after the saturation of the LCO, its frequency during the growth, and the corresponding Floquet multipliers of the LCO. The instantaneous frequency of the band (over sliding windows of 0.5 s) shows the dependence of the frequency of the modulation on its amplitude
    envAll1 = abs.(band_analytic(signals[iRef].x, fs, 0.5*f1, 1.5*f1))
    tSat = t[findfirst(envAll1 .>= 0.9*mean_(envAll1[iA]))]
    zf2 = hasModulation ? band_analytic(signals[iOOP].x, fs, max(f2-1.5,0.3), f2+1.5) : fill(complex(NaN), length(t))
    envf2 = abs.(zf2)
    phf2 = unwrap_phase(angle.(zf2))
    hw = round(Int, 0.25*fs)
    fInstf2 = [hw < k <= length(t)-hw ? (phf2[k+hw]-phf2[k-hw])/(2π*2hw/fs) : NaN for k in eachindex(t)]
    iEnd = findfirst((t .> tSat) .& (envf2 .>= 0.3*mean_(envf2[iA])))
    iFit = findall((t .>= tSat + 0.5) .& (t .<= (isnothing(iEnd) ? tSat+0.5 : t[iEnd])))
    if hasModulation && length(iFit) > fs
        cFit = hcat(ones(length(iFit)), t[iFit]) \ log.(envf2[iFit])
        σ2 = cFit[2]
        fOnset = (phf2[iFit[end]] - phf2[iFit[1]]) / (2π*(t[iFit[end]]-t[iFit[1]]))
        logln(io, @sprintf("LCO saturates at t ≈ %.2f s; the f2 band of %s grows from %.2f to %.2f s at σ = %.3f 1/s, with frequency %.3f Hz (%.3f Hz once saturated): Floquet multipliers of the LCO |μ| = %.4f, arg μ = ±%.1f deg (2π f/f1)", tSat, signals[iOOP].short, t[iFit[1]], t[iFit[end]], σ2, fOnset, f2, exp(σ2/f1), 360*fOnset/f1))
    else
        σ2, fOnset, cFit = NaN, NaN, [NaN, NaN]
        logln(io, @sprintf("LCO saturates at t ≈ %.2f s; %s", tSat, hasModulation ? "no exponential growth interval of the f2 band was found" : "the LCO remains periodic (no modulation)"))
    end

    return (; fs, iA, tA, psds, lines, combs, f1, f2, hasModulation, locked, fMod, tolLine, nmax, z1, z2, slow, φ1, fInst1, ψ, edge, inner, slowCoefficients, secOOP, secOOPrate, secRef, secIP, tSec, maxOOP, K01, lags, acfSignals, acfs, acfEnv, bicSignals, bic, envAll1, envf2, fInstf2, tSat, iFit, cFit, σ2, fOnset, iRef, iOOP, iIP)
end

## --- Plots ---
"""
    plot_LCO_characterization(r, t, signals; figName, modeFreqs, title)

Plots the results r of `characterize_LCO` for the signals sampled at times t, and saves the figures with the names given by figName(suffix). `modeFreqs` are frequencies marked in the PSDs (e.g. those of the aeroelastic modes), and `slowModeFreq` that of a mode compared with the frequency of the modulation
"""
function plot_LCO_characterization(r, t, signals; figName, modeFreqs=Float64[], slowModeFreq=nothing, title="")

    ts, fs_, lfs, lw = 10, 12, 8, 1.5
    gr()
    f1, f2, tA, inner, iRef, iOOP, iIP = r.f1, r.f2, r.tA, r.inner, r.iRef, r.iOOP, r.iIP
    sh(i) = signals[i].short

    # Time histories over the whole record and a zoom of the analysis window
    plt_time = plot(layout=(2,1), size=(800,600), plot_title=title, plot_titlefontsize=10)
    plot!(plt_time[1], t, signals[iOOP].x, lw=1, c=:black, label=false, xlabel="Time [s]", ylabel=signals[iOOP].name, xlims=extrema(t), tickfont=font(ts), guidefont=font(fs_))
    iZoom = findall(tA[1] .<= t .<= tA[1] + 6/r.fMod)
    plot!(plt_time[2], t[iZoom], signals[iOOP].x[iZoom], lw=lw, c=:black, label=sh(iOOP), xlabel="Time [s]", ylabel=signals[iOOP].name, tickfont=font(ts), guidefont=font(fs_), legend=:topleft, legendfontsize=lfs)
    plot!(twinx(plt_time[2]), t[iZoom], signals[iRef].x[iZoom], lw=lw, c=:red, label=sh(iRef), ylabel=signals[iRef].name, legend=:topright, legendfontsize=lfs)
    savefig(plt_time, figName("time"))

    # PSDs of the signals, with the lines of the low-order combinations of f1 and f2 (dashed: green, m = 0; blue, m = 1; red, m = 2; orange, m = 3) and the given mode frequencies (triangles)
    nRows = ceil(Int, length(signals)/2)
    plt_psd = plot(layout=(nRows,2), size=(1000,260*nRows), plot_title=title, plot_titlefontsize=10)
    for (i,s) in enumerate(signals)
        f,P = r.psds[i]
        mask = 0 .< f .<= 130
        PdB = 10*log10.(P[mask] .+ eps())
        top = maximum(PdB)
        plot!(plt_psd[i], f[mask], PdB, lw=1, c=:black, label=false, title=s.name, titlefontsize=10, xlabel=i > length(signals)-2 ? "Frequency [Hz]" : "", ylabel="PSD [dB]", xlims=[0,130], ylims=[top-110, top+5], tickfont=font(ts))
        for (l,c) in zip(r.lines,r.combs)
            (isnothing(c) || c.order > 3) && continue
            plot!(plt_psd[i], [l.f, l.f], [top-110, top+5], c=(:green,:blue,:red,:orange)[min(c.m,3)+1], lw=0.5, ls=:dash, alpha=0.6, label=false)
        end
        for fm in modeFreqs
            fm <= 130 && scatter!(plt_psd[i], [fm], [top+2], marker=:dtriangle, ms=4, c=:magenta, msw=0, label=false)
        end
    end
    savefig(plt_psd, figName("PSD"))

    # Envelopes of the harmonic groups, slow component, instantaneous frequency and relative phase, over a few periods of the modulation
    iEnv = findall(tA[inner[1]] .<= tA .<= tA[inner[1]] + 8/r.fMod)
    tE = tA[iEnv]
    plt_env = plot(layout=(4,1), size=(800,900), xlims=extrema(tE), left_margin=5mm, plot_title=title, plot_titlefontsize=10)
    for (i,c) in ((iRef,:red), (iIP,:blue), (iOOP,:black))
        plot!(plt_env[1], tE, abs.(r.z1[i][iEnv])/mean_(abs.(r.z1[i][inner])), lw=lw, c=c, label=sh(i), ylabel="A1/mean(A1)", legend=:topright, legendfontsize=lfs, tickfont=font(ts))
        plot!(plt_env[2], tE, abs.(r.z2[i][iEnv])/mean_(abs.(r.z2[i][inner])), lw=lw, c=c, label=sh(i), ylabel="A2/mean(A2)", legend=:topright, legendfontsize=lfs, tickfont=font(ts))
    end
    plot!(plt_env[3], tE, r.slow[iOOP][iEnv], lw=lw, c=:black, label="slow "*sh(iOOP), ylabel="Slow "*sh(iOOP), legend=:topleft, legendfontsize=lfs, tickfont=font(ts))
    plot!(twinx(plt_env[3]), tE, r.fInst1[iEnv], lw=lw, c=:red, label="inst. freq. of the LCO [Hz]", legend=:topright, legendfontsize=lfs)
    for (i,c) in ((iRef,:red), (iIP,:blue), (iOOP,:black))
        plot!(plt_env[4], tE, rad2deg.(r.ψ[i][iEnv]), lw=lw, c=c, label=sh(i), xlabel="Time [s]", ylabel="ψ = φ2 - 2φ1 [deg]", ylims=[-180,180], yticks=-180:90:180, legend=:topright, legendfontsize=lfs, tickfont=font(ts))
    end
    savefig(plt_env, figName("envelopes"))

    # Cycle of the slow dynamics (averaged system): envelopes of the 1st group of the reference signal and of the 2nd group of iIP, relative phase ψ of iIP and slow component of iOOP. A closed curve is a limit cycle of the slow dynamics (torus of the full system), and a point an equilibrium of the slow dynamics (periodic LCO)
    k = inner[1:max(1,round(Int,r.fs/200)):end]
    A1 = abs.(r.z1[iRef][k]); A2 = abs.(r.z2[iIP][k]); s0 = r.slow[iOOP][k]
    plt_slow = plot(layout=(1,3), size=(1300,420), left_margin=8mm, bottom_margin=8mm, plot_title=title, plot_titlefontsize=10)
    scatter!(plt_slow[1], A1/mean_(A1), A2/mean_(A2), zcolor=s0, ms=1.5, msw=0, c=:viridis, label=false, colorbar=false, xlabel="A1/mean(A1) of "*sh(iRef), ylabel="A2/mean(A2) of "*sh(iIP), title="Exchange between the harmonic groups", titlefontsize=10)
    ψIP = r.ψ[iIP][k]
    ψmean = angle(mean_(cis.(ψIP)))
    scatter!(plt_slow[2], rad2deg.(ψmean .+ wrap.(ψIP .- ψmean)), A2./abs.(r.z1[iIP][k]), zcolor=s0, ms=1.5, msw=0, c=:viridis, label=false, colorbar=false, xlabel="ψ of "*sh(iIP)*" [deg]", ylabel="A2/A1 of "*sh(iIP), xlims=rad2deg.(ψmean .+ [-π,π]), title="Relative phase and amplitude of the 2nd group", titlefontsize=10)
    scatter!(plt_slow[3], s0, A1, zcolor=s0, ms=1.5, msw=0, c=:viridis, label=false, colorbar_title="slow "*sh(iOOP), xlabel="slow "*sh(iOOP), ylabel="A1 of "*sh(iRef), title="Mean deflection and LCO amplitude", titlefontsize=10)
    savefig(plt_slow, figName("slowCycle"))

    # Poincaré sections and return map
    plt_poinc = plot(layout=(1,3), size=(1200,420), left_margin=8mm, bottom_margin=8mm, plot_title=title, plot_titlefontsize=10)
    scatter!(plt_poinc[1], r.secOOP, r.secOOPrate, zcolor=r.tSec, ms=2, msw=0, c=:viridis, label=false, colorbar=false, xlabel=sh(iOOP), ylabel="rate of "*sh(iOOP)*" [1/s]", title="Section: phase of the LCO = 0", titlefontsize=10)
    scatter!(plt_poinc[2], r.secRef, r.secIP, zcolor=r.tSec, ms=2, msw=0, c=:viridis, label=false, colorbar=false, xlabel=sh(iRef), ylabel=sh(iIP), title=@sprintf("0-1 test: K = %.2f", r.K01), titlefontsize=10)
    scatter!(plt_poinc[3], r.maxOOP[1:end-1], r.maxOOP[2:end], zcolor=r.tSec[1:length(r.maxOOP)-1], ms=2, msw=0, c=:viridis, label=false, colorbar_title="Time [s]", xlabel="max "*sh(iOOP)*"\$_n\$", ylabel="max "*sh(iOOP)*"\$_{n+1}\$", title="Return map of the maxima", titlefontsize=10)
    savefig(plt_poinc, figName("Poincare"))

    # Autocorrelation functions
    plt_acf = plot(xlabel="Lag [s]", ylabel="Autocorrelation", xlims=[0,r.lags[end]], ylims=[-1,1], size=(800,400), legend=:topright, legendfontsize=lfs, tickfont=font(ts), guidefont=font(fs_), title=title, titlefontsize=10)
    for (j,i) in enumerate(r.acfSignals)
        c = (:black,:red,:blue)[j]
        plot!(plt_acf, r.lags, r.acfs[j], lw=0.5, c=c, alpha=0.5, label=sh(i))
        plot!(plt_acf, r.lags, r.acfEnv[j], lw=1.5, c=c, label=false)
    end
    savefig(plt_acf, figName("ACF"))

    # Bicoherence maps
    plt_bics = map(enumerate(r.bicSignals)) do (j,i)
        fb_, b2 = r.bic[j][1], r.bic[j][2]
        h = heatmap(fb_, fb_, permutedims(b2), c=:inferno, clims=(0,1), xlabel="\$f_a\$ [Hz]", ylabel="\$f_b\$ [Hz]", title="Bicoherence: "*sh(i), titlefontsize=10, colorbar_title="b²", xlims=extrema(fb_), ylims=[0, fb_[end]/2], left_margin=5mm, bottom_margin=5mm)
        for (fa,fb) in ((f1,f1), (f1,f2), (2f1,f2), (2f1,f1))
            fb <= fb_[end] && fa <= fb_[end] && plot!(h, max(fa,fb) .+ 1.5*cos.(range(0,2π,length=40)), min(fa,fb) .+ 1.5*sin.(range(0,2π,length=40)), c=:cyan, lw=1.5, label=false)
        end
        h
    end
    savefig(plot(plt_bics..., layout=(1,length(plt_bics)), size=(550*length(plt_bics),420), plot_title=title, plot_titlefontsize=10), figName("bicoherence"))

    # Growth of the modulation from the periodic LCO (secondary bifurcation), and instantaneous frequency of the band of f2 after the saturation of the LCO (with the frequency of `slowModeFreq`, if given)
    e = r.edge
    plt_growth = plot(layout=(2,1), size=(800,650), xlims=extrema(t), legendfontsize=lfs, tickfont=font(ts), guidefont=font(fs_), plot_title=title, plot_titlefontsize=10, left_margin=5mm)
    plot!(plt_growth[1], t[e:end-e], r.envAll1[e:end-e], lw=lw, c=:red, yscale=:log10, ylabel="Envelope (log scale)", label=sh(iRef)*", 1st group (LCO)", legend=:bottomright)
    r.hasModulation && plot!(plt_growth[1], t[e:end-e], r.envf2[e:end-e], lw=lw, c=:black, label=@sprintf("%s, band of f2 = %.2f Hz", sh(iOOP), f2))
    isnan(r.σ2) || plot!(plt_growth[1], t[r.iFit], exp.(r.cFit[1] .+ r.cFit[2]*t[r.iFit]), lw=2, ls=:dash, c=:blue, label=@sprintf("fit: σ = %.2f 1/s", r.σ2))
    iF = findall(t .>= r.tSat)
    plot!(plt_growth[2], t[iF], r.fInstf2[iF], lw=lw, c=:black, xlabel="Time [s]", ylabel="Frequency of the f2 band [Hz]", label="instantaneous (0.5 s windows)", legend=:topright, ylims=r.hasModulation ? [f2-1.5, f2+1.5] : :auto)
    isnothing(slowModeFreq) || plot!(plt_growth[2], collect(extrema(t)), [slowModeFreq, slowModeFreq], lw=1, ls=:dash, c=:magenta, label=@sprintf("mode: %.2f Hz", slowModeFreq))
    savefig(plt_growth, figName("modulationGrowth"))

    return nothing
end
