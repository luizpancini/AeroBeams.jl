using AeroBeams

# Directory of the static aeroelastic VLM solutions of the Pazy wing: one folder per root angle of attack (aoa<θ>deg, with "p" as decimal separator), each with the spanwise distributions (spanwise_cn_alpha.csv) for all the sweep angles and a range of airspeeds
vlmDir = joinpath(pkgdir(AeroBeams), "test", "referenceData", "PazyVLM")

# Tip loss function and induced incidence, both built from the VLM data. The tip loss function is the tangent lift slope, i.e., the change of normal force per change of local incidence of the sections when the root angle is perturbed, with the deformed shape of the wing fixed (the slope seen by the perturbations of the aeroelastic problem, as in flutter), from cn_alpha_local_perturbation_per_rad of spanwise_cn_alpha_perturbations.csv. It does not reproduce the load of the deformed wing at its static equilibrium, which for the swept wings at high airspeed is dominated by the load induced by the other sections (the load redistribution caused by the twist), and exists even at zero local incidence. That load is added by the induced incidence: the incidence that, with the tangent slope, gives the VLM normal force coefficient at the equilibrium (cn of spanwise_cn_alpha.csv), minus the local incidence of the VLM at the equilibrium (alpha_local_rad). Being independent of the states in AeroBeams, it does not change the tangent slope seen by the perturbations

# Lift slope [1/rad] along the span, set to NaN where it is not valid: the local incidence does not change with the perturbation (ill-conditioned), or the slope is out of any plausible range. These entries are set further below
function plausible_slope(slope,valid)
    slope = Float64.(slope)
    slope[.!(valid .== true) .| .!isfinite.(slope) .| (slope .< 0.05*2π) .| (slope .> 1.3*2π)] .= NaN
    return slope
end

# Read the tangent lift slope along the span, the normal force coefficient and the local incidence [rad] at the equilibrium, and the tip out-of-plane displacement of the VLM data of all conditions (sweep angle [deg], root angle of attack [deg], airspeed [m/s]). The conditions in which the VLM does not converge to an equilibrium have no valid lift slope: they are set further below
slopes = Dict{NTuple{3,Float64},Vector{Float64}}()
cnEquilibrium = Dict{NTuple{3,Float64},Vector{Float64}}()
αEquilibrium = Dict{NTuple{3,Float64},Vector{Float64}}()
tipOOP = Dict{NTuple{3,Float64},Float64}()
invalid = NTuple{3,Float64}[]
eta = Float64[]
for aoaDir in filter(d -> occursin(r"^aoa[\dp]+deg$", d), readdir(vlmDir))
    # Read data and set the function to get its columns
    data,header = readdlm(joinpath(vlmDir, aoaDir, "spanwise_cn_alpha.csv"), ',', header=true)
    column(name) = data[:, findfirst(==(name), vec(header))]
    pertData,pertHeader = readdlm(joinpath(vlmDir, aoaDir, "spanwise_cn_alpha_perturbations.csv"), ',', header=true)
    pertColumn(name) = pertData[:, findfirst(==(name), vec(pertHeader))]
    θ = only(unique(round.(column("alpha_deg"), digits=6)))
    # Data of each sweep angle and airspeed (the cases are numbered across both)
    for case in unique(column("case"))
        rows = column("case") .== case
        Λ = only(unique(round.(column("sweep_deg")[rows], digits=6)))
        U = only(unique(round.(column("U_m_s")[rows], digits=6)))
        if !all(column("central_converged")[rows] .== true) || !all(column("cn_alpha_local_valid")[rows] .== true)
            println("The VLM did not converge, or has no valid lift slope, at Λ=$(Λ)°, θ=$(θ)°, U=$U m/s ($aoaDir)")
            push!(invalid, (Λ,θ,U))
            continue
        end
        # The span stations are the same for all conditions
        etaCase = column("eta")[rows]
        isempty(eta) ? append!(eta, etaCase) : @assert etaCase ≈ eta "the span stations of $aoaDir (case $case) differ from the others"
        tipOOP[(Λ,θ,U)] = only(unique(column("tip_OOP_m")[rows]))
        cnEquilibrium[(Λ,θ,U)] = Float64.(column("cn")[rows])
        αEquilibrium[(Λ,θ,U)] = Float64.(column("alpha_local_rad")[rows])
        pertRows = (pertColumn("case") .== case) .& (pertColumn("mode") .== "fixed_shape")
        @assert pertColumn("eta")[pertRows] ≈ etaCase "the span stations of the perturbations of $aoaDir (case $case) differ from those of the equilibrium"
        slopes[(Λ,θ,U)] = plausible_slope(pertColumn("cn_alpha_local_perturbation_per_rad")[pertRows], pertColumn("valid")[pertRows])
    end
end
ΛRange = sort(unique(vcat(getindex.(keys(tipOOP), 1), getindex.(invalid, 1))))
θData = sort(unique(vcat(getindex.(keys(tipOOP), 2), getindex.(invalid, 2))))
URange = sort(unique(vcat(getindex.(keys(tipOOP), 3), getindex.(invalid, 3))))

# The VLM data has a condition with root angle of attack and airspeed close to zero (the smallest ones), in which the wing is not deformed: it holds the lift slope of the undeformed wing, and is the anchor of the table. At zero root pitch the wing of AeroBeams is undeformed (without gravity, as in the flutter sweeps at θ=0), and keeps this tip loss function at any airspeed (with no induced incidence), so the angle of the anchor is set to zero in the table. The VLM data of the same angle at higher airspeeds is not used: it is the linear aeroelastic response of the VLM, which does not apply to the undeformed wing of AeroBeams and is ill-conditioned (even with negative slopes) when the VLM wing is close to divergence
θAnchor, UAnchor = first(θData), first(URange)
@assert θAnchor <= 1e-2 && UAnchor <= 0.1 "the VLM data must have a condition with root angle of attack and airspeed close to zero, as the anchor of the table"
for Λ in ΛRange
    println("Anchor of Λ=$(Λ)°: θ=$(θAnchor)°, U=$(UAnchor) m/s, tip OOP displacement of $(tipOOP[(Λ,θAnchor,UAnchor)]) m")
end
θRange = vcat(0.0, θData[2:end])

# Ranges of the conditions, which must form a complete grid
@assert eta ≈ range(0, 1, length=length(eta)) "the span stations must be evenly spaced from the root to the tip"
println("VLM data at Λ = $ΛRange deg, θ = $θRange deg, U = $URange m/s, and $(length(eta)) span stations")

# Tip loss function of each condition: its tangent lift slope, completed over the grid of conditions as described below, normalized by that of the thin airfoil in incompressible flow, 2π. The VLM is incompressible, and AeroBeams multiplies the tip loss function by the lift slope of the airfoil, which already has the Prandtl-Glauert factor (cnα/β, see update_parameters!), so the product recovers the finite-wing lift slope with compressibility. No sweep factor is needed: the VLM coefficient is based on the chord of the AeroBeams model and on the spanwise width projected on the unswept direction (Δℓ cosΛ), which matches the sweep correction (cosΛ) of the loads of the strips of AeroBeams. Compare the static equilibria of AeroBeams and of the VLM (tip_OOP_m and tip_twist_deg in the data) to check it
function tip_loss_conditions(slopes)

    # Conditions in which the VLM does not converge (the wing is far beyond the range of airspeeds and angles of the experiments): use the lift slope of the closest airspeed with data at the same sweep and root angle, as for the airspeeds outside of the range of the data
    for (Λ,θ,U) in invalid
        UValid = [k[3] for k in keys(tipOOP) if k[1] == Λ && k[2] == θ]
        UClosest = UValid[argmin(abs.(UValid .- U))]
        slopes[(Λ,θ,U)] = copy(slopes[(Λ,θ,UClosest)])
        println("Using the lift slope at U=$UClosest m/s for Λ=$(Λ)°, θ=$(θ)°, U=$U m/s")
    end

    # The undeformed wing (zero root angle) has the lift slope of the anchor, at all airspeeds (apart from the compressibility factor)
    @assert all(all(isfinite, slopes[(Λ,θAnchor,UAnchor)]) for Λ in ΛRange) "the anchor of the table must have a valid lift slope"
    for Λ in ΛRange, U in URange
        slopes[(Λ,0.0,U)] = copy(slopes[(Λ,θAnchor,UAnchor)])
    end

    # Entries of the lift slope that are not valid (NaN): those of the undeformed wing, which the slope is close to elsewhere
    nReplaced = 0
    for (key,slope) in slopes
        bad = isnan.(slope)
        slope[bad] .= slopes[(key[1],0.0,key[3])][bad]
        nReplaced += count(bad)
    end
    println("Entries of the lift slope replaced by those of the undeformed wing: $nReplaced")

    # Ranges of the conditions, which must form a complete grid
    @assert all(haskey(slopes, (Λ,θ,U)) for Λ in ΛRange, θ in θRange, U in URange) "the VLM data does not cover all combinations of sweep angle, root angle of attack and airspeed"

    return Dict((Λ,θ,U) => slopes[(Λ,θ,U)] / 2π for Λ in ΛRange, θ in θRange, U in URange)

end

# Induced incidence [rad] of each condition: the one that, with the tip loss function (tangent slope), gives the normal force coefficient of the VLM at the equilibrium, minus the local incidence of the VLM at the equilibrium (excluding the induced downwash, as in the VLM data), αᵢ = cn/(2π ϖ) - α. It does not divide by the local incidence, so it is well-conditioned where it vanishes. The undeformed wing has no induced incidence, at all airspeeds, as the tangent and secant slopes are equal for it. The conditions in which the VLM does not converge use the induced incidence of the closest airspeed with data, as for the lift slope
function induced_incidence_conditions(tipLoss)

    inducedIncidence = Dict{NTuple{3,Float64},Vector{Float64}}()
    for (Λ,θ,U) in keys(cnEquilibrium)
        haskey(tipLoss,(Λ,θ,U)) || continue # the conditions of the anchor angle other than the anchor itself are not used
        inducedIncidence[(Λ,θ,U)] = cnEquilibrium[(Λ,θ,U)] ./ (2π * tipLoss[(Λ,θ,U)]) - αEquilibrium[(Λ,θ,U)]
    end
    for (Λ,θ,U) in invalid
        haskey(tipLoss,(Λ,θ,U)) || continue
        UValid = [k[3] for k in keys(cnEquilibrium) if k[1] == Λ && k[2] == θ]
        inducedIncidence[(Λ,θ,U)] = copy(inducedIncidence[(Λ,θ,UValid[argmin(abs.(UValid .- U))])])
    end
    for Λ in ΛRange, U in URange
        inducedIncidence[(Λ,0.0,U)] = zeros(length(eta))
    end
    @assert all(haskey(inducedIncidence, (Λ,θ,U)) for Λ in ΛRange, θ in θRange, U in URange) "the VLM data does not cover all combinations of sweep angle, root angle of attack and airspeed"

    return Dict((Λ,θ,U) => inducedIncidence[(Λ,θ,U)] for Λ in ΛRange, θ in θRange, U in URange)

end

# Save the tip loss function and the induced incidence at the span stations, one row per condition
tipLossConditions = tip_loss_conditions(slopes)
inducedIncidenceConditions = induced_incidence_conditions(tipLossConditions)
header = ["sweep_deg" "aoa_deg" "U_m_s" ["s=$(k-1)/$(length(eta)-1)" for k in eachindex(eta)]...]
for (conditions,file) in ((tipLossConditions,"tipLossFunction_VLM.csv"), (inducedIncidenceConditions,"inducedIncidence_VLM.csv"))
    table = [[Λ θ U transpose(conditions[(Λ,θ,U)])] for Λ in ΛRange for θ in θRange for U in URange]
    open(joinpath(pkgdir(AeroBeams), "test", "referenceData", "Pazy", file), "w") do io
        writedlm(io, header, ',')
        writedlm(io, vcat(table...), ',')
    end
end

# Plot a grid condition (the data points are exactly reproduced) and a query between grid points, as used by the models. Restart Julia if the data was already loaded
Λq, θq, Uq = 15, 6, 65
Λg, θg, Ug = 20, 5, 60
s = 0:0.01:1
plts = map(((tipLossConditions,tip_loss_function_Pazy,"Tip loss function, \$\\varpi\$",[0,1.5]), (inducedIncidenceConditions,induced_incidence_function_Pazy,"Induced incidence [deg]",nothing))) do (conditions,fun,ylabel,ylims)
    scale = ylims === nothing ? 180/π : 1.0
    plt = plot(xlims=[0,1], ylims=ylims === nothing ? :auto : ylims, title=ylabel, xlabel="Normalized span", legend=:best)
    scatter!(eta, scale*conditions[(Float64(Λg),Float64(θg),Float64(Ug))], c=:black, label="VLM data: Λ=$(Λg)°, θ=$(θg)°, U=$Ug m/s")
    plot!(s, scale*fun(:VLM, deg2rad(θg), Ug, deg2rad(Λg)).(s), c=:black, label=false)
    plot!(s, scale*fun(:VLM, deg2rad(θq), Uq, deg2rad(Λq)).(s), c=:red, label="Interpolated: Λ=$(Λq)°, θ=$(θq)°, U=$Uq m/s")
end
display(plot(plts..., layout=(1,2), size=(1000,450)))
