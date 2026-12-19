using AeroBeams, LinearAlgebra, Printf

# Data of the TikZ figure of the reference frames (A, b+, B*, w△ and W□) on the S20 wing, for the figures of Parts I and II of the paper. It writes figures/Pazy_reference_frames_data.tex in the folder of each part (papers/2027_Pazy_I and papers/2027_Pazy_II), read by the figures/Pazy_reference_frames.tex of that folder (compile it with pdflatex from its directory to get figures/Pazy_reference_frames.pdf, the file included in the main.tex of that part). The wing is the model of `create_Pazy` kept horizontal (`upright=false`, so that basis A, which coincides with Io, has a1 along the span, a2 towards the leading edge and a3 up), with the airfoil sections of the NACA0018 database of its aerodynamic surface, and the deformed configuration is its steady aeroelastic solution (the nodal displacements and rotation tensors of the beam). The 3D shapes are drawn with the painter's algorithm (back faces culled, the remaining ones sorted by depth) under the orthographic view defined below, and the TikZ picture takes the projection from the camera vectors written to the file

# Wing: sweep angle [rad], mesh, chord and reference axis position are those of `create_Pazy`
Λ = deg2rad(20)
mesh = :refined

# Steady aeroelastic condition of the deformed configuration: airspeed [m/s] and angle of attack [rad] (set through the flight direction, so that the undeformed wing stays horizontal), and airspeed steps of the continuation
U = 70.0
θ = deg2rad(10)
URange = vcat(1e-3, 10:10:U)

# Frames (A is at the root of the wing, and coincides with the inertial frame Io): station of the frames b+, B*, w△ and W□ (fraction of the span), and lengths of their axes [m]
stationFraction = 1.0
axisLength = 0.085

# Outputs: folder of the figures of each part of the paper, and whether it draws the aerodynamic bases w△ and W□ and the sweep angle Λ (`hasAerodynamics`, false keeps the wing sweep without them). All parts share the same steady aeroelastic solution below
targets = [
    joinpath(pkgdir(AeroBeams),"papers","2027_Pazy_I","figures") => false,
    joinpath(pkgdir(AeroBeams),"papers","2027_Pazy_II","figures") => true,
]

# Sections drawn along the span (fractions of the span), in addition to the station and the tip
Δx = 0.05
ribFractions = Δx:Δx:1

# View (orthographic): azimuth and elevation of the camera [rad] (basis A: azimuth from a1 towards a2, elevation from the plane a1-a2 towards a3; azimuth=0 and elevation=90° gives the top view, with a1 pointing down and a2 to the right; the isometric view is azimuth=45° and elevation=atan(1/√2)), and scale of the drawing [cm per m]
azimuth = deg2rad(0)
elevation = deg2rad(30)
scale = 20.0

# Discretization of the surfaces: points per surface of the airfoil, subdivisions of each beam element, and levels of shading
nChord = 30
nSub = 2
nTones = 32

# Light direction (in A) and its ambient fraction
lightDir = normalize([1,1,1])
ambient = 0.3

## Steady aeroelastic solution (continuation in airspeed)
model,_ = create_Pazy(sweepAngle=Λ, upright=false, pitchAngle=0, flightDirection=[0,cos(θ),-sin(θ)], mesh=mesh, tipLossPitchAngle=θ, gravityVector=zeros(3))
elements = model.assemblyData.elements
nElem = length(elements)
states = let x0 = zeros(0), states = nothing
    for Ui in URange
        update_v_A!(model, v_A=Ui*[0,cos(θ),-sin(θ)])
        problem = create_SteadyProblem(model=model, x0=x0)
        solve!(problem)
        x0 = problem.systemArrays.x
        states = problem.loadstepHistory.states[end]
    end
    states
end

# Nodes: undeformed positions, displacements and rotation tensors (resolved in A), with the rotation tensors of the undeformed beam basis b+ and of the aerodynamic basis w△ relative to it
r0 = [[elements[e].assemblyData.r_n1 for e in 1:nElem]; [elements[end].assemblyData.r_n2]]
u = [[states[e].nodal.u1 for e in 1:nElem]; [states[end].nodal.u2]]
R = [[AeroBeams.rotation_tensor_WM(states[e].nodal.p1) for e in 1:nElem]; [AeroBeams.rotation_tensor_WM(states[end].nodal.p2)]]
R0 = Matrix(elements[1].geometry.R0_n1)
Rw = Matrix(elements[1].aero.geometry.Rw⁺)
surface = elements[1].aero.surface.geometry
c = surface.c
s = surface.referenceAxis
nNodes = nElem + 1

## Rotations and interpolation along the beam
rodrigues(w) = (θ = norm(w); θ < 1e-12 ? Matrix(I,3,3) + tilde(w) : Matrix(I,3,3) + sin(θ)/θ*tilde(w) + (1-cos(θ))/θ^2*tilde(w)^2)
function rotation_vector(Rm)
    θ = acos(clamp((tr(Rm)-1)/2, -1, 1))
    w = [Rm[3,2]-Rm[2,3], Rm[1,3]-Rm[3,1], Rm[2,1]-Rm[1,2]]
    return θ < 1e-8 ? w/2 : w*θ/(2sin(θ))
end

# Poses (position of the reference axis and rotation tensor, in A) at `nSub` points per element: cubic Hermite interpolation of the position, with the tangent along the beam axis, and geodesic interpolation of the rotation
function interpolated_poses(r, R)
    positions = Vector{Float64}[]
    rotations = Matrix{Float64}[]
    for k in 1:nNodes-1
        Δ = r[k+1] - r[k]
        t1 = norm(Δ)*R[k]*R0[:,1]
        t2 = norm(Δ)*R[k+1]*R0[:,1]
        w = rotation_vector(R[k]'*R[k+1])
        for j in 0:nSub-1
            τ = j/nSub
            h00,h10,h01,h11 = 2τ^3-3τ^2+1, τ^3-2τ^2+τ, -2τ^3+3τ^2, τ^3-τ^2
            push!(positions, h00*r[k] + h10*t1 + h01*r[k+1] + h11*t2)
            push!(rotations, R[k]*rodrigues(τ*w))
        end
    end
    push!(positions, r[end])
    push!(rotations, R[end])
    return positions, rotations
end

## Airfoil: points of the database resampled (cubic spline of the ordinate over √x, which is smooth at the leading edge) with cosine spacing, from the trailing edge along the upper surface to the leading edge, and back along the lower surface
function natural_spline(xs, ys)
    n = length(xs)
    h = diff(xs)
    A = zeros(n,n); b = zeros(n)
    A[1,1] = A[n,n] = 1
    for i in 2:n-1
        A[i,i-1] = h[i-1]; A[i,i] = 2(h[i-1]+h[i]); A[i,i+1] = h[i]
        b[i] = 6((ys[i+1]-ys[i])/h[i] - (ys[i]-ys[i-1])/h[i-1])
    end
    M = A\b
    return function (x)
        i = clamp(searchsortedlast(xs, x), 1, n-1)
        a = (xs[i+1]-x)/h[i]; bb = (x-xs[i])/h[i]
        a*ys[i] + bb*ys[i+1] + ((a^3-a)*M[i] + (bb^3-bb)*M[i+1])*h[i]^2/6
    end
end
coordinates = Matrix(surface.airfoil.database.coordinates)
iLE = argmin(coordinates[:,1])
β = range(0, π, length=nChord+1)
xc = (1 .- cos.(β))/2
upper = natural_spline(sqrt.(reverse(coordinates[1:iLE,1])), reverse(coordinates[1:iLE,2]))
lower = natural_spline(sqrt.(coordinates[iLE:end,1]), coordinates[iLE:end,2])
airfoil = [[reverse(xc[2:end]) reverse(upper.(sqrt.(xc[2:end])))]; [xc[1:end-1] lower.(sqrt.(xc[1:end-1]))]; [1.0 0.0]]
airfoil[1,:] .= (1.0, 0.0)
nPoints = size(airfoil,1)
iLEAirfoil = nChord + 1

# Section points (in A) of a pose: local coordinates (0, (s-x)c, zc) in basis w△, whose rotation relative to A is R⋅R0⋅Rw
section(r, Rm) = [r + Rm*R0*Rw*[0, (s-airfoil[i,1])*c, airfoil[i,2]*c] for i in 1:nPoints]

# Camera: unit vector toward the viewer, and right and up vectors of the screen
camera = [cos(elevation)*cos(azimuth), cos(elevation)*sin(azimuth), sin(elevation)]
right = [-sin(azimuth), cos(azimuth), 0]
up = cross(camera, right)

## Surfaces
f(v) = @sprintf("%.4f", v)
pt(p) = string("(", f(p[1]), ",", f(p[2]), ",", f(p[3]), ")")
shade(n) = clamp(ceil(Int, nTones*(ambient + (1-ambient)*max(0, dot(n, lightDir)))), 1, nTones)

# Primitives of a wing, as (depth, TikZ command): the faces of the skin (those facing the camera) and the tip cap, the visible parts of the outline of the sections (a style for each section index, in `sectionStyles`), and the leading and trailing edges (the last ones, with the style `edgeStyle`)
function wing_primitives(positions, rotations; prefix, sectionStyles, edgeStyle)
    sections = [section(positions[k], rotations[k]) for k in eachindex(positions)]
    centers = positions
    primitives = Tuple{Float64,String}[]
    for k in 1:length(sections)-1, i in 1:nPoints-1
        quad = [sections[k][i], sections[k][i+1], sections[k+1][i+1], sections[k+1][i]]
        # Outward normal: the vertices go around the airfoil from the trailing edge, over the upper surface, and along the span
        n = -normalize(cross(quad[3]-quad[1], quad[4]-quad[2]))
        centroid = sum(quad)/4
        dot(n, camera) <= 0 && continue
        push!(primitives, (dot(centroid, camera), string("\\fill[", prefix, shade(n), "] ", join(pt.(quad), " -- "), " -- cycle;")))
    end
    # Tip cap (the root cap faces away from the camera), with a fixed tone so that the airfoil stands out
    tip = sections[end]
    nTip = normalize(rotations[end]*R0*Rw*[1,0,0])
    if dot(nTip, camera) > 0
        push!(primitives, (dot(sum(tip)/nPoints, camera), string("\\fill[", prefix, ceil(Int, 0.7nTones), "] ", join(pt.(tip), " -- "), " -- cycle;")))
    end
    # Outlines of the sections: the segments whose outward normal in the plane of the section faces the camera
    for (k, style) in sectionStyles, i in 1:nPoints-1
        a, b = sections[k][i], sections[k][i+1]
        n = cross(b-a, rotations[k]*R0*Rw*[1,0,0])
        dot(n, (a+b)/2 - centers[k]) < 0 && (n = -n)
        dot(n, camera) <= 0 && continue
        push!(primitives, (dot((a+b)/2, camera) + 0.004, string("\\draw[", style, "] ", pt(a), " -- ", pt(b), ";")))
    end
    sort!(primitives, by=first)
    # Leading and trailing edges
    for i in (iLEAirfoil, 1)
        push!(primitives, (Inf, string("\\draw[", edgeStyle, "] ", join([pt(sections[k][i]) for k in eachindex(sections)], " -- "), ";")))
    end
    return primitives
end

# Undeformed and deformed poses, and the outlined sections: the stations of the frames and the tip (in bold), and others along the span
positionsU, rotationsU = interpolated_poses(r0, [Matrix(I,3,3) for _ in 1:nNodes])
positionsD, rotationsD = interpolated_poses([r0[k] + u[k] for k in 1:nNodes], R)
spanFraction = cumsum([0; norm.(diff(positionsU))])/sum(norm.(diff(positionsU)))
nodeFraction = cumsum([0; norm.(diff(r0))])/sum(norm.(diff(r0)))
kStation = argmin(abs.(nodeFraction .- stationFraction))
iStation = (kStation-1)*nSub + 1
ribs = [argmin(abs.(spanFraction .- x)) for x in ribFractions]
# The sections of the station and the tip come first, so that they keep their style when they coincide with a rib
sectionStyles(wing) = unique(first, [[iStation => "$wing station", length(positionsU) => "$wing station"]; [k => "$wing rib" for k in ribs]])
primitivesU = wing_primitives(positionsU, rotationsU, prefix="wu", sectionStyles=sectionStyles("undeformed"), edgeStyle="undeformed edge")
primitivesD = wing_primitives(positionsD, rotationsD, prefix="wd", sectionStyles=sectionStyles("deformed"), edgeStyle="deformed edge")

for (figuresDir, hasAerodynamics) in targets
    mkpath(figuresDir)
    file = joinpath(figuresDir,"Pazy_reference_frames_data.tex")

    ## Frames and annotations
    bPos = r0[kStation]
    BPos = r0[kStation] + u[kStation]
    RB = R[kStation]*R0
    frames = vcat(
        [("A", zeros(3), Matrix(I,3,3), axisLength), ("b", bPos, R0, axisLength), ("B", BPos, RB, axisLength)],
        hasAerodynamics ? [("w", bPos, R0*Rw, axisLength), ("W", BPos, RB*Rw, axisLength)] : []
    )

    # Arc of the sweep angle, from b1 to w1 around b3, at the station, and point for its label
    arcRadius = 0.05
    arc = [bPos + arcRadius*(R0*rodrigues(τ*[0,0,1])*[1,0,0]) for τ in range(0, Λ, length=12)]
    arcLabel = bPos + 1.5arcRadius*(R0*rodrigues(Λ/2*[0,0,1])*[1,0,0])

    # Beam reference axis of both configurations
    axisU = r0
    axisD = [r0[k] + u[k] for k in 1:nNodes]

    ## Output file
    io = IOBuffer()
    println(io, "% Generated by dev/Pazy/General/PazyReferenceFramesFigure.jl. Data of the figure: steady aeroelastic solution of the S20 at ", U, " m/s and ", round(rad2deg(θ),digits=1), " deg of angle of attack (tip displacement ", round(norm(u[end]),digits=3), " m)")
    println(io, "% Whether the aerodynamic bases and the sweep angle are drawn")
    println(io, "\\newif\\ifaerodynamics\\aerodynamics", hasAerodynamics ? "true" : "false")
    println(io, "% View (orthographic) and unit of the 3D coordinates (m)")
    println(io, "\\tikzset{view/.style={x={(", f(right[1]*scale), "cm,", f(up[1]*scale), "cm)}, y={(", f(right[2]*scale), "cm,", f(up[2]*scale), "cm)}, z={(", f(right[3]*scale), "cm,", f(up[3]*scale), "cm)}}}")
    println(io, "% Shading of the faces (light to dark, by the level of illumination)")
    for (prefix, (g0, g1)) in (("wu", (0.95, 0.78)), ("wd", (0.74, 0.34)))
        for k in 1:nTones
            g = g1 + (g0-g1)*(k-1)/(nTones-1)
            println(io, "\\definecolor{", prefix, "c", k, "}{gray}{", f(g), "}")
            println(io, "\\tikzset{", prefix, k, "/.style={fill=", prefix, "c", k, ",draw=", prefix, "c", k, ",line width=0.15pt,line join=round}}")
        end
    end
    println(io, "% Coordinates of the origins (-o) and axes' ends (-1, -2, -3) of the frames, and of the label of the sweep angle, to be called inside the picture")
    println(io, "\\newcommand{\\defineFrames}{%")
    for (name, origin, Rm, ℓ) in frames
        println(io, "\\coordinate (", name, "-o) at ", pt(origin), ";%")
        for i in 1:3
            println(io, "\\coordinate (", name, "-", i, ") at ", pt(origin + ℓ*Rm[:,i]), ";%")
        end
    end
    hasAerodynamics && println(io, "\\coordinate (sweep) at ", pt(arcLabel), ";%")
    println(io, "}")
    println(io, "% Arc of the sweep angle and beam reference axes")
    hasAerodynamics && println(io, "\\def\\sweepArc{", join(pt.(arc), " -- "), "}")
    println(io, "\\def\\axisUndeformed{", join(pt.(axisU), " -- "), "}")
    println(io, "\\def\\axisDeformed{", join(pt.(axisD), " -- "), "}")
    println(io, "% Wings (faces sorted from the farthest to the nearest to the camera)")
    for (name, primitives) in (("Undeformed", primitivesU), ("Deformed", primitivesD))
        println(io, "\\newcommand{\\draw", name, "Wing}{%")
        foreach(p -> println(io, p[2], "%"), primitives)
        println(io, "}")
    end
    write(file, String(take!(io)))
    println("Written ", file)
end
println("Finished PazyReferenceFramesFigure.jl: tip displacement ", round.(u[end],digits=4), ", tip rotation ", round.(rotation_vector(R[end]),digits=4))