using AeroBeams, Printf

# Illustrative tables of the sectional stiffness and inertia matrices of the selected wing configuration, with the selected mesh, for papers/2027_Pazy/main.tex (\input from papers/2027_Pazy/tables/stiffness_tables.tex and papers/2027_Pazy/tables/inertia_tables.tex), from the BeamROM reference data read by `Pazy_data_file`. The stiffness matrices are those of the beam-rod model (flexible wingtip rod), and the inertia matrices are those of the wing without the wingtip rod, which is modeled as a beam. The other configurations are available in the BeamROM repository

# Sweep angle [deg], mesh and wingtip rod of the stiffness matrices
sweep = 0
mesh = :nominal
tip = :flextip

# Output files
tablesDir = joinpath(pkgdir(AeroBeams),"papers","2027_Pazy","tables")
mkpath(tablesDir)
stiffnessFile = joinpath(tablesDir,"stiffness_tables.tex")
inertiaFile = joinpath(tablesDir,"inertia_tables.tex")

# Usual beam properties of the diagonal stiffness entries
beamProperty = Dict(1=>"EA", 2=>"GA_2", 3=>"GA_3", 4=>"GJ", 5=>"EI_2", 6=>"EI_3")

# Number in scientific notation with two decimals in the mantissa (e.g. 1.08e6), with the minus sign in math mode
function sci(x)
    mantissa, exponent = split(@sprintf("%.2e", x), 'e')
    s = string(mantissa, "e", parse(Int, exponent))
    return startswith(s, "-") ? string("\$-\$", s[2:end]) : s
end

# Unit in the header of a column
unit_label(unit) = string("[", unit, "]")

# Reads a CSV file of the reference data: header and numerical data
function read_csv(file)
    lines = filter(!isempty, strip.(readlines(file)))
    header = String.(split(lines[1], ","))
    data = reduce(vcat, [parse.(Float64, split(l, ","))' for l in lines[2:end]])
    return header, data
end

# Unit of the stiffness entry S_ij: the generalized forces (N, and N m for the moments) over the generalized strains (dimensionless, and 1/m for the curvatures)
stiffness_unit(i, j) = ["N", "N\\,m", "N\\,m\$^2\$"][(i > 3) + (j > 3) + 1]

# Writes a table with the header rows `header` and the data rows `rows`, in a table environment with single spacing and right-aligned columns
function write_table(io; caption, label, header, rows, ncols, font)
    println(io, "\\begin{table}[ht!]")
    println(io, "    \\centering")
    println(io, "    \\caption{", caption, "}")
    println(io, "    \\label{", label, "}")
    println(io, "    \\", font)
    println(io, "    \\singlespacing")
    println(io, "    \\setlength{\\tabcolsep}{2pt}")
    println(io, "    \\begin{tabular}{", repeat("r", ncols), "}")
    println(io, "        \\toprule")
    foreach(h -> println(io, "        ", h, " \\\\"), header)
    println(io, "        \\midrule")
    foreach(r -> println(io, "        ", r, " \\\\"), rows)
    println(io, "        \\bottomrule")
    println(io, "    \\end{tabular}")
    println(io, "\\end{table}")
end

# Table of the diagonal entries (with the spanwise limits y1 and y2 of the beam elements e) or of the off-diagonal entries (upper triangle, without them) of the stiffness matrices in `data`, with the columns of `header`
function stiffness_table(io, header, data; diagonal::Bool)
    entries = [(k, parse(Int, header[k][2]), parse(Int, header[k][3])) for k in findall(startswith("S"), header)]
    selected = [(k,i,j) for (k,i,j) in entries if (i == j) == diagonal]
    cell(i, j) = i == j ? "\\shortstack{\$S_{$i$j}\$ \\\\ (\$$(beamProperty[i])\$)}" : "\$S_{$i$j}\$"
    headerRows = [
        join(vcat("\$e\$", diagonal ? ["\$y_1\$", "\$y_2\$"] : String[], [cell(i,j) for (_,i,j) in selected]), " & "),
        join(vcat("", diagonal ? ["[m]", "[m]"] : String[], [unit_label(stiffness_unit(i,j)) for (_,i,j) in selected]), " & ")
    ]
    rows = [join(vcat(string(round(Int,data[r,1])), diagonal ? [sci(data[r,2]), sci(data[r,3])] : String[], [sci(data[r,k]) for (k,_,_) in selected]), " & ") for r in 1:size(data,1)]
    if diagonal
        caption = "Diagonal entries of the sectional stiffness matrices of the S0 wing with the " * string(mesh) * " mesh and the flexible wingtip rod (beam-rod model). Each row is a beam element \$e\$ between the spanwise positions \$y_1\$ and \$y_2\$."
        label = "tab:S0_stiffness_refined_flextip_diagonal"
    else
        caption = "Off-diagonal entries (upper triangle, the lower ones being symmetric) of the sectional stiffness matrices of the S0 wing with the " * string(mesh) * " mesh and the flexible wingtip rod (beam-rod model). The rows are the same beam elements \$e\$ as in the previous table."
        label = "tab:S0_stiffness_refined_flextip_offdiagonal"
    end
    write_table(io; caption, label, header=headerRows, rows, ncols=(diagonal ? 3 : 1)+length(selected), font=diagonal ? "small" : "scriptsize")
end

# Inertia matrices of the S0 wing with the nominal mesh, without the wingtip rod (modeled as a beam)
function inertia_table(io)
    file = AeroBeams.Pazy_data_file(:inertia, deg2rad(sweep), mesh; withWingtipRod=false)
    header, data = read_csv(file)
    # Node positions (x, y) and the mass, offset of the center of mass (dx, dy, dz) and inertia about it (Ixx, ..., Iyz), with their headers
    columns = [
        ("m", "\$m\$", "kg"),
        ("dx", "\$\\eta_x\$", "m"), ("dy", "\$\\eta_y\$", "m"), ("dz", "\$\\eta_z\$", "m"),
        ("Ixx", "\$J_{xx}\$", "kg\\,m\$^2\$"), ("Iyy", "\$J_{yy}\$", "kg\\,m\$^2\$"), ("Izz", "\$J_{zz}\$", "kg\\,m\$^2\$"),
        ("Ixy", "\$J_{xy}\$", "kg\\,m\$^2\$"), ("Ixz", "\$J_{xz}\$", "kg\\,m\$^2\$"), ("Iyz", "\$J_{yz}\$", "kg\\,m\$^2\$")
    ]
    col(name) = findfirst(==(name), header)
    headerRows = [
        join(vcat("\$k\$", "\$x_k\$", "\$y_k\$", [label for (_,label,_) in columns]), " & "),
        join(vcat("", "[m]", "[m]", [unit_label(unit) for (_,_,unit) in columns]), " & ")
    ]
    rows = [join(vcat(string(round(Int,data[r,col("node")])), sci(data[r,col("x")]), sci(data[r,col("y")]), [sci(data[r,col(name)]) for (name,_,_) in columns]), " & ") for r in 1:size(data,1)]
    caption = "Sectional inertia matrices of the S0 wing with the " * string(mesh) * " mesh, for the wing without the wingtip rod (the rod being modeled as a separate beam). For each node \$k\$, at the position \$(x_k, y_k)\$ in the Nastran frame (\$x\$ along the chord, positive aft, \$y\$ along the unswept span), \$m\$ is the lumped mass, \$\\eta_i\$ the offset of its center of mass from the node in the \$i\$-th axis, and \$J_{ij}\$ the inertia tensor component about the center of mass about axes \$i\$ and \$j\$."
    write_table(io; caption, label="tab:S0_inertia_refined", header=headerRows, rows, ncols=3+length(columns), font="small")
end

header, data = read_csv(AeroBeams.Pazy_data_file(:stiffness, deg2rad(sweep), mesh; tip=tip))

open(stiffnessFile, "w") do io
    println(io, "% Generated by dev/Pazy/General/PazySectionalTables.jl")
    stiffness_table(io, header, data; diagonal=true)
    println(io)
    stiffness_table(io, header, data; diagonal=false)
end

open(inertiaFile, "w") do io
    println(io, "% Generated by dev/Pazy/General/PazySectionalTables.jl")
    inertia_table(io)
end

println("Wrote ", stiffnessFile, " and ", inertiaFile)
println("Finished PazySectionalTables.jl")
