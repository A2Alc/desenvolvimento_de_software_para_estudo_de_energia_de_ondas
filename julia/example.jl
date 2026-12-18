# Authors: Thalles A. A. Araújo (<https://orcid.org/0000-0002-6204-6886>), Andriee Alcazar (<https://orcid.org/0009-0003-1502-4945>) and Breylla Campos Carvalho (<https://orcid.org/0001-5131-6177>)
# Contacts: <thalles.araujo@alumni.usp.br> <a.alcazar@unifesp.br>
# Version: v1.0.0
# If you use this code, please cite the article <https://joss.theoj.org/papers/10.21105/joss.01234>.
# Feel free to send suggestions for improvement to <thalles.araujo@alumni.usp.br> and <a.alcazar@unifesp.br>.
# Implementations of this code in Julia, Python, and Octave are available at the repository


include(joinpath(@__DIR__, "wef.jl"))

data_file = raw"C:\Users\andri\Downloads\ondas_santos_2016.csv"
# Load the downloaded 2016 wave data for the Santos region.
lines = readlines(data_file)
header = split(lines[1], ',')
idx_time = findfirst(==("time"), header)
idx_lat = findfirst(==("latitude"), header)
idx_lon = findfirst(==("longitude"), header)
idx_dir = findfirst(==("VMDR"), header)
idx_period = findfirst(==("VTM10"), header)
idx_hs = findfirst(==("VHM0"), header)

times = String[]
latitudes = Float64[]
longitudes = Float64[]
Hs = Float64[]
Tm = Float64[]
direction_from = Float64[]
for line in lines[2:end]
    fields = split(line, ',')
    length(fields) >= length(header) || continue
    any(isempty, fields[[idx_lat, idx_lon, idx_dir, idx_period, idx_hs]]) && continue
    lat = parse(Float64, fields[idx_lat])
    lon = parse(Float64, fields[idx_lon])
    # Select one grid cell so the records form a time series at one location.
    (lat == -24.0 && isapprox(lon, -46.400005; atol=1e-5)) || continue
    push!(times, fields[idx_time])
    push!(latitudes, lat)
    push!(longitudes, lon)
    push!(direction_from, parse(Float64, fields[idx_dir]))
    push!(Tm, parse(Float64, fields[idx_period]))
    push!(Hs, parse(Float64, fields[idx_hs]))
end

isempty(Hs) && error("No complete records found for the selected grid cell.")
# Missing wave values are skipped above; only complete observations are analyzed.
# VMDR is the direction FROM which waves come; wef expects propagation TO.
dir_wave = mod.(direction_from .+ 180.0, 360.0)

# Illustrative local settings; replace with site-specific values for interpretation.
# Update depth and coastline orientation when applying the calculation to a specific site.
P, Px, Py, Pper, Ppar = wef(Hs, Tm, 100.0, -24.0, 1025.0, dir_wave, 166.0)
println("Complete records: $(length(Hs))")
# Print the first and maximum flux values as a compact check of the results.
println("Grid cell: $(latitudes[1])°, $(longitudes[1])°")
println("First record: $(times[1]); last record: $(times[end])")
for (name, values) in (("P", P), ("Px", Px), ("Py", Py), ("Pper", Pper), ("Ppar", Ppar))
    println("$name: first=$(round(values[1], digits=3)), maximum=$(round(maximum(values), digits=3)) kW/m")
end
