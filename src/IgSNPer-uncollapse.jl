using FASTX
include("IgSNPer.jl")
using .IgSNPer
using CSV
using DataFrames

function write_sorted_fasta(filename::String, seq::Vector{Tuple{String, String}})
    sort!(seq, by = first)
    open(FASTA.Writer, filename) do writer
        for (identifier, sequence) in seq
            record = FASTA.Record(identifier, sequence)
            write(writer, record)
        end
    end
    println("Sorted FASTA file saved successfully: $filename")
end

function split_allele_sequences(input_vector::Vector{Tuple{String, String}})
    output_vector = Tuple{String, String}[]
    
    for (identifier, sequence) in input_vector
        if occursin("/", identifier)
            # Split the identifier and create new entries
            split_identifiers = split(identifier, "/")
            for split_id in split_identifiers
                push!(output_vector, (split_id, sequence))
            end
        else
            # If no "/" in identifier, just add the original entry
            push!(output_vector, (identifier, sequence))
        end
    end
    
    return output_vector
end

# Load long ones
Vs_long = IgSNPer.read_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-V-LONG.fasta")
Ds_long = IgSNPer.read_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-D-LONG.fasta")
#Js_long = IgSNPer.read_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-J-LONG.fasta") # Long Js missing

# Load short ones
Vs_short = IgSNPer.read_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-V-SHORT.fasta")
Ds_short = IgSNPer.read_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-D-SHORT.fasta")
Js_short = IgSNPer.read_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-J-SHORT.fasta")

# Uncollapsed alleles
V_long_uncollapsed = split_allele_sequences(Vs_long)
V_short_uncollapsed = split_allele_sequences(Vs_short)
D_long_uncollapsed = split_allele_sequences(Ds_long)
D_short_uncollapsed = split_allele_sequences(Ds_short)
# Js_long_uncollapsed = split_allele_sequences(Js_long) # Not provided
Js_short_uncollapsed = split_allele_sequences(Js_short)

# Update IGHV4-4 sequences
updateB(x) = replace(x, r"IGHV4-4(\*[0-9][1-3]+)" => s"IGHV4-4B\1")
updateA(x) = replace(x, r"IGHV4-4(\*[0-9][5-9]+)" => s"IGHV4-4A\1") 
update(x) = [(updateB(updateA(name)), seq) for (name, seq) in x]
Vs_long_updated = update(V_long_uncollapsed)
Vs_short_updated = update(V_short_uncollapsed)

# Write uncollapsed alleles
write_sorted_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-V-SHORT-uncollapsed.fasta", Vs_short_updated)
write_sorted_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-V-LONG-uncollapsed.fasta", Vs_long_updated)
write_sorted_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-D-SHORT-uncollapsed.fasta", D_short_uncollapsed)
write_sorted_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-D-LONG-uncollapsed.fasta", D_long_uncollapsed)
write_sorted_fasta("data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-J-SHORT-uncollapsed.fasta", Js_short)

#
# Update coordinates file based on the uncollapsed alleles
#

# Regex parse the coordinates for chromosome, start, and end
function parse_coordinates(x)
    regex = r"(\d+):(\d+)-(\d+)" # Match the chromosome number
    pos = map(x->collect(x), match.(regex, x))
    chr = map(x->parse(Int, x[1]), pos)
    start = map(x->parse(Int, x[2]), pos)
    stop = map(x->parse(Int, x[3]), pos)
    return chr, start, stop
end

# Find affixes for V, D and J genes
function find_affixes(long, short)
    prefix_lengths = Vector{Int}()
    suffix_lengths = Vector{Int}()
    lookup = Dict(short)
    for (id, seq) in long
        name = first(split(id, "_F"))
        short_seq = get(lookup, name, nothing)
        if short_seq === nothing
            @warn "No short sequence found for $name"
            continue
        end
        start, stop = extrema(findfirst(short_seq, seq))
        prefix = start - 1
        suffix = length(seq) - stop
        push!(prefix_lengths, prefix)
        push!(suffix_lengths, suffix)
    end
    return prefix_lengths, suffix_lengths
end

function allele_name2gene(allele_name)
    gene_variants = split(allele_name, "/")
    processed_variants = map(gene_variants) do variant
        # Use regex to extract the gene name (everything before the "*")
        m = match(r"^(.*?)\*", variant)
        m === nothing ? variant : m.captures[1]
    end
    join(processed_variants, "/")
end

# Read the coordinates
coordinates = CSV.read("data/coordinates.tsv", DataFrame)

# Parse the coordinates
chr, start, stop = parse_coordinates(coordinates[!, :coordinates])
coordinates[!, :chr] = chr
coordinates[!, :start] = start
coordinates[!, :stop] = stop

V_prefix, V_suffix = find_affixes(Vs_long_updated, Vs_short_updated)
D_prefix, D_suffix = find_affixes(D_long_uncollapsed, D_short_uncollapsed)
# J_prefix, J_suffix = find_affixes(J_long, J_short)

V_affixes = unique(DataFrame(gene=allele_name2gene.(first.(collect(Vs_long_updated))), prefix_length=V_prefix, suffix_length=V_suffix))
D_affixes = unique(DataFrame(gene=allele_name2gene.(first.(collect(D_long_uncollapsed))), prefix_length=D_prefix, suffix_length=D_suffix))
#J_affixes = unique(DataFrame(gene=first.(split.(first.(collect(J_long)),"*")), prefix_length=J_prefix, suffix_length=J_suffix))

ighv = filter(x->startswith(x.gene,"IGHV"), coordinates)
ighd = filter(x->startswith(x.gene,"IGHD"), coordinates)
ighj = filter(x->startswith(x.gene,"IGHJ"), coordinates)

function join_with_duplicates(df, affixes)
    inner_result = innerjoin(df, affixes, on = :gene, makeunique = true)
    outer_result = outerjoin(df, affixes, on = :gene, makeunique = true)
    vcat(inner_result, outer_result[ismissing.(outer_result.gene), :])    
end

v_coord = join_with_duplicates(ighv, V_affixes)
d_coord = join_with_duplicates(ighd, D_affixes)

function deduplicate_by_length(df)
    # Group by gene and sort by prefix_length + suffix_length in descending order
    # Then take the first row for each group
    deduped = combine(groupby(df, :gene)) do group
        sort(group, [:prefix_length, :suffix_length], rev=false)[1:1, :]
    end
    
    # Calculate how many duplicates were removed
    removed = nrow(df) - nrow(deduped)
    if removed > 0
        println("Removed $removed duplicate entries")
    else
        println("No duplicates found")
    end
    
    return deduped
end

# Function to check for duplicates (your existing function)
function show_duplicates(df)
    fd = filter(x->x.count != 1, transform(groupby(df, :gene), nrow => :count))
    if nrow(fd) > 0
        println("The following genes have multiple entries:")
        println(fd)
    else
        println("No duplicates found")
    end
end

# Show and remove duplicates by taking longer coordinates for this gene
show_duplicates(v_coord)
show_duplicates(d_coord)
v_coord = deduplicate_by_length(v_coord)
d_coord = deduplicate_by_length(d_coord)

function update_coordinates!(df::DataFrame;
        chr_col::Symbol = :chr, 
        start_col::Symbol = :start, 
        stop_col::Symbol = :stop, 
        prefix_col::Symbol = :prefix_length, 
        suffix_col::Symbol = :suffix_length,
        old_coord_col::Symbol = :old_coordinates,
        new_coord_col::Symbol = :coordinates)

    new_coords = map(eachrow(df)) do row
    "$(row[chr_col]):$(row[start_col] - row[prefix_col])-$(row[stop_col] + row[suffix_col])"
    end

    if hasproperty(df, new_coord_col)
    rename!(df, new_coord_col => old_coord_col)
    end

    df[!, new_coord_col] = new_coords

    return df
end

# Update the coordinates
update_coordinates!(v_coord)
update_coordinates!(d_coord)

# Save the output for extended VDJ coordinates
required_columns = [:gene, :coordinates, :assembly]
updated_long_coordinats = sort(vcat(v_coord[:,required_columns], d_coord[:,required_columns], ighj[:,required_columns]),:gene)
CSV.write("data/coordinates-longVDJ.tsv", updated_long_coordinats , delim='\t')

# Runs for the paper
# julia --project=@. -e 'using Pkg; Pkg.instantiate(); include("src/IgSNPer.jl"); IgSNPer.julia_main()' -- -n 0 data/KIAVRA_24-9-24/KIAVRA/KI+1KGP-V-SHORT-uncollapsed.fasta data/coordinates.tsv data/KIAVRA_24-9-24/KI+1KGP-V-SHORT-uncollapsed-22-Oct-2024.tsv
