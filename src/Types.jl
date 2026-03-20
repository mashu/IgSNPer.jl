"""
Core types for IgSNPer: VariantRecord, coordinate extraction, query-DataFrame joining.
"""

using DataFrames

export VariantRecord, extract_coordinates, query_to_df, join_and_report_missing

"""
    VariantRecord{I}

A parsed VCF variant with position, alleles, and info fields.
"""
struct VariantRecord{I<:AbstractDict}
    rsid::String
    ref::String
    alt::Vector{String}
    info::I
    pos::Int
end

"""
    extract_coordinates(region_str) -> (chromosome, start, stop)

Parse a genomic region string "chr:start-stop" into components.
Returns `nothing` for invalid format.
"""
function extract_coordinates(region_str::AbstractString)
    m = match(r"(.+):(\d+)-(\d+)", region_str)
    m === nothing && return nothing
    (m.captures[1], parse(Int, m.captures[2]), parse(Int, m.captures[3]))
end

"""
    extract_coordinates(regions::Vector{String}) -> (chromosomes, starts, stops)

Vectorized coordinate extraction.
"""
function extract_coordinates(regions::AbstractVector{<:AbstractString})
    chromosomes = String[]
    starts = Int[]
    stops = Int[]
    for region in regions
        coord = extract_coordinates(region)
        coord === nothing && continue
        push!(chromosomes, coord[1])
        push!(starts, coord[2])
        push!(stops, coord[3])
    end
    (chromosomes, starts, stops)
end

"""
    query_to_df(alleles, sequences) -> DataFrame

Convert allele names and sequences into a DataFrame with gene column.
"""
function query_to_df(alleles, sequences)
    genes = [first(split(a, '*')) for a in alleles]
    DataFrame(allele=alleles, sequence=sequences, gene=genes)
end

"""
    join_and_report_missing(coordinates, query) -> DataFrame

Right-join coordinates with query sequences on gene name.
Warns about genes in query but missing from coordinates.
"""
function join_and_report_missing(coordinates::DataFrame, query::AbstractVector{<:Tuple{String,String}})
    query_df = query_to_df(first.(query), last.(query))
    joined = sort(rightjoin(coordinates, query_df, on=:gene), :gene)
    not_found = filter(row -> ismissing(row.coordinates), joined)
    if nrow(not_found) > 0
        missing_genes = join(unique(not_found.gene), ", ")
        @warn "Genes in query but not in coordinates: $missing_genes"
    else
        @info "All query genes found in coordinates."
    end
    joined
end
