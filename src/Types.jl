module Types
    using DataFrames

    export VariantRecord, Coordinates
    export extract_coordinates, query_to_df, join_and_report_missing

    """
    Represents a variant record with associated information
    """
    struct VariantRecord
        rsid::String
        ref::String
        alt::Vector{String}
        info::Dict{String, String}
        pos::Int
    end

    """
    Represents genomic coordinates with assembly information
    """
    struct Coordinates
        assembly::String
        chromosome::String
        start_pos::Int
        end_pos::Int
        gene::String
    end

    """
    Create Coordinates from a string in format "chr:start-end"
    """
    function Coordinates(region_str::AbstractString, assembly::String, gene::String)
        pattern = r"(.+):(\d+)-(\d+)"
        m = match(pattern, region_str)

        if m === nothing
            throw(ArgumentError("Invalid region format: $region_str. Expected format: chr:start-end"))
        end

        chromosome = m.captures[1]
        start_pos = parse(Int, m.captures[2])
        end_pos = parse(Int, m.captures[3])

        return Coordinates(assembly, chromosome, start_pos, end_pos, gene)
    end

    """
    Extract coordinates from a vector of region strings
    Returns vectors of chromosome names, start and stop coordinates
    """
    function extract_coordinates(coordinates::Vector{String})
        chromosomes = String[]
        start_coords = Int[]
        stop_coords = Int[]

        for region_str in coordinates
            coord = extract_coordinates(region_str)
            coord === nothing && continue

            push!(chromosomes, coord[1])
            push!(start_coords, coord[2])
            push!(stop_coords, coord[3])
        end

        return chromosomes, start_coords, stop_coords
    end

    """
    Extract coordinates from a single region string
    Returns tuple of (chromosome, start, stop) or nothing if invalid format
    """
    function extract_coordinates(region_str::AbstractString)
        pattern = r"(.+):(\d+)-(\d+)"
        m = match(pattern, region_str)

        if m === nothing
            return nothing
        end

        chromosome = m.captures[1]
        start_coord = parse(Int, m.captures[2])
        stop_coord = parse(Int, m.captures[3])

        return chromosome, start_coord, stop_coord
    end

    """
    Convert alleles and sequences to DataFrame
    """
    function query_to_df(alleles, sequences)
        genes = [split(allele, '*')[1] for allele in alleles]
        return DataFrame(
            allele = alleles,
            sequence = sequences,
            gene = genes
        )
    end

    """
    Join coordinates with query data and report any missing genes
    """
    function join_and_report_missing(coordinates::DataFrame, query::Vector{Tuple{String, String}})
        query_df = query_to_df(first.(query), last.(query))
        joined = sort(rightjoin(coordinates, query_df, on=:gene), :gene)

        not_found = filter(row -> ismissing(row.coordinates), joined)

        if nrow(not_found) > 0
            missing_genes = join(unique(not_found.gene), ", ")
            @warn "The following genes present in query were not found in coordinates:"
            @warn missing_genes
        else
            @info "All genes present in query were found in coordinates."
        end

        return joined
    end

    # Helper functions for VariantRecord
    function Base.show(io::IO, vr::VariantRecord)
        print(io, "VariantRecord(rsid=$(vr.rsid), ref=$(vr.ref), alt=$(vr.alt), pos=$(vr.pos))")
    end

    function Base.:(==)(a::VariantRecord, b::VariantRecord)
        return a.rsid == b.rsid &&
               a.ref == b.ref &&
               a.alt == b.alt &&
               a.pos == b.pos &&
               a.info == b.info
    end
end