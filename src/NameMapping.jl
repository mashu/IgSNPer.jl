"""
Name mapping strategies for harmonizing FASTA allele identifiers.
"""

export NameMapper, IdentityNameMapper, AlleleAliasNameMapper
export build_name_mapper, map_query_alleles, remap_query_alleles

abstract type NameMapper end

struct IdentityNameMapper <: NameMapper end

struct AlleleAliasNameMapper{T<:AbstractDict{<:AbstractString,<:AbstractString}} <: NameMapper
    allele_gene_aliases::T
end

strip_sample_suffix(allele_name::AbstractString) = replace(allele_name, r"_S\d+$" => "")

map_query_alleles(::IdentityNameMapper, query::AbstractVector{<:Tuple{String,String}}) = query

function map_query_alleles(mapper::AlleleAliasNameMapper, query::AbstractVector{<:Tuple{String,String}})
    remapped = Tuple{String,String}[]
    for (name, seq) in query
        allele_parts = split(name, '*', limit=2)
        length(allele_parts) == 2 || throw(ArgumentError("Invalid allele name without '*': $name"))
        source_gene = allele_parts[1]
        suffix = allele_parts[2]
        canonical_name = strip_sample_suffix(name)
        mapped_gene = if haskey(mapper.allele_gene_aliases, name)
            mapper.allele_gene_aliases[name]
        elseif haskey(mapper.allele_gene_aliases, canonical_name)
            mapper.allele_gene_aliases[canonical_name]
        else
            source_gene
        end
        push!(remapped, ("$(mapped_gene)*$(suffix)", seq))
    end
    remapped
end

function build_name_mapper(config::AbstractDict)
    source = get(config, "allele_gene_aliases", Dict{String,Any}())
    aliases = Dict{String,String}(String(k) => String(v) for (k, v) in pairs(source))
    isempty(aliases) ? IdentityNameMapper() : AlleleAliasNameMapper(aliases)
end

function remap_query_alleles(query::AbstractVector{<:Tuple{String,String}},
                             allele_gene_aliases::AbstractDict{<:AbstractString,<:AbstractString})
    mapper = AlleleAliasNameMapper(allele_gene_aliases)
    map_query_alleles(mapper, query)
end
