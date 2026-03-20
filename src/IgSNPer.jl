"""
    IgSNPer

Map single nucleotide polymorphisms (SNPs) from GRCh37/GRCh38 human genome
assemblies to gene sequences. Identifies common and uncommon genetic variants
using dbSNP VCF files.

## Pipeline Overview
1. Load query sequences and genomic coordinates
2. Optionally mutate sequences for benchmarking
3. Per gene group (parallel via SimplePipelines):
   a. Extract reference from genome assembly (samtools)
   b. Align queries to reference (bwa)
   c. Extract VCF variants for the region (bcftools)
   d. Realign with Smith-Waterman and score variants
4. Classify variants as common/uncommon based on population frequencies
5. Write final report
"""
module IgSNPer

using FASTX
using CSV
using DataFrames
using BioAlignments
using BioSequences
using VariantCallFormat
using CodecZlib
using XAM
using JSON
using ArgParse
using Random
using SimplePipelines
using PrecompileTools

# Source files (order matters: Types → FileIO → SequenceOps → FrequencyAnalysis → VariantProcessing → Pipeline)
include("Types.jl")
include("FileIO.jl")
include("SequenceOps.jl")
include("FrequencyAnalysis.jl")
include("VariantProcessing.jl")
include("Pipeline.jl")

# Re-export public API
export VariantRecord, extract_coordinates, query_to_df, join_and_report_missing
export read_sequence_file, read_coordinates_file, read_alignment_file
export read_variants_file, load_config, extract_sam_info
export mutate_sequence, cigar_like, realign_to_reference, exclude_ranges, ins2nt
export extract_groups_and_subgroups, has_common, adjust_threshold
export create_records, score_region, classify_variants
export build_gene_pipeline, process_gene_group, check_tools

"""
    parse_commandline(args) -> Dict

Parse command-line arguments for IgSNPer.
"""
function parse_commandline(args)
    s = ArgParseSettings(
        description = "Map SNPs from GRCh37/GRCh38 assemblies to query gene sequences.",
        epilog = "Example: igsnper input.fa coordinates.tsv output.tsv --json mapping.json",
    )
    @add_arg_table! s begin
        "fasta"
            help = "FASTA file with query sequences"
            required = true
            arg_type = String
        "tsv"
            help = "TSV file with coordinates for genes"
            required = true
            arg_type = String
        "output"
            help = "TSV file to save results to"
            required = true
            arg_type = String
        "--json"
            help = "JSON file with assembly file mapping"
            default = "mapping.json"
            arg_type = String
        "--frequency", "-f"
            help = "Minimum base frequency for a variant to be considered common"
            default = 0.0001
            arg_type = Float64
        "--num_mutations", "-n"
            help = "Number of mutations to introduce in query sequences"
            arg_type = Int
            default = 0
        "--aggtsv", "-a"
            help = "Save aggregated TSV variant data for all alleles"
            arg_type = String
        "--run-dir", "-r"
            help = "Directory for intermediate pipeline outputs"
            arg_type = String
            default = "run"
        "--significance-mode"
            help = "Variant significance mode: threshold (per dataset) or weighted (combined evidence)"
            arg_type = String
            default = "threshold"
    end
    parsed = parse_args(args, s)
    validate_parsed_args(parsed)
    parsed
end

"""
    validate_parsed_args(parsed)

Validate parsed command-line arguments and throw `ArgumentError` on invalid values.
"""
function validate_parsed_args(parsed::AbstractDict)
    freq = parsed["frequency"]
    (0.0 <= freq <= 1.0) || throw(ArgumentError("`--frequency` must be between 0.0 and 1.0, got $freq"))

    num_mutations = parsed["num_mutations"]
    num_mutations >= 0 || throw(ArgumentError("`--num_mutations` must be non-negative, got $num_mutations"))

    run_dir = parsed["run-dir"]
    isempty(strip(run_dir)) && throw(ArgumentError("`--run-dir` must not be empty"))

    mode = parsed["significance-mode"]
    (mode == "threshold" || mode == "weighted") || throw(ArgumentError(
        "`--significance-mode` must be either `threshold` or `weighted`, got $mode"))
end

function read_dataset_thresholds(config::AbstractDict)
    source = get(config, "dataset_thresholds", Dict{String,Any}())
    Dict{String,Float64}(String(k) => Float64(v) for (k, v) in pairs(source))
end

function read_dataset_weights(config::AbstractDict)
    source = get(config, "dataset_weights", Dict{String,Any}())
    Dict{String,Float64}(String(k) => Float64(v) for (k, v) in pairs(source))
end

function read_allele_gene_aliases(config::AbstractDict)
    source = get(config, "allele_gene_aliases", Dict{String,Any}())
    Dict{String,String}(String(k) => String(v) for (k, v) in pairs(source))
end

function strip_sample_suffix(allele_name::AbstractString)
    replace(allele_name, r"_S\d+$" => "")
end

function remap_query_alleles(query::AbstractVector{<:Tuple{String,String}},
                             allele_gene_aliases::AbstractDict{<:AbstractString,<:AbstractString})
    remapped = Tuple{String,String}[]
    for (name, seq) in query
        allele_parts = split(name, '*', limit=2)
        length(allele_parts) == 2 || throw(ArgumentError("Invalid allele name without '*': $name"))
        source_gene = allele_parts[1]
        suffix = allele_parts[2]
        canonical_name = strip_sample_suffix(name)
        mapped_gene = if haskey(allele_gene_aliases, name)
            allele_gene_aliases[name]
        elseif haskey(allele_gene_aliases, canonical_name)
            allele_gene_aliases[canonical_name]
        else
            source_gene
        end
        push!(remapped, ("$(mapped_gene)*$(suffix)", seq))
    end
    remapped
end

"""
    generate_mutants(query) -> Vector{Tuple{String, String}}

Generate one mutant per query sequence, grouped by gene.
Returns mutant (name, sequence) pairs with CIGAR-like suffix in the name.
"""
function generate_mutants(query::AbstractVector{<:Tuple{String,String}}, num_mutations::Int)
    num_mutations <= 0 && return Tuple{String,String}[]

    mutants = Tuple{String,String}[]

    # Group sequences by gene
    gene_groups = Dict{String, Vector{Tuple{String,String}}}()
    for (name, seq) in query
        gene = first(split(name, '*'))
        seqs = get!(gene_groups, gene) do
            Tuple{String,String}[]
        end
        push!(seqs, (name, seq))
    end

    for (gene, sequences) in gene_groups
        for (name, seq) in sequences
            @info "Mutating sequence $name (gene $gene) x $num_mutations times..."
            mutated = mutate_sequence(seq, num_mutations)
            new_name = name * "_MUT_$(cigar_like(mutated, seq))"
            push!(mutants, (new_name, mutated))
        end
    end

    mutants
end

"""
    prepare_coordinates(coordinates_df) -> (DataFrame, Dict)

Parse coordinate strings and add chromosome/start/stop columns.
Returns updated DataFrame and gene→start_coord mapping.
"""
function prepare_coordinates(coordinates_df::DataFrame)
    chromosomes, starts, stops = extract_coordinates(String.(coordinates_df.coordinates))
    coordinates_df[!, :chromosome] = chromosomes
    coordinates_df[!, :start_coord] = starts
    coordinates_df[!, :stop_coord] = stops
    gene_starts = Dict(row.gene => row.start_coord for row in eachrow(coordinates_df[:, [:gene, :start_coord]]))
    (coordinates_df, gene_starts)
end

"""
    real_main(args=[])

Main entry point for IgSNPer analysis.
"""
function real_main(args=[])
    parsed = parse_commandline(args)
    config = load_config(parsed["json"])
    threshold = parsed["frequency"]
    num_mutations = parsed["num_mutations"]
    dataset_thresholds = read_dataset_thresholds(config)
    dataset_weights = read_dataset_weights(config)
    allele_gene_aliases = read_allele_gene_aliases(config)
    significance_mode = Symbol(parsed["significance-mode"])

    run_dir = parsed["run-dir"]
    mkpath(run_dir)

    # Load input data
    query = read_sequence_file(parsed["fasta"])
    isempty(query) && error("No sequences found in input FASTA file: $(parsed["fasta"])")
    query = remap_query_alleles(query, allele_gene_aliases)

    # Generate and append mutants
    mutants = generate_mutants(query, num_mutations)
    isempty(mutants) || append!(query, mutants)

    # Prepare coordinates
    coordinates = read_coordinates_file(parsed["tsv"])
    coordinates, gene_starts = prepare_coordinates(coordinates)

    # Join and group
    df_joined = join_and_report_missing(coordinates, query)
    grouped = groupby(df_joined, [:assembly, :chromosome, :start_coord, :stop_coord, :gene])

    # Process each gene group
    all_scores = DataFrame[]
    for key in keys(grouped)
        ismissing(key.assembly) && (@info "No assembly for $key — skipping"; continue)

        group = grouped[key]
        group_tsv = joinpath(run_dir, "$(key.gene)_group.tsv")
        CSV.write(group_tsv, group, delim='\t')

        scored = process_gene_group(group, key, config, gene_starts, threshold,
                                    run_dir=run_dir,
                                    dataset_thresholds=dataset_thresholds,
                                    significance_mode=significance_mode,
                                    dataset_weights=dataset_weights)
        push!(all_scores, scored)
    end

    all_variants = vcat(all_scores...)
    transform!(all_variants, :allele_name => ByRow(x -> first(split(x, '*'))) => :gene)

    # Optionally write aggregated variants
    agg_tsv = parsed["aggtsv"]
    if agg_tsv !== nothing
        @info "Writing aggregated variants to $agg_tsv"
        CSV.write(agg_tsv, all_variants, delim='\t')
    end

    # Classify and write final output
    common_df = classify_variants(all_variants, threshold=threshold, dataset_thresholds=dataset_thresholds)
    sort!(common_df, :uncommon, rev=true)
    output_tsv = parsed["output"]
    @info "Writing output to $output_tsv"
    CSV.write(output_tsv, common_df, delim='\t')
end

"""
    julia_main() -> Cint

Entry point for compiled binary. Returns 0 on success, 1 on failure.
"""
function julia_main()::Cint
    real_main(ARGS)
    return 0
end

include("PrecompileWorkload.jl")

end # module
