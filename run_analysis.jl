#
# This script is not the part of regular IgSNPer.jl package. 
# It is a script that uses the IgSNPer.jl package to perform the analysis of the V and DJ regions of the IgH locus for the manuscript.
#
include("src/IgSNPer.jl")
using .IgSNPer
using FASTX
using CSV
using DataFrames
using BioAlignments
using BioSequences
using VariantCallFormat
using CodecZlib
using XAM
using JSON
using CSV
using ArgParse
using Random

json_data = load_json_file("mapping.json")
input_fasta = "data/V_APRIL_15.fasta"
#input_fasta = "data/DJ_APRIL_17.fasta"
input_tsv = "data/coordinates_april17.tsv.csv"
output_tsv = "V_APRIL_15+IMGT.tsv"
#output_tsv = "DJ_APRIL_17.tsv"

threshold = 0.0001
mutations = 6

IMGT = read_fasta("/home/mateusz/Downloads/IMGT_EXCL_FOR_SNYPER.fasta")
IMGT = map(x->("$(x[1])_IMGT", x[2]), IMGT)

# Usage
query = read_fasta(input_fasta)
mutated_sequences = 5
new_query = Vector{Tuple{String, String}}()
if (mutations > 0) && (mutated_sequences > 0)
    query_mut = query[rand(1:length(query), mutated_sequences)]
    for (name, seq) in query_mut
        @info "Mutating sequence $name x $mutations times..."
        mutated_seq = mutate_sequence(seq, mutations)
        name = name * "_MUT_$(cigar_like(mutated_seq, seq))"
        push!(query, (name, mutated_seq))
    end
end
query = vcat(query, IMGT)
coordinates = read_tsv(input_tsv)
chromosomes, start_coords, stop_coords = extract_coordinates(String.(coordinates.coordinates))
coordinates[!, :chromosome] = chromosomes
coordinates[!, :start_coord] = start_coords
coordinates[!, :stop_coord] = stop_coords
start_coords = Dict(eachrow(coordinates[:,[:gene,:start_coord]]))

df_joined = join_and_report_missing(coordinates, query)
grouped = groupby(df_joined, [:assembly, :chromosome, :start_coord, :stop_coord, :gene])
grouped_keys = keys(grouped)
grouped_scores = []
for i in eachindex(grouped_keys)
    key = grouped_keys[i]
    if ismissing(key.assembly) 
        @info "No assembly for $key - skipping"
        continue
    end
    group = grouped[key]
    @info "Subsetting region for $(key.gene)..."
    group_name = "$(key.gene)_group.tsv"
    CSV.write(group_name, group, delim='\t')
    reference_name = "$(key.gene)_reference.fa"
    query_name = "$(key.gene)_query.fa"
    variants_name = "$(key.gene)_variants.tsv"
    vcf_name, sam_name = vcf_region(group, key, json_data)
    aln_name, aln_query, aln_ref, aln_pos = realign_to_reference(query_name, reference_name)
    sam_records = read_sam(sam_name)
    vcf_records = read_vcf(vcf_name)
    scored = score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, start_coords)
    push!(grouped_scores, scored)
    #break
    CSV.write(variants_name, scored, delim='\t')
end
all_variants_df = vcat(grouped_scores...)
transform!(all_variants_df, :allele_name => ByRow(x -> split(x, '*')[1]) => :gene)

common_rows = []
for group in groupby(all_variants_df, :allele_name)
    uncommons = Dict{Int, String}()
    commons = Dict{Int, String}()
    for row in eachrow(group)
        for (v, c) in zip([row.vcf_ref, row.vcf_alt...], row.freq)
            if ((v == row.query_variant) && (c > threshold))
                 # Only one SNP per position when dececided if its common or uncommon
                if !haskey(commons, row.aln_pos)
                    commons[row.aln_pos] = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"
                end
            else#if (v == row.query_variant)
                # Only one SNP per position when dececided if its common or uncommon
                if !haskey(uncommons, row.aln_pos)
                    uncommons[row.aln_pos] = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"
                end
            end
        end
    end
    # Sort
    uncommons = sort(uncommons)
    commons = sort(commons)
    # Filter out common variants if they end-up in both categories
    remove_common_keys!(uncommons, commons)
    # Join the results
    uncommons_str = join(values(uncommons),";")
    uncommon_length = length(uncommons)
    commons_str = join(values(commons),';')
    push!(common_rows, (group.allele_name[1], uncommon_length, uncommons_str, length(commons), commons_str))
end
common_df = DataFrame(common_rows,[:allele_name, :uncommon, :uncommon_str, :common,:common_str])
CSV.write(output_tsv, common_df, delim='\t')


