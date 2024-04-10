using Revise
include("IgSNPer.jl")
using .IgSNPer
using CSV
using DataFrames

input_fasta = "data/IGHV.fa"
input_tsv = "data/coordinates.tsv"

query = read_fasta(input_fasta)
coordinates = read_tsv(input_tsv)
chromosomes, start_coords, stop_coords = extract_coordinates(String.(coordinates.coordinates))
coordinates[!, :chromosome] = chromosomes
coordinates[!, :start_coord] = start_coords
coordinates[!, :stop_coord] = stop_coords

df = query_to_df(first.(query), last.(query))
df_joined = join_and_report_missing(coordinates, query)
CSV.write("01-coordinates_with_alleles.csv", df_joined, delim='\t')

grouped = groupby(df_joined, [:assembly, :chromosome, :start_coord, :stop_coord, :gene])
grouped_keys = keys(grouped)
grouped_scores = []
for i in eachindex(grouped_keys)
end
i = 1

key = grouped_keys[i]
#if ismissing(key.assembly) 
#    @info "No assembly for $key - skipping"
#    continue
#end
global group = grouped[key]
@info "Subsetting region for $(key.gene)..."
reference_name = "$(key.gene)_reference.fa"
query_name = "$(key.gene)_query.fa" 
vcf_name, sam_name = vcf_region(group, key)
realign_to_reference(query_name, reference_name)

# Path: src/IgSNPer.jl