using Revise
include("IgSNPer.jl")
using .IgSNPer
using CSV
using DataFrames
using XAM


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
    vcf_name, sam_name = vcf_region(group, key)
    aln_name, aln_query, aln_ref, aln_pos = realign_to_reference(query_name, reference_name)
    sam_records = read_sam(sam_name)
    vcf_records = read_vcf(vcf_name)
    scored = score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref)
    push!(grouped_scores, scored)
    CSV.write(variants_name, scored, delim='\t')
    # Verified that SNP positions are correct for 
    # 85 106641645 rs368426916 IGHV1-18*01_S2706
    # 201 106641761 rs72695948 IGHV1-18*04
    # Checking 85 why it's UNK, I see rs368426916
    # Which is
    # NC_000014.8	106641645	rs368426916	G	A,C,T	.	.	RS=368426916;dbSNPBuildID=138;SSR=0;VC=SNV;GNO;FREQ=ExAC:1,1.659e-05,.,.|GoESP:0.9999,7.842e-05,.,.|TOPMED:1,7.556e-06,.,.|dbGaP_PopFreq:1,0,0,.
    # Ref is G, sequence has A, but frequencis in the file are below the threshold
    #break
end
all_variants_df = vcat(grouped_scores...)

# Path: src/IgSNPer.jl
