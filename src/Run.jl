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
    global vcf_records = read_vcf(vcf_name)
    global scored = score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref)
    push!(grouped_scores, scored)
    CSV.write(variants_name, scored, delim='\t')
    # Verified that SNP positions are correct for 
    # 85 106641645 rs368426916 IGHV1-18*01_S2706
    # 201 106641761 rs72695948 IGHV1-18*04
    # Checking 85 why it's UNK, I see rs368426916
    # Which is
    # NC_000014.8	106641645	rs368426916	G	A,C,T	.	.	RS=368426916;dbSNPBuildID=138;SSR=0;VC=SNV;GNO;FREQ=ExAC:1,1.659e-05,.,.|GoESP:0.9999,7.842e-05,.,.|TOPMED:1,7.556e-06,.,.|dbGaP_PopFreq:1,0,0,.
    # Ref is G, sequence has A, but frequencis in the file are below the threshold

    # Verified single deletions for rs200990416 in IGHV3-49*04_S4009 at position aln=77, genome=107013012
    # Additional code handles only VC=DEL but not INDELs
end
all_variants_df = vcat(grouped_scores...)
transform!(all_variants_df, :allele_name => ByRow(x -> split(x, '*')[1]) => :gene)
all_variants_df_filtered = filter(x->(x.query_variant == x.vcf_ref) || any(contains.(x.vcf_alt, x.query_variant)) || (x.rsid == "rsUNK") || (x.rsid == ""), all_variants_df)

for group in groupby(all_variants_df, :allele_name)
    global grp = group
    if first(unique(grp.rsid)) == "rs200990416"
        break
    end
end
row = first(grp)
uncommons = Dict{Int, String}()
commons = Dict{Int, String}()
for (v, c) in zip([row.vcf_ref, row.vcf_alt...], row.freq)
    if ((v == row.query_variant) && (c >= 0.0001))
         # Already one SNP per position when dececided if its common or uncommon
         if !haskey(commons, row.aln_pos)
            commons[row.aln_pos] = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"
        end
    elseif (v == row.query_variant)
        # Already one SNP per position when dececided if its common or uncommon
        if !haskey(uncommons, row.aln_pos)
            uncommons[row.aln_pos] = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"
        end               
    end
end 
# for (v, c) in zip([row.vcf_ref, row.vcf_alt...], row.freq)
#     @info v, c
# end

common_rows = []
for group in groupby(all_variants_df, :allele_name)
    global grp = group
    uncommons = Dict{Int, String}()
    commons = Dict{Int, String}()
    for row in eachrow(grp)
        for (v, c) in zip([row.vcf_ref, row.vcf_alt...], row.freq)
            if ((v == row.query_variant) && (c > 0.0001))
                 # Already one SNP per position when dececided if its common or uncommon
                 if !haskey(commons, row.aln_pos)
                    commons[row.aln_pos] = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"
                end
            else#if (v == row.query_variant)
                # Already one SNP per position when dececided if its common or uncommon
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
    #@info "Uncommon variants for $(group.allele_name[1]): $(length(uncommons)), $(uncommons_str), common: $(length(commons)), $commons_str"
    push!(common_rows, (group.allele_name[1], uncommon_length, uncommons_str, length(commons), commons_str))
end
common_df = DataFrame(common_rows,[:allele_name, :uncommon, :uncommon_str, :common,:common_str])
CSV.write("common_variants.tsv", common_df, delim='\t')
# Path: src/IgSNPer.jl

