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
aln_name, aln_query, aln_ref, aln_pos = realign_to_reference(query_name, reference_name)


# Read SAM records890
sam_records = read_sam(sam_name)

# Read VCF records
vcf_records = read_vcf(vcf_name)

# Use custom records so gaps match dashes
vcf_records = create_records(vcf_records)

aligned_sequences, aligned_positions, aligned_names = extract_sam_info(sam_records)

for j in eachindex(sam_records)
end
j = 3
variants = aln_pos[j]
query_name = aligned_names[j]
@info "Query name $query_name"
genomic_position = aligned_positions[j]
for (variant_pos, variant_nt) in variants
end
variant_pos, variant_nt = first(variants)
vcf_vars = filter(x->x.pos == variant_pos + genomic_position-1, vcf_records)

for vcf_var in vcf_vars
    global ref = vcf_var.ref
    global alt = vcf_var.alt
    info = vcf_var.info
    if !haskey(info, "FREQ") || !haskey(info, "dbSNPBuildID") || !haskey(info, "RS")
        @warn "No required filed FREQ, dbSNPBuildID or RS for $(vcf_var.rsid) - skipping"
        continue
    end
    global groups = extract_groups_and_subgroups(info["FREQ"])
end


# function score_region(sam_name, vcf_name, aln_pos, aln_query, aln_ref)
#     # Read SAM records
#     sam_records = read_sam(sam_name)

#     # Read VCF records
#     vcf_records = read_vcf(vcf_name)

#     # Use custom records so gaps match dashes
#     vcf_records = create_records(vcf_records)

#     aligned_sequences = []
#     # Positions are genomic so repeated number for each allele of the same gene later we add alignment position to this
#     aligned_positions = []
#     aligned_names = []
#     for record in sam_records
#         push!(aligned_sequences, collect(SAM.sequence(record)))
#         _, start, stop = extract_coordinates(SAM.refname(record))
#         push!(aligned_positions, start)
#         push!(aligned_names, SAM.tempname(record))
#     end

#     variant_rows = []
#     for i in eachindex(positions)
#         variants = aln_pos[i]
#         query_name = sequence_names[i]
#         @info "Query name $query_name"
#         genomic_position = positions[i]
#         for (variant_pos, variant_nt) in variants
#             vcf_vars = filter(x->x.pos == variant_pos + genomic_position-1, vcf_records)
            allele_added = true
            for vcf_var in vcf_vars
                ref = vcf_var.ref
                alt = vcf_var.alt
                info = vcf_var.info
                if !haskey(info, "FREQ") || !haskey(info, "dbSNPBuildID") || !haskey(info, "RS")
                    continue
                end
                groups = extract_groups_and_subgroups(info["FREQ"])
                # Note 1: Sometimes we have a 1000G data but variant is present only in gnomAD
                if haskey(groups, "1000Genomes") && has_common!(groups["1000Genomes"], ref, alt, variant_nt)
                    push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "1000Genomes", variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, groups["1000Genomes"], String(aln_query[i]), String(aln_ref[i])))
                    allele_added = false
                    break
                end
                if haskey(groups, "GnomAD") && has_common!(groups["GnomAD"], ref, alt, variant_nt)
                    push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "GnomAD", variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, groups["GnomAD"], String(aln_query[i]), String(aln_ref[i])))
                    allele_added = false
                    break
                elseif haskey(groups, "ExAC") && has_common!(groups["ExAC"], ref, alt, variant_nt)
                    push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "ExAC", variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, groups["ExAC"], String(aln_query[i]), String(aln_ref[i])))
                    allele_added = false
                    break
                elseif haskey(groups, "TOPMED") && has_common!(groups["TOPMED"], ref, alt, variant_nt)
                    push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "TOPMED", variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, groups["TOPMED"], String(aln_query[i]), String(aln_ref[i])))
                    allele_added = false
                    break
                elseif haskey(groups, "TOMMO") && has_common!(groups["TOMMO"], ref, alt, variant_nt)
                    push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "TOMMO", variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, groups["TOMMO"], String(aln_query[i]), String(aln_ref[i])))
                    allele_added = false
                    break
                elseif haskey(groups, "dbGaP_PopFreq") && has_common!(groups["dbGaP_PopFreq"], ref, alt, variant_nt)
                    push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "dbGaP_PopFreq", variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt, groups["dbGaP_PopFreq"], String(aln_query[i]), String(aln_ref[i])))
                    allele_added = false
                    break
                elseif allele_added
                    @warn "No allowed dataset for $(info["RS"])"
                    push!(variant_rows, (query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "-", variant_pos, variant_pos + genomic_position-1, variant_nt, ref, alt,repeat([0.0],length(alt)+1), String(aln_query[i]), String(aln_ref[i])))
                    allele_added = false
                    break
                end
            end
#             # Skip if allele_added has been set
#             if allele_added
#                 continue
#             end
#             # What if there are no SNPs for this position
#             push!(variant_rows, (query_name, "rsUNK", "-", "-", variant_pos, variant_pos + genomic_position-1, variant_nt, "-", "-", [0.0], String(aln_query[i]), String(aln_ref[i])))

#         end
#         # What if allele is exact same as on the reference
#         if length(variants) == 0
#             push!(variant_rows, (query_name, "", "", "Assembly", 0, genomic_position-1, "", "", "", [1.0], String(aln_query[i]), String(aln_ref[i])))
#         end
#     end
#     var_df = DataFrame(variant_rows, ["allele_name","rsid","dbSNP", "evidence", "aln_pos","genome_pos","query_variant","vcf_ref","vcf_alt","freq","aln_query","aln_ref"])
#     return var_df
# end

#scored = score_region(sam_name, vcf_name, aln_pos, aln_query, aln_ref)


# Path: src/IgSNPer.jl