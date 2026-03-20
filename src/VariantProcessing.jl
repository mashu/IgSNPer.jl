"""
Variant processing: VCF record parsing, region scoring, and variant classification.

Merges the responsibilities of VariantRecords, SAMRecords, and VariantClassification
from the original codebase, removing dead code and clarifying the algorithm.
"""

using DataFrames
using VariantCallFormat
using XAM

export create_records, extract_sam_info, score_region, classify_variants

#==============================================================================#
# VCF → VariantRecord conversion
#==============================================================================#

"""
    create_records(vcf_records) -> Vector{VariantRecord}

Convert raw VCF records into typed VariantRecords, handling deletions.
"""
function create_records(vcf_records)
    map(vcf_records) do record
        ref = VCF.ref(record)
        alt = VCF.alt(record)
        pos = VCF.pos(record)
        info = VCF.hasinfo(record) ? Dict(VCF.info(record)) : Dict{String,String}()

        if get(info, "VC", "") == "DEL"
            ref, alt, pos = adjust_deletion(ref, alt, pos, info)
        end

        rsid = length(record.id) != 0 ? join(VCF.id(record), ';') : "NA"
        VariantRecord(rsid, ref, alt, info, pos)
    end
end

"""
    adjust_deletion(ref, alt, pos, info) -> (new_ref, new_alt, new_pos)

Adjust coordinates and alleles for deletion variants where ref is longer than alt.
"""
function adjust_deletion(ref, alt, pos, info)
    @info "Found deletion at position $pos for rs$(info["RS"])"
    gaps = [length(ref) - length(a) for a in alt]
    padded = rpad.(alt, length(ref), '-')
    trimmed_alt = [padded[i][end-gaps[i]+1:end] for i in eachindex(alt)]
    new_ref = ref[end-gaps[1]+1:end]
    offset = length(ref) - length(new_ref)
    (new_ref, trimmed_alt, pos + offset)
end

#==============================================================================#
# SAM record extraction
#==============================================================================#

"""
    extract_sam_info(sam_records) -> (sequences, positions, names)

Extract aligned sequences, start positions, and query names from SAM records.

Note: Only `names` is used by `score_region`. The `sequences` and `positions`
are returned for backward compatibility with tests but are not used in scoring.
"""
function extract_sam_info(sam_records)
    aligned_sequences = Vector{Vector{BioSequences.DNA}}()
    positions = Int[]
    names = String[]
    for record in sam_records
        push!(aligned_sequences, collect(SAM.sequence(record)))
        refname = SAM.hasrefname(record) ? SAM.refname(record) : "NA"
        coord = extract_coordinates(refname)
        start = coord === nothing ? 0 : coord[2]
        start == 0 && @warn "Unexpected reference name format: $refname"
        push!(positions, start)
        push!(names, SAM.tempname(record))
    end
    (aligned_sequences, positions, names)
end

#==============================================================================#
# Region scoring
#==============================================================================#

"""
    score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, gene_start;
                 threshold=0.0001) -> DataFrame

Score genomic regions by matching alignment variations against VCF records.

For each aligned query:
1. Look up the gene's genomic start position
2. For each variation in the alignment, search for matching VCF records
3. Classify each variation as common (known with high frequency) or unknown (rsUNK)

Returns a DataFrame with columns: allele_name, rsid, dbSNP, evidence, aln_pos,
genome_pos, query_variant, vcf_ref, vcf_alt, freq, aln_query, aln_ref
"""
function score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, gene_start;
                      threshold::Float64=0.0001,
                      dataset_thresholds::AbstractDict{<:AbstractString,<:Real}=Dict{String,Float64}(),
                      threshold_policy::ThresholdPolicy=build_threshold_policy(threshold, dataset_thresholds),
                      significance_mode::Symbol=:threshold,
                      dataset_weights::AbstractDict{<:AbstractString,<:Real}=Dict{String,Float64}())
    strategy = build_significance_strategy(
        significance_mode;
        threshold_policy=threshold_policy,
        dataset_weights=dataset_weights,
    )
    variant_records = create_records(vcf_records)
    _, _, aligned_names = extract_sam_info(sam_records)

    rows = NamedTuple[]

    for j in eachindex(sam_records)
        query_name = aligned_names[j]
        gene_name = first(split(query_name, "*"))
        genomic_start = gene_start[gene_name]

        if isempty(aln_pos[j])
            push!(rows, make_variant_row(
                query_name, "", "", "Assembly", 0, genomic_start,
                "", "", String[], [1.0], aln_query[j], aln_ref[j]))
            continue
        end

        for (var_pos, var_nt) in aln_pos[j]
            genomic_pos = genomic_start + var_pos - 1
            matching = filter(v -> v.pos == genomic_pos, variant_records)

            found = find_common_variant(matching, var_nt, var_pos, genomic_pos,
                                        strategy, query_name, aln_query[j], aln_ref[j])
            if found !== nothing
                push!(rows, found)
            else
                push!(rows, make_variant_row(
                    query_name, "rsUNK", "-", "-", var_pos, genomic_pos,
                    var_nt, "-", String[], [0.0], aln_query[j], aln_ref[j]))
            end
        end
    end

    DataFrame(rows)
end

function find_common_variant(vcf_vars, variant_nt, variant_pos, genomic_pos,
                             strategy::SignificanceStrategy, query_name, aln_query, aln_ref)
    for vcf_var in vcf_vars
        info = vcf_var.info
        (haskey(info, "FREQ") && haskey(info, "RS")) || continue

        groups = extract_groups_and_subgroups(info["FREQ"])
        dbsnp_build = get(info, "dbSNPBuildID", "")

        strategy_hit = evaluate_strategy(strategy, groups, vcf_var.ref, vcf_var.alt, variant_nt)
        if strategy_hit !== nothing
            evidence, evidence_ref, evidence_alt, evidence_freqs = strategy_hit
            return make_variant_row(
                query_name, "rs$(info["RS"])", dbsnp_build, evidence,
                variant_pos, genomic_pos, variant_nt, evidence_ref,
                evidence_alt, evidence_freqs, aln_query, aln_ref)
        end

        # COMMON flag fallback
        if haskey(info, "COMMON") && (variant_nt in vcf_var.alt || variant_nt == vcf_var.ref)
            return make_variant_row(
                query_name, "rs$(info["RS"])", dbsnp_build, "COMMON",
                variant_pos, genomic_pos, variant_nt, vcf_var.ref,
                vcf_var.alt, ones(length(vcf_var.alt) + 1), aln_query, aln_ref)
        end
    end
    nothing
end

"""
    make_variant_row(...) -> NamedTuple

Construct a standardized variant row for the results DataFrame.
"""
function make_variant_row(query_name, rsid, dbsnp_build, dataset,
                          variant_pos, genomic_pos, variant_nt, ref,
                          alt, freqs, aln_query, aln_ref)
    (allele_name=query_name, rsid=rsid, dbSNP=dbsnp_build, evidence=dataset,
     aln_pos=variant_pos, genome_pos=genomic_pos, query_variant=variant_nt,
     vcf_ref=ref, vcf_alt=alt, freq=freqs,
     aln_query=String(aln_query), aln_ref=String(aln_ref))
end

#==============================================================================#
# Variant classification
#==============================================================================#

"""
    classify_variants(variants_df; threshold=0.0001) -> DataFrame

Classify variants per allele as common or uncommon based on frequency evidence.

For each allele:
1. Group all variant records
2. For each position, check if any allele frequency exceeds threshold
3. Positions with common variants are removed from the uncommon set
4. Report counts and variant identifiers for both categories

Returns DataFrame with: allele_name, uncommon, uncommon_str, common, common_str
"""
function classify_variants(variants_df::DataFrame; threshold::Float64=0.0001,
                           dataset_thresholds::AbstractDict{<:AbstractString,<:Real}=Dict{String,Float64}(),
                           threshold_policy::ThresholdPolicy=build_threshold_policy(threshold, dataset_thresholds))
    isempty(variants_df) && return DataFrame(
        allele_name=String[],
        uncommon=Int[],
        uncommon_str=String[],
        common=Int[],
        common_str=String[],
    )

    results = NamedTuple[]

    for group in groupby(variants_df, :allele_name)
        uncommon = Dict{Int,String}()
        common = Dict{Int,String}()

        for row in eachrow(group)
            variant_id = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"
            alleles = [row.vcf_ref; row.vcf_alt...]
            for (v, c) in zip(alleles, row.freq)
                adj = threshold_for(threshold_policy, row.evidence)
                if v == row.query_variant && c >= adj
                    common[row.aln_pos] = variant_id
                else
                    uncommon[row.aln_pos] = variant_id
                end
            end
        end

        # Common variants take precedence
        for key in keys(common)
            delete!(uncommon, key)
        end

        push!(results, (
            allele_name = group.allele_name[1],
            uncommon = length(uncommon),
            uncommon_str = join(sort(collect(values(uncommon))), ";"),
            common = length(common),
            common_str = join(sort(collect(values(common))), ";"),
        ))
    end

    DataFrame(results)
end
