module VariantClassification
    using DataFrames
    using ..FrequencyAnalysis
    using ..VariantRecords
    using ..SAMRecords

    export score_region, classify_variants

    struct VariantInfo
        query_name::String
        rsid::String
        dbsnp_build::String
        dataset::String
        variant_pos::Int
        genomic_position::Int
        variant_nt::String
        ref::String
        alt::Vector{String}
        frequencies::Vector{Float64}
        alignment_query::String
        alignment_ref::String
    end

    struct VariantGroup
        allele_name::String
        uncommon_variants::Dict{Int, String}
        common_variants::Dict{Int, String}
    end

    # const DATASET_PRIORITIES = [
    #     "dbGaP_PopFreq", "ExAC", "TOPMED", "TOMMO",
    #     "KOREAN", "GnomAD", "1000Genomes"
    # ]
    const DATASET_PRIORITIES = [
        "dbGaP_PopFreq", "ExAC", "TOPMED", "TOMMO",
        "KOREAN","GoESP"
    ]

    """
    Creates a variant info object from raw data
    """
    function create_variant_info(query_name::String, rsid::String, dbsnp_build::String,
                               dataset::String, variant_pos::Int, genomic_position::Int,
                               variant_nt::String, ref::String, alt::Vector{String},
                               freqs::Vector{Float64}, aln_query::String, aln_ref::String)
        VariantInfo(query_name, rsid, dbsnp_build, dataset, variant_pos, genomic_position,
                   variant_nt, ref, alt, freqs, String(aln_query), String(aln_ref))
    end

    """
    Process a single variant record
    Returns either a common variant with its actual rsID or nothing,
    allowing the calling function to handle uncommon variants uniformly with rsUNK
    """
    function process_variant_record(vcf_var, variant_nt::String, variant_pos::Int,
                                  genomic_position::Int, threshold::Float64,
                                  query_name::String, aln_query::String, aln_ref::String)
        info = vcf_var.info

        if !haskey(info, "FREQ") || !haskey(info, "RS")
            @warn "Missing FREQ or RS for $(vcf_var.rsid) at $(vcf_var.pos) - skipping"
            return nothing
        end

        groups = FrequencyAnalysis.extract_groups_and_subgroups(info["FREQ"])
        dbsnp_build = get(info, "dbSNPBuildID", "")

        # Only return variants that exceed the frequency threshold
        for dataset in DATASET_PRIORITIES
            if !haskey(groups, dataset)
                continue
            end

            adjusted_threshold = FrequencyAnalysis.adjust_threshold(threshold, dataset)
            freqs = groups[dataset]

            if FrequencyAnalysis.has_common(freqs, vcf_var.ref, vcf_var.alt, variant_nt,
                                          threshold=adjusted_threshold)
                return create_variant_info(
                    query_name, "rs$(info["RS"])", dbsnp_build, dataset,
                    variant_pos, genomic_position, variant_nt, vcf_var.ref,
                    vcf_var.alt, freqs, aln_query, aln_ref
                )
            end
        end

        # Handle COMMON flag as special case
        if haskey(info, "COMMON")
            # Check if the variant type matches before accepting it
            if variant_nt in vcf_var.alt || variant_nt == vcf_var.ref
                return create_variant_info(
                    query_name, "rs$(info["RS"])", dbsnp_build, "COMMON",
                    variant_pos, genomic_position, variant_nt, vcf_var.ref,
                    vcf_var.alt, ones(length(vcf_var.alt)+1), aln_query, aln_ref
                )
            end
        end

        return nothing
    end

    """
    Create a standard rsUNK variant info record
    """
    function create_unknown_variant(query_name::String, variant_pos::Int, genomic_position::Int,
                                  variant_nt::String, aln_query::String, aln_ref::String)
        create_variant_info(
            query_name, "rsUNK", "-", "-", variant_pos, genomic_position,
            variant_nt, "-", String[], [0.0], aln_query, aln_ref
        )
    end

    """
    Score genomic regions based on variants
    """
    function score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, gene_start;
                         threshold::Float64=0.0001)
        variant_records = VariantRecords.create_records(vcf_records)
        aligned_sequences, aligned_positions, aligned_names = SAMRecords.extract_sam_info(sam_records)

        results = []

        for j in eachindex(sam_records)
            query_name = aligned_names[j]
            gene_name = first(split(query_name, "*"))
            genomic_position = gene_start[gene_name]

            if isempty(aln_pos[j])
                push!(results, create_variant_info(
                    query_name, "", "", "Assembly", 0, genomic_position,
                    "", "", String[], [1.0], aln_query[j], aln_ref[j]
                ))
                continue
            end

            for (variant_pos, variant_nt) in aln_pos[j]
                #vcf_vars = filter(x -> x.pos == variant_pos + genomic_position-1, variant_records)
                actual_genomic_pos = genomic_position + variant_pos - 1
                vcf_vars = filter(x -> x.pos == actual_genomic_pos, variant_records)

                common_variant_found = false
                for vcf_var in vcf_vars
                    result = process_variant_record(
                        vcf_var, variant_nt, variant_pos, actual_genomic_pos,
                        threshold, query_name, aln_query[j], aln_ref[j]
                    )

                    if !isnothing(result)
                        push!(results, result)
                        common_variant_found = true
                        break
                    end
                end

                # If no common variant found, always use rsUNK
                if !common_variant_found
                    push!(results, create_unknown_variant(
                        query_name, variant_pos, actual_genomic_pos,
                        variant_nt, aln_query[j], aln_ref[j]
                    ))
                end
            end
        end

        # Convert results to DataFrame (column mapping remains the same)
        return DataFrame([(
            r.query_name,
            r.rsid,
            r.dbsnp_build,
            r.dataset,
            r.variant_pos,
            r.genomic_position,
            r.variant_nt,
            r.ref,
            r.alt,
            r.frequencies,
            r.alignment_query,
            r.alignment_ref
        ) for r in results],
            [:allele_name, :rsid, :dbSNP, :evidence, :aln_pos, :genome_pos,
             :query_variant, :vcf_ref, :vcf_alt, :freq, :aln_query, :aln_ref])
    end

    """
    Classify variants based on frequency and evidence
    """
    function classify_variants(variants_df::DataFrame; threshold::Float64=0.0001)
        results = []

        for group in groupby(variants_df, :allele_name)
            variant_group = VariantGroup(
                group.allele_name[1],
                Dict{Int, String}(),
                Dict{Int, String}()
            )

            for row in eachrow(group)
                variant_id = "$(row.rsid)($(row.query_variant):$(row.aln_pos),$(row.genome_pos))"

                for (v, c) in zip([row.vcf_ref, row.vcf_alt...], row.freq)
                    adjusted_threshold = FrequencyAnalysis.adjust_threshold(threshold, row.evidence)

                    if v == row.query_variant && c >= adjusted_threshold
                        variant_group.common_variants[row.aln_pos] = variant_id
                    else
                        variant_group.uncommon_variants[row.aln_pos] = variant_id
                    end
                end
            end

            for key in keys(variant_group.common_variants)
                delete!(variant_group.uncommon_variants, key)
            end

            push!(results, (
                variant_group.allele_name,
                length(variant_group.uncommon_variants),
                join(sort(collect(values(variant_group.uncommon_variants))), ";"),
                length(variant_group.common_variants),
                join(sort(collect(values(variant_group.common_variants))), ";")
            ))
        end

        return DataFrame(results,
            [:allele_name, :uncommon, :uncommon_str, :common, :common_str])
    end
end
