module VariantClassification
    using DataFrames
    using ..FrequencyAnalysis
    using ..VariantRecords
    using ..SAMRecords

    export score_region, classify_variants, remove_common_keys!

    # Dataset priority order for variant processing
    const DATASET_PRIORITIES = [
        "GnomAD",
        "ExAC",
        "TOPMED",
        "TOMMO",
        "dbGaP_PopFreq",
        "KOREAN",
        "1000Genomes"
    ]

    """
    Represents frequency data for a variant in a specific dataset.
    This struct documents the frequency data structure but is not used in processing yet.
    Will be useful for future pooling functionality.
    """
    struct FrequencyData
        dataset::String
        frequencies::Vector{Float64}  # Frequencies for [ref, alt...]
        sample_size::Int             # Total samples in dataset, for future pooling
    end

    """
    Validate components of a variant identifier
    Throws ArgumentError if any component is invalid
    """
    function validate_variant_components(rsid::String, variant_nt::String, aln_pos::Int, genome_pos::Int)
        if aln_pos < 0
            throw(ArgumentError("alignment position must be non-negative"))
        end
        if genome_pos < 0
            throw(ArgumentError("genome position must be non-negative"))
        end
    end

    """
    Create variant identifier string consistently with validation
    Format: rsid(variant_nt:aln_pos,genome_pos)
    Empty rsid is allowed for assembly sequences
    """
    function create_variant_identifier(rsid::String, variant_nt::String, aln_pos::Int, genome_pos::Int)
        validate_variant_components(rsid, variant_nt, aln_pos, genome_pos)
        # Skip empty rsid case
        isempty(rsid) && return ""
        return "$(rsid)($(variant_nt):$(aln_pos),$(genome_pos))"
    end


    """
    Check if variant meets frequency threshold for a given dataset
    """
    function meets_threshold(variant_nt, ref, alt, freq, dataset, threshold)
        adjusted_threshold = FrequencyAnalysis.adjust_threshold(threshold, dataset)
        return FrequencyAnalysis.has_common(freq, ref, alt, variant_nt, threshold=adjusted_threshold)
    end

    """
    Create a variant row tuple consistently
    """
    function create_variant_row(query_name, rsid, dbsnp_build, dataset, variant_pos, genomic_position,
                              variant_nt, ref, alt, freqs, aln_query, aln_ref)
        (query_name, rsid, dbsnp_build, dataset, variant_pos, variant_pos + genomic_position-1,
         variant_nt, ref, alt, freqs, String(aln_query), String(aln_ref))
    end

    """
    Remove common keys between two dictionaries
    """
    function remove_common_keys!(uncommon, common)
        for key in keys(common)
            if haskey(uncommon, key)
                delete!(uncommon, key)
            end
        end
    end

    """
    Score genomic regions based on variants
    """
    function score_region(sam_records, vcf_records, aln_pos, aln_query, aln_ref, gene_start; threshold=0.0001)
        # Use custom records so gaps match dashes
        variant_records = VariantRecords.create_records(vcf_records)
        @info "Number of SAM records: $(length(sam_records))"
        aligned_sequences, aligned_positions, aligned_names = SAMRecords.extract_sam_info(sam_records)

        variant_rows = []
        for j in eachindex(sam_records)
            variants = aln_pos[j]
            query_name = aligned_names[j]
            @info "Query name $query_name"
            gene_name = first(split(query_name, "*"))  # This needs to be done via some wrapper checking that this parses safely
            genomic_position = gene_start[gene_name] # Fix the issue with unmapped SAM records
            aligned_positions[j] != genomic_position && (@warn "Genomic position mismatch for $query_name: $aligned_positions[j] vs $genomic_position")
            @info "Genomic position $genomic_position"

            if length(variants) == 0
                process_assembly_sequence!(variant_rows, query_name, genomic_position, aln_query[j], aln_ref[j])
            else
                process_variants!(variant_rows, variants, variant_records, query_name, genomic_position,
                                threshold, aln_query[j], aln_ref[j])
            end
        end

        return DataFrame(variant_rows,
            [:allele_name, :rsid, :dbSNP, :evidence, :aln_pos, :genome_pos,
             :query_variant, :vcf_ref, :vcf_alt, :freq, :aln_query, :aln_ref])
    end

    """
    Process assembly sequence (no variants)
    """
    function process_assembly_sequence!(variant_rows, query_name, genomic_position, aln_query, aln_ref)
        push!(variant_rows, create_variant_row(
            query_name, "", "", "Assembly", 0, genomic_position,
            "", "", "", [1.0], aln_query, aln_ref))
        @info "Assembly sequence - no variants found for $query_name"
    end

    """
    Process variants for a sequence
    """
    function process_variants!(variant_rows, variants, variant_records, query_name, genomic_position,
                             threshold, aln_query, aln_ref)
        for (variant_pos, variant_nt) in variants
            vcf_vars = filter(x->x.pos == variant_pos + genomic_position-1, variant_records)
            variant_found = false

            for vcf_var in vcf_vars
                ref = vcf_var.ref
                alt = vcf_var.alt
                info = vcf_var.info

                if !haskey(info, "FREQ") || !haskey(info, "RS")
                    @warn "No required filed FREQ or RS for $(vcf_var.rsid) at $(vcf_var.pos) ($variant_pos) - skipping"
                    continue
                end

                info["dbSNPBuildID"] = get(info, "dbSNPBuildID", "")
                groups = FrequencyAnalysis.extract_groups_and_subgroups(info["FREQ"])
                uncommon_variant_found = []
                dataset_found = false

                for dataset in DATASET_PRIORITIES
                    if haskey(groups, dataset)
                        if meets_threshold(variant_nt, ref, alt, groups[dataset], dataset, threshold)
                            push!(variant_rows, create_variant_row(
                                query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", dataset,
                                variant_pos, genomic_position, variant_nt, ref, alt,
                                groups[dataset], aln_query, aln_ref))
                            dataset_found = true
                            variant_found = true
                            break
                        else
                            push!(uncommon_variant_found, create_variant_row(
                                query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", dataset,
                                variant_pos, genomic_position, variant_nt, ref, alt,
                                groups[dataset], aln_query, aln_ref))
                            variant_found = true
                        end
                    end
                end

                if haskey(info, "COMMON")
                    push!(variant_rows, create_variant_row(
                        query_name, "rs$(info["RS"])", "$(info["dbSNPBuildID"])", "COMMON",
                        variant_pos, genomic_position, variant_nt, ref, alt,
                        ones(length(alt)+1), aln_query, aln_ref))
                    dataset_found = true
                    variant_found = true
                end

                if dataset_found
                    break
                elseif !isempty(uncommon_variant_found)
                    push!(variant_rows, first(uncommon_variant_found))
                end
            end

            if !variant_found
                @info "No variant found for $query_name at position $variant_pos"
                push!(variant_rows, create_variant_row(
                    query_name, "rsUNK", "-", "-", variant_pos, genomic_position,
                    variant_nt, "-", "-", [0.0], aln_query, aln_ref))
            end
        end
    end

    """
    Check if variant meets threshold criteria
    """
    function check_variant_threshold(variant_nt, v, freq, evidence, threshold)
        adjusted_threshold = FrequencyAnalysis.adjust_threshold(threshold, evidence)
        return (v == variant_nt) && (freq >= adjusted_threshold)
    end

    """
    Classify variants based on frequency and evidence
    """
    function classify_variants(all_variants_df::DataFrame; threshold::Float64=0.0001)
        common_rows = []
        for group in groupby(all_variants_df, :allele_name)
            uncommons = Dict{Int, String}()
            commons = Dict{Int, String}()

            for row in eachrow(group)
                for (v, c) in zip([row.vcf_ref, row.vcf_alt...], row.freq)
                    if check_variant_threshold(row.query_variant, v, c, row.evidence, threshold)
                        if !haskey(commons, row.aln_pos)
                            commons[row.aln_pos] = create_variant_identifier(row.rsid, row.query_variant, row.aln_pos, row.genome_pos)
                        end
                    else
                        if !haskey(uncommons, row.aln_pos)
                            uncommons[row.aln_pos] = create_variant_identifier(row.rsid, row.query_variant, row.aln_pos, row.genome_pos)
                        end
                    end
                end
            end

            uncommons = sort(uncommons)
            commons = sort(commons)
            remove_common_keys!(uncommons, commons)

            uncommons_str = join(values(uncommons), ";")
            uncommon_length = length(uncommons)
            commons_str = join(values(commons), ';')

            push!(common_rows, (group.allele_name[1], uncommon_length, uncommons_str,
                              length(commons), commons_str))
        end

        return DataFrame(common_rows, [:allele_name, :uncommon, :uncommon_str, :common, :common_str])
    end
end