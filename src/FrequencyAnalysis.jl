module FrequencyAnalysis
    export extract_groups_and_subgroups, has_common, adjust_threshold, DATASET_SIZES

    # Dataset sizes for threshold correction
    const DATASET_SIZES = Dict(
        "1000Genomes" => 2504,
        "GnomAD" => 71702,
        "ExAC" => 60706,
        "TOPMED" => 158000,
        "TOMMO" => 8380,
        "dbGaP_PopFreq" => 1000000,
        "KOREAN" => 1465
    )

    """
    Extract groups and their frequency values from VCF INFO field
    """
    function extract_groups_and_subgroups(data_str::String)
        groups_and_subgroups = Dict{String, Vector{Float64}}()
        group_matches = split(data_str, "|")

        for group_match in group_matches
            regex_pattern = r"([^:]+):(.+)"
            match_result = match(regex_pattern, group_match)

            if match_result !== nothing
                group_name = match_result.captures[1]
                subgroup_str = match_result.captures[2]
                subgroups = split(subgroup_str, ",")
                parsed_subgroups = [v == "." || isempty(v) ? 0.0 : parse(Float64, v) for v in subgroups]
                groups_and_subgroups[group_name] = parsed_subgroups
            end
        end
        return groups_and_subgroups
    end

    """
    Check if variant is common in the population based on frequency threshold
    """
    function has_common(groups, ref, alt, variant_nt; threshold=0.0001)
        any((c >= threshold) && (v == variant_nt) for (v, c) in zip([ref, alt...], groups))
    end

    """
    Adjust threshold based on dataset
    """
    function adjust_threshold(base_threshold, dataset)
        if dataset == "-"
            @warn "No dataset provided - skipping"
            return 0 # But this is already rsUNK
        end
        if dataset == "COMMON" || dataset == "Assembly"
            return 0 # We always accept these SNPs
        end
        return base_threshold
    end
end