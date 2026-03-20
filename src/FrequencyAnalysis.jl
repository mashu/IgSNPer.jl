"""
Frequency analysis: parsing VCF FREQ fields, threshold adjustment, and common-variant detection.
"""

export extract_groups_and_subgroups, has_common, adjust_threshold

"""
    extract_groups_and_subgroups(freq_str) -> Dict{String, Vector{Float64}}

Parse a VCF INFO FREQ field into dataset → frequency-vector mapping.
Format: "dataset1:freq1,freq2|dataset2:freq1,freq2,freq3"
"""
function extract_groups_and_subgroups(freq_str::AbstractString)
    groups = Dict{String, Vector{Float64}}()
    for part in split(freq_str, '|')
        m = match(r"([^:]+):(.+)", part)
        m === nothing && continue
        name = m.captures[1]
        freqs = [v == "." || isempty(v) ? 0.0 : parse(Float64, v) for v in split(m.captures[2], ',')]
        groups[name] = freqs
    end
    groups
end

"""
    has_common(freqs, ref, alt, variant_nt; threshold=0.0001) -> Bool

Check if `variant_nt` appears in ref/alt alleles with frequency ≥ threshold.
"""
function has_common(freqs, ref, alt, variant_nt; threshold=0.0001)
    alleles = [ref; alt...]
    any((c >= threshold) && (v == variant_nt) for (v, c) in zip(alleles, freqs))
end

"""
    adjust_threshold(base_threshold, dataset) -> Float64

Adjust frequency threshold based on dataset type:
- Unknown ("-"): returns base + 1.0 (never matches, since freqs ∈ [0,1])
- "COMMON" or "Assembly": returns 0 (always accepts)
- Everything else: returns base unchanged
"""
function adjust_threshold(base_threshold, dataset::AbstractString;
                         dataset_thresholds::AbstractDict{<:AbstractString,<:Real}=Dict{String,Float64}())
    dataset == "-" && return base_threshold + 1.0
    (dataset == "COMMON" || dataset == "Assembly") && return 0.0
    haskey(dataset_thresholds, dataset) && return Float64(dataset_thresholds[dataset])
    base_threshold
end
