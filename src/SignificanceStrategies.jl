"""
Significance strategy abstractions for variant evidence evaluation.
"""

abstract type SignificanceStrategy end

struct ThresholdPriorityStrategy{T<:ThresholdPolicy} <: SignificanceStrategy
    threshold_policy::T
end

struct WeightedEvidenceStrategy{T<:ThresholdPolicy,W<:AbstractDict{<:AbstractString,<:Real}} <: SignificanceStrategy
    threshold_policy::T
    dataset_weights::W
end

const DATASET_PRIORITIES = (
    "dbGaP_PopFreq", "ExAC", "TOPMED", "TOMMO", "KOREAN", "GoESP"
)

function build_significance_strategy(mode::Symbol; threshold_policy, dataset_weights)
    mode == :threshold && return ThresholdPriorityStrategy(threshold_policy)
    mode == :weighted && return WeightedEvidenceStrategy(threshold_policy, dataset_weights)
    throw(ArgumentError("Unsupported significance mode: $mode"))
end

function evaluate_strategy(strategy::ThresholdPriorityStrategy, groups, ref, alt, variant_nt)
    for dataset in DATASET_PRIORITIES
        haskey(groups, dataset) || continue
        adj_threshold = threshold_for(strategy.threshold_policy, dataset)
        freqs = groups[dataset]
        if has_common(freqs, ref, alt, variant_nt, threshold=adj_threshold)
            return (dataset, ref, alt, freqs)
        end
    end
    nothing
end

function evaluate_strategy(strategy::WeightedEvidenceStrategy, groups, ref, alt, variant_nt)
    combined_freq, combined_threshold = weighted_common_evidence(
        groups, ref, alt, variant_nt, strategy.threshold_policy, strategy.dataset_weights,
    )
    combined_freq >= combined_threshold || return nothing
    # Weighted evidence is a synthetic combined score; keep a single allele slot
    # aligned to query_variant so classification logic remains unambiguous.
    ("WEIGHTED", variant_nt, String[], [combined_freq])
end

function weighted_common_evidence(groups, ref, alt, variant_nt, threshold_policy::ThresholdPolicy,
                                  dataset_weights)
    weighted_freq_sum = 0.0
    weighted_threshold_sum = 0.0
    total_weight = 0.0

    for dataset in DATASET_PRIORITIES
        haskey(groups, dataset) || continue
        weight = Float64(get(dataset_weights, dataset, 1.0))
        weight <= 0.0 && continue

        freqs = groups[dataset]
        alleles = [ref; alt...]
        variant_freq = 0.0
        for (idx, allele) in enumerate(alleles)
            if allele == variant_nt
                variant_freq = idx <= length(freqs) ? freqs[idx] : 0.0
                break
            end
        end

        threshold = threshold_for(threshold_policy, dataset)
        weighted_freq_sum += weight * variant_freq
        weighted_threshold_sum += weight * threshold
        total_weight += weight
    end

    total_weight == 0.0 && return (0.0, base_threshold(threshold_policy))
    (weighted_freq_sum / total_weight, weighted_threshold_sum / total_weight)
end
