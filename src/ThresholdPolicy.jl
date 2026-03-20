"""
Threshold policy abstractions for dataset-specific significance decisions.
"""

export ThresholdPolicy, GlobalThresholdPolicy, DatasetThresholdPolicy
export SampleSizeAdjustedThresholdPolicy, threshold_for, build_threshold_policy, base_threshold

abstract type ThresholdPolicy end

struct GlobalThresholdPolicy <: ThresholdPolicy
    base_threshold::Float64
end

struct DatasetThresholdPolicy{T<:AbstractDict{<:AbstractString,<:Real}} <: ThresholdPolicy
    base_threshold::Float64
    dataset_thresholds::T
end

struct SampleSizeAdjustedThresholdPolicy{T<:AbstractDict{<:AbstractString,<:Integer}} <: ThresholdPolicy
    base_threshold::Float64
    dataset_sizes::T
end

function special_threshold(base_threshold::Float64, dataset::AbstractString)
    dataset == "-" && return base_threshold + 1.0
    (dataset == "COMMON" || dataset == "Assembly") && return 0.0
    base_threshold
end

threshold_for(policy::GlobalThresholdPolicy, dataset::AbstractString) =
    special_threshold(policy.base_threshold, dataset)

function threshold_for(policy::DatasetThresholdPolicy, dataset::AbstractString)
    base = special_threshold(policy.base_threshold, dataset)
    haskey(policy.dataset_thresholds, dataset) && return Float64(policy.dataset_thresholds[dataset])
    base
end

function threshold_for(policy::SampleSizeAdjustedThresholdPolicy, dataset::AbstractString)
    base = special_threshold(policy.base_threshold, dataset)
    n = get(policy.dataset_sizes, dataset, 0)
    n <= 0 && return base
    # Conservative small-sample correction: require slightly higher threshold
    # for datasets with limited sample sizes.
    correction = min(0.01, 1 / sqrt(Float64(n)))
    base + correction
end

function build_threshold_policy(base_threshold::Float64, dataset_thresholds::AbstractDict{<:AbstractString,<:Real})
    DatasetThresholdPolicy(base_threshold, dataset_thresholds)
end

base_threshold(policy::GlobalThresholdPolicy) = policy.base_threshold
base_threshold(policy::DatasetThresholdPolicy) = policy.base_threshold
base_threshold(policy::SampleSizeAdjustedThresholdPolicy) = policy.base_threshold
