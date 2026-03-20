"""
Sequence operations: mutations, CIGAR-like encoding, alignment, and gap handling.
"""

using BioAlignments
using BioSequences
using Random

export mutate_sequence, cigar_like, realign_to_reference, exclude_ranges, ins2nt

abstract type AlignmentBackend end

struct SmithWatermanBackend{T} <: AlignmentBackend
    scoremodel::T
end

function default_alignment_backend()
    scoremodel = AffineGapScoreModel(EDNAFULL, gap_open=-50, gap_extend=-1)
    SmithWatermanBackend(scoremodel)
end

function align_pair(backend::SmithWatermanBackend, query_rc::AbstractString, ref_seq::AbstractString)
    alignment(pairalign(SemiGlobalAlignment(), query_rc, ref_seq, backend.scoremodel))
end

"""
    mutate_sequence(sequence, num_mutations) -> String

Introduce `num_mutations` random point mutations into a DNA sequence.
Each mutated position gets a different nucleotide than the original.
"""
function mutate_sequence(sequence::AbstractString, num_mutations::Int)
    nucleotides = ('A', 'C', 'G', 'T')
    chars = collect(sequence)
    seq_length = length(chars)
    num_mutations < 0 && throw(ArgumentError("Number of mutations must be non-negative"))
    num_mutations > seq_length && throw(ArgumentError("Number of mutations ($num_mutations) exceeds sequence length ($seq_length)"))
    for pos in randperm(seq_length)[1:num_mutations]
        original = chars[pos]
        candidates = filter(!=(original), nucleotides)
        chars[pos] = rand(candidates)
    end
    String(chars)
end

"""
    cigar_like(query, ref) -> String

Generate a CIGAR-like string representing differences between query and reference
on their reverse complements. Format: "pos1nt1_pos2nt2_..."
"""
function cigar_like(query::AbstractString, ref::AbstractString)
    length(query) == length(ref) || throw(ArgumentError("Sequences must be equal length"))
    query_rc = String(reverse_complement(LongDNA{4}(query)))
    ref_rc = String(reverse_complement(LongDNA{4}(ref)))
    diffs = String[]
    for (i, (q, r)) in enumerate(zip(query_rc, ref_rc))
        q != r && push!(diffs, "$(i)$(q)")
    end
    join(diffs, "_")
end

"""
    exclude_ranges(seq, ranges) -> String

Remove specified ranges from a sequence, keeping everything outside them.
"""
function exclude_ranges(seq::AbstractString, ranges::AbstractVector{UnitRange{Int64}})
    sorted = sort(ranges, by=minimum)
    parts = String[]
    cursor = 1
    for range in sorted
        lo, hi = minimum(range), maximum(range)
        lo < cursor && continue
        lo > cursor && push!(parts, seq[cursor:lo-1])
        cursor = hi + 1
    end
    cursor <= length(seq) && push!(parts, seq[cursor:end])
    join(parts)
end

"""
    ins2nt(query_seq, ref_seq) -> (insertions, updated_query, updated_ref)

Find insertions (gaps in reference) and extract them as (position, nucleotides) tuples.
Returns the insertion list and both sequences with insertion ranges removed.
"""
function ins2nt(query_seq::AbstractString, ref_seq::AbstractString)
    insertions = findall(r"[\-]+", ref_seq)
    insertion_nts = [(minimum(ins), query_seq[ins]) for ins in insertions]
    (insertion_nts, exclude_ranges(query_seq, insertions), exclude_ranges(ref_seq, insertions))
end

"""
    realign_to_reference(query_file, ref_file) -> (names, queries, refs, variations)

Realign query sequences to reference using semi-global alignment.
Returns aligned names, query strings, reference strings, and per-query variation lists.
"""
function realign_to_reference(query_file::AbstractString, ref_file::AbstractString;
                              backend::AlignmentBackend=default_alignment_backend())
    ref_records = read_sequence_file(ref_file)
    ref_seq = uppercase(last(first(ref_records)))
    ref_length = length(ref_seq)

    names = String[]
    queries = String[]
    refs = String[]
    variations = Vector{Vector{Tuple{Int,String}}}()

    for (query_name, query_record) in read_sequence_file(query_file)
        query_rc = String(reverse_complement(LongDNA{4}(query_record)))
        aln = align_pair(backend, query_rc, ref_seq)
        @info "Realigned query: $query_name\n$aln"

        query_aln = String[]
        ref_aln = String[]
        for (q, r) in collect(aln)
            push!(query_aln, string(q))
            push!(ref_aln, string(r))
        end

        variation_pos = extract_variations(join(query_aln), join(ref_aln), ref_length)

        push!(names, query_name)
        push!(queries, join(query_aln))
        push!(refs, join(ref_aln))
        push!(variations, variation_pos)
    end

    (names, queries, refs, variations)
end

"""
    extract_variations(query_str, ref_str, ref_length) -> Vector{Tuple{Int, String}}

Extract all variations (insertions and SNPs) between aligned query and reference strings.

**Fixed bug**: The original code converted per-character vectors to single-element string
vectors after handling reference insertions, which broke the subsequent gap detection for
query insertions. This version works with strings throughout.
"""
function extract_variations(query_str::AbstractString, ref_str::AbstractString, ref_length::Int)
    variations = Tuple{Int,String}[]

    # Handle insertions in reference (gaps in ref → extra bases in query)
    if contains(ref_str, '-')
        ref_insertions, updated_query, updated_ref = ins2nt(query_str, ref_str)
        append!(variations, ref_insertions)
        query_str = updated_query
        ref_str = updated_ref
    end

    # Handle insertions in query (gaps in query → extra bases in ref)
    if contains(query_str, '-')
        query_insertions, updated_ref, updated_query = ins2nt(ref_str, query_str)
        for (pos, ins_nt) in query_insertions
            if (pos > 1) && (pos + length(ins_nt) < ref_length)
                push!(variations, (pos, "-"^length(ins_nt)))
            else
                for (i, nt) in enumerate(ins_nt)
                    push!(variations, (pos + i - 1, "-"))
                end
            end
        end
        query_str = updated_query
        ref_str = updated_ref
    end

    # Handle single nucleotide variations
    extract_snps!(variations, uppercase(query_str), uppercase(ref_str))

    variations
end

"""
    extract_snps!(variations, query_str, ref_str)

Append single-nucleotide mismatches (excluding gaps) to the variations list.
"""
function extract_snps!(variations::Vector{Tuple{Int,String}}, query_str::AbstractString, ref_str::AbstractString)
    length(query_str) == length(ref_str) || throw(ArgumentError(
        "Alignment lengths must match after gap removal: $(length(query_str)) vs $(length(ref_str))"))
    for (i, (q, r)) in enumerate(zip(query_str, ref_str))
        if q != r && q != '-' && r != '-'
            push!(variations, (i, string(q)))
        end
    end
end


