module SequenceOps
    using BioAlignments
    using BioSequences
    using Random
    using FASTX

    export mutate_sequence, cigar_like, realign_to_reference, exclude_ranges, ins2nt

    """
    Introduce random mutations in a DNA sequence

    Parameters:
    - sequence: Input DNA sequence string
    - num_mutations: Number of mutations to introduce

    Returns:
    - Mutated sequence string
    """
    function mutate_sequence(sequence::String, num_mutations::Int)
        nucleotides = ['A', 'C', 'G', 'T']
        mutable_sequence = collect(sequence)
        seq_length = length(mutable_sequence)

        if num_mutations < 0
            throw(ArgumentError("Number of mutations must be non-negative"))
        elseif num_mutations > seq_length
            throw(ArgumentError("Number of mutations cannot exceed sequence length"))
        end

        positions = randperm(seq_length)[1:num_mutations]
        for pos in positions
            original_nucleotide = mutable_sequence[pos]
            possible_mutations = filter(n -> n != original_nucleotide, nucleotides)
            new_nucleotide = rand(possible_mutations)
            mutable_sequence[pos] = new_nucleotide
        end

        return String(mutable_sequence)
    end

    """
    Generate CIGAR-like string representing differences between sequences

    Parameters:
    - query: Query sequence
    - ref: Reference sequence

    Returns:
    - String representing positions and types of differences
    """
    function cigar_like(query::String, ref::String)
        if length(query) != length(ref)
            throw(ArgumentError("Query and reference sequences must be of equal length"))
        end

        cigar = Vector{String}()
        query_rev = String(reverse_complement(LongDNA{4}(query)))
        ref_rev = String(reverse_complement(LongDNA{4}(ref)))

        for (i, (q, r)) in enumerate(zip(query_rev, ref_rev))
            if q != r
                push!(cigar, "$(i)$(q)")
            end
        end

        return join(cigar, "_")
    end

    """
    Exclude specified ranges from a sequence

    Parameters:
    - seq: Input sequence
    - ranges: Vector of ranges to exclude

    Returns:
    - Sequence with specified ranges excluded
    """
    function exclude_ranges(seq::String, ranges::Vector{UnitRange{Int64}})
        sort!(ranges, by=x->minimum(x))
        included_elements = []
        current_index = 1

        for range in ranges
            start_index, end_index = minimum(range), maximum(range)
            if start_index < current_index
                continue
            end
            append!(included_elements, collect(seq[current_index:(start_index - 1)]))
            current_index = end_index + 1
        end

        if current_index <= length(seq)
            append!(included_elements, collect(seq[current_index:end]))
        end

        return join(included_elements)
    end

    """
    Convert insertions to nucleotides and handle sequence adjustments

    Parameters:
    - query_seq: Query sequence
    - ref_seq: Reference sequence

    Returns:
    - Tuple of (insertions_nt, updated_query, updated_ref)
    """
    function ins2nt(query_seq, ref_seq)
        insertions = findall(r"[\-]+", ref_seq)
        insertions_nt = Vector{Tuple{Int,String}}()

        for ins in insertions
            push!(insertions_nt, (minimum(ins), query_seq[ins]))
        end

        return insertions_nt,
               exclude_ranges(query_seq, insertions),
               exclude_ranges(ref_seq, insertions)
    end

    """
    Realign sequences to reference using semi-global alignment

    Parameters:
    - query_file: Path to query sequences FASTA file
    - ref_file: Path to reference sequence FASTA file

    Returns:
    - Tuple of (aligned_names, aligned_queries, aligned_refs, aligned_variations)
    """
    function realign_to_reference(query_file::String, ref_file::String)
        scoremodel = AffineGapScoreModel(EDNAFULL, gap_open=-50, gap_extend=-1)
        aligned_name = Vector{String}()
        aligned_query = Vector{String}()
        aligned_ref = Vector{String}()
        aligned_var = Vector{Vector{Tuple{Int,String}}}()

        # Read query and reference sequences
        query_records = read_fasta(query_file)
        ref_seq = uppercase.(last(first(read_fasta(ref_file))))
        ref_length = length(ref_seq)

        for (query_name, query_record) in query_records
            # Reverse complement and align
            query_seq = String(reverse_complement(LongDNA{4}(query_record)))
            aln = alignment(pairalign(SemiGlobalAlignment(), query_seq, ref_seq, scoremodel))

            @info "Realigned query: $query_name\n$aln"

            # Process alignments - fix the String conversion
            query_alignments = Vector{String}()
            ref_alignments = Vector{String}()

            # Collect alignment segments properly
            for (q, r) in collect(aln)
                push!(query_alignments, string(q))  # Use string() instead of String()
                push!(ref_alignments, string(r))    # Use string() instead of String()
            end

            # Handle variations
            variation_pos = process_alignment_variations(query_alignments, ref_alignments, ref_length)

            # Store results
            push!(aligned_name, query_name)
            push!(aligned_query, join(query_alignments))
            push!(aligned_ref, join(ref_alignments))
            push!(aligned_var, variation_pos)
        end

        return aligned_name, aligned_query, aligned_ref, aligned_var
    end

    """
    Process variations in aligned sequences

    Helper function for realign_to_reference
    """
    function process_alignment_variations(query_alignments::Vector{String},
                                       ref_alignments::Vector{String},
                                       ref_length::Int)
        variation_pos = Vector{Tuple{Int, String}}()

        # Handle insertions in reference
        if length(ref_alignments) > length(filter(x->x != "-", ref_alignments))
            insertion_nts, updated_query, updated_ref = ins2nt(
                join(query_alignments),
                join(ref_alignments)
            )
            append!(variation_pos, insertion_nts)
            query_alignments = [updated_query]
            ref_alignments = [updated_ref]
        end

        # Handle insertions in query
        if length(query_alignments) > length(filter(x->x != "-", query_alignments))
            insertion_nts, updated_ref, updated_query = ins2nt(
                join(ref_alignments),
                join(query_alignments)
            )
            for (pos, ins_nt) in insertion_nts
                if (pos > 1) && (pos + length(ins_nt) < ref_length)
                    push!(variation_pos, (pos, "-"^length(ins_nt)))
                else
                    for (i, nt) in enumerate(ins_nt)
                        push!(variation_pos, (pos + i - 1, "-"))
                    end
                end
            end
        end

        # Handle single position variations
        process_single_variations!(variation_pos, query_alignments, ref_alignments)

        return variation_pos
    end

    """
    Process single nucleotide variations

    Helper function for process_alignment_variations
    """
    function process_single_variations!(variation_pos::Vector{Tuple{Int, String}},
                                    query_alignments::Vector{String},
                                    ref_alignments::Vector{String})
        @assert length(query_alignments) == length(ref_alignments) "Alignment lengths must match"

        query_str = uppercase(join(query_alignments))
        ref_str = uppercase(join(ref_alignments))

        for (i, (q, r)) in enumerate(zip(query_str, ref_str))
            if (q != r) && (q != '-') && (r != '-')
                push!(variation_pos, (i, string(q)))
            end
        end
    end

    """
    Helper function to read FASTA files
    """
    function read_fasta(filepath::String)
        records = Vector{Tuple{String, String}}()
        for record in open(FASTA.Reader, filepath)
            push!(records, (FASTA.description(record), FASTA.sequence(record)))
        end
        return records
    end
end