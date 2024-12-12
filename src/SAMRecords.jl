module SAMRecords
    using XAM
    using BioSequences
    using ..Types  # For coordinate extraction

    export extract_sam_info

    """
    Extract information from SAM records including sequences, positions, and names

    Parameters:
    - sam_records: Vector of SAM.Record objects

    Returns:
    - Tuple of (aligned_sequences, positions, sequence_names)
    """
    function extract_sam_info(sam_records)
        aligned_sequences = Vector{Vector{DNA}}()
        positions = Int[]
        sequence_names = String[]

        for record in sam_records
            push!(aligned_sequences, collect(SAM.sequence(record)))
            refname = SAM.hasrefname(record) ? SAM.refname(record) : "NA"
            coordinates = Types.extract_coordinates(refname)
            start = coordinates === nothing ? 0 : coordinates[2]

            if start == 0
                @warn "Reference name in VCF file does not match expected pattern: $refname"
            end

            push!(positions, start)
            push!(sequence_names, SAM.tempname(record))
        end

        return aligned_sequences, positions, sequence_names
    end
end