module VariantRecords
    using VariantCallFormat
    using ..Types  # For VariantRecord type

    export create_records

    """
    Process deletion variants
    Returns updated ref, alt, and pos
    """
    function process_deletion!(ref, alt, pos, info)
        @info "Found deletion at position $pos for rs$(info["RS"])"
        # Update reference and alternative sequences with the deletion and gaps
        gaps = map(x->length(ref) - length(x), alt)
        alt = rpad.(alt, length(ref), '-')
        alt = [alt[i][end-gaps[i]+1:end] for i in eachindex(alt)]
        new_ref = ref[end-gaps[1]+1:end]
        offset = length(ref) - length(new_ref)
        ref = new_ref
        pos += offset
        return ref, alt, pos
    end

    """
    Create VariantRecord objects from VCF records
    """
    function create_records(vcf_records)
        custom_records = Vector{VariantRecord}()
        for record in vcf_records
            # Handle single position deletions
            ref = VCF.ref(record)
            alt = VCF.alt(record)
            pos = VCF.pos(record)
            info = VCF.hasinfo(record) == true ? Dict(VCF.info(record)) : Dict{String, String}()

            if haskey(info, "VC") && (info["VC"] == "DEL")  # Handle only deletions where the reference shorter than the alternative
                ref, alt, pos = process_deletion!(ref, alt, pos, info)
            end

            custom_record = VariantRecord(
                length(record.id) != 0 ? join(VCF.id(record),';') : "NA",
                ref,
                alt,
                info,
                pos
            )
            push!(custom_records, custom_record)
        end
        return custom_records
    end
end