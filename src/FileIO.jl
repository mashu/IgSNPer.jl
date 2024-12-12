module FileIO
    using FASTX
    using CSV
    using DataFrames
    using XAM
    using VariantCallFormat
    using CodecZlib
    using JSON

    export read_sequence_file, read_coordinates_file, read_alignment_file, read_variants_file, load_config

    """
    Read sequences from a FASTA file
    Returns Vector of (description, sequence) tuples
    """
    function read_sequence_file(filepath::String)
        !isfile(filepath) && throw(ArgumentError("File not found: $filepath"))
        records = Vector{Tuple{String, String}}()

        open(FASTA.Reader, filepath) do reader
            for record in reader
                push!(records, (FASTA.description(record), FASTA.sequence(record)))
            end
        end
        return records
    end

    """
    Read coordinate data from TSV file
    Returns DataFrame with gene coordinates
    """
    function read_coordinates_file(filepath::String)
        !isfile(filepath) && throw(ArgumentError("File not found: $filepath"))
        return DataFrame(CSV.File(filepath; delim='\t'))
    end

    """
    Read alignment data from SAM file
    Returns Vector of SAM.Record
    """
    function read_alignment_file(filepath::String)
        !isfile(filepath) && throw(ArgumentError("File not found: $filepath"))
        sam_records = Vector{SAM.Record}()

        open(filepath, "r") do file
            for record in SAM.Reader(file)
                push!(sam_records, record)
            end
        end
        return sam_records
    end

    """
    Read variant data from VCF file
    Returns Vector of VCF.Record
    """
    function read_variants_file(filepath::String)
        !isfile(filepath) && throw(ArgumentError("File not found: $filepath"))

        vcf_io = endswith(filepath, ".gz") ?
            GzipDecompressorStream(open(filepath, "r")) :
            open(filepath, "r")

        variants = Vector{VCF.Record}()
        try
            vcf = VCF.Reader(vcf_io)
            for record in vcf
                push!(variants, record)
            end
        finally
            close(vcf_io)
        end
        return variants
    end

    """
    Load configuration from JSON file
    Returns Dict with configuration
    """
    function load_config(filepath::String)
        !isfile(filepath) && throw(ArgumentError("File not found: $filepath"))

        open(filepath, "r") do file
            return JSON.parse(file)
        end
    end
end