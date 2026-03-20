"""
File I/O for FASTA, TSV, SAM, VCF, and JSON files.
"""

using FASTX
using CSV
using DataFrames
using XAM
using VariantCallFormat
using CodecZlib
using JSON

export read_sequence_file, read_coordinates_file, read_alignment_file
export read_variants_file, load_config

"""
    read_sequence_file(filepath) -> Vector{Tuple{String, String}}

Read sequences from a FASTA file. Returns (description, sequence) tuples.
"""
function read_sequence_file(filepath::AbstractString)
    isfile(filepath) || throw(ArgumentError("File not found: $filepath"))
    records = Tuple{String,String}[]
    open(FASTA.Reader, filepath) do reader
        for record in reader
            push!(records, (FASTA.description(record), FASTA.sequence(record)))
        end
    end
    records
end

"""
    read_coordinates_file(filepath) -> DataFrame

Read tab-delimited coordinate file with gene, coordinates, assembly columns.
"""
function read_coordinates_file(filepath::AbstractString)
    isfile(filepath) || throw(ArgumentError("File not found: $filepath"))
    DataFrame(CSV.File(filepath; delim='\t'))
end

"""
    read_alignment_file(filepath) -> Vector{SAM.Record}

Read alignment records from a SAM file.
"""
function read_alignment_file(filepath::AbstractString)
    isfile(filepath) || throw(ArgumentError("File not found: $filepath"))
    records = SAM.Record[]
    open(filepath, "r") do file
        for record in SAM.Reader(file)
            push!(records, record)
        end
    end
    records
end

"""
    read_variants_file(filepath) -> Vector{VCF.Record}

Read variant records from a VCF file (plain or gzipped).
"""
function read_variants_file(filepath::AbstractString)
    isfile(filepath) || throw(ArgumentError("File not found: $filepath"))
    io = endswith(filepath, ".gz") ?
        GzipDecompressorStream(open(filepath, "r")) :
        open(filepath, "r")
    variants = VCF.Record[]
    vcf = VCF.Reader(io)
    for record in vcf
        push!(variants, record)
    end
    close(io)
    variants
end

"""
    load_config(filepath) -> Dict

Load assembly configuration from a JSON file.
"""
function load_config(filepath::AbstractString)
    isfile(filepath) || throw(ArgumentError("File not found: $filepath"))
    open(filepath, "r") do file
        JSON.parse(file)
    end
end
