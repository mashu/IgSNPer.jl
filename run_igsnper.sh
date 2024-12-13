#!/bin/bash

# Function to download file if it doesn't exist
download_if_not_exists() {
    local url=$1
    local filename=$2
    
    if [ ! -f "$filename" ]; then
        echo "Downloading $filename..."
        wget -O "$filename" "$url"
    else
        echo "$filename already exists. Skipping download."
    fi
}

# Function to check if a file is in block gzip format
is_bgzipped() {
    local file=$1
    if [ "$(od -An -N4 -t x1 "$file" | tr -d ' \n')" = "1f8b0804" ]; then
        return 0  # File is gzipped
    else
        return 1  # File is not gzipped
    fi
}

# Function to process FASTA files (uncompress, recompress, index)
process_fasta() {
    local filename=$1
    local basename=${filename%.gz}
    
    if ! is_bgzipped "$filename"; then
        echo "Uncompressing and recompressing $filename to block gzip format..."
        gzip -d "$filename"
        bgzip "$basename"
    else
        echo "$filename is already in block gzip format."
    fi
    
    if [ ! -f "${filename}.fai" ]; then
        echo "Indexing $filename..."
        samtools faidx "$filename"
    else
        echo "Index for $filename already exists."
    fi
}

# Function to process VCF files (index)
process_vcf() {
    local filename=$1
    
    if [ ! -f "${filename}.csi" ]; then
        echo "Indexing $filename..."
        bcftools index "$filename"
    else
        echo "Index for $filename already exists."
    fi
}

# Check if a FASTA file is provided as an argument
if [ $# -eq 0 ]; then
    echo "Please provide a FASTA file as an argument."
    exit 1
fi

fasta_file="$1"

# Check if the provided FASTA file exists
if [ ! -f "$fasta_file" ]; then
    echo "The specified FASTA file does not exist: $fasta_file"
    exit 1
fi

# Create data directory if it doesn't exist
mkdir -p data

# Download genome assemblies
download_if_not_exists "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.fna.gz" "data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz"
download_if_not_exists "ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz" "data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"

# Download VCF files
download_if_not_exists "https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz" "data/GCF_000001405.25.gz"
download_if_not_exists "https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz" "data/GCF_000001405.40.gz"

# Process FASTA files
process_fasta "data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz"
process_fasta "data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz"

# Process VCF files
process_vcf "data/GCF_000001405.25.gz"
process_vcf "data/GCF_000001405.40.gz"

# Check if coordinates.tsv exists in the data folder
if [ ! -f "data/coordinates.tsv" ]; then
    echo "coordinates.tsv is missing from the data folder."
    exit 1
fi

# Check if all required files are available
if [ -f "data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz" ] && [ -f "data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz" ] && [ -f "data/GCF_000001405.25.gz" ] && [ -f "data/GCF_000001405.40.gz" ] && [ -f "mapping.json" ]; then
    echo "All required files are available. Running analysis..."
    
    # Run the analysis
    julia --project=@. -e 'using Pkg; Pkg.instantiate(); include("src/IgSNPer.jl"); IgSNPer.julia_main()' -- -n 0 "$fasta_file" data/coordinates.tsv $2 -a evidence.tsv
else
    echo "Some required files are missing. Please check the downloads and try again."
fi
