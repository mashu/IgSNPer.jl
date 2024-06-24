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

# Check if coordinates.tsv exists in the data folder
if [ ! -f "data/coordinates.tsv" ]; then
    echo "coordinates.tsv is missing from the data folder."
    exit 1
fi

# Check if all required files are available
if [ -f "data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz" ] && [ -f "data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz" ] && [ -f "data/GCF_000001405.25.gz" ] && [ -f "data/GCF_000001405.40.gz" ] && [ -f "mapping.json" ]; then
    echo "All required files are available. Running analysis..."
    
    # Run the analysis
    julia --project=@. -e 'using Pkg; Pkg.instantiate(); include("src/IgSNPer.jl"); IgSNPer.julia_main()' -- "$fasta_file" data/coordinates.tsv common.tsv
else
    echo "Some required files are missing. Please check the downloads and try again."
fi
