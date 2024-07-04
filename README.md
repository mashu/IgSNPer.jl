# IgSNPer

IgSNPer is a software package designed for mapping single nucleotide polymorphisms (SNPs) from the GRCh37 and GRCh38 human genome assemblies to gene sequences. This tool facilitates the identification of both common and uncommon genetic variants using corresponding dbSNP VCF files.

[![Release](https://gitlab.com/gkhlab/IgSNPer.jl/-/badges/release.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/-/releases)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://gkhlab.gitlab.io/IgSNPer.jl/dev)
[![Build Status](https://gitlab.com/gkhlab/IgSNPer.jl/badges/main/pipeline.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/pipelines)
[![Coverage](https://gitlab.com/gkhlab/IgSNPer.jl/badges/main/coverage.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/commits/main)

## Prerequisites

Before using IgSNPer, ensure you have the following:

1. **Julia**: Version 1.0 or higher. Install using [juliaup](https://github.com/JuliaLang/juliaup):
   ```bash
   curl -fsSL https://install.julialang.org | sh

2. **Required programs**: Ensure these are in your PATH:
- bwa
- bcftools
- samtools

On Debian-based Linux distributions, install them using:

```bash
sudo apt install bwa bcftools samtools
```

## Installation
Clone the repository:

```bash
git clone https://gitlab.com/gkhlab/IgSNPer.jl.git
cd IgSNPer.jl
```
## Running manually
1. Download required data as in required files: genomes and variant calls. After that following indexing instructions (below in required files section).
2. Run IgSNPer:
```bash
julia --project=@. -e 'using Pkg; Pkg.instantiate(); include("src/IgSNPer.jl"); IgSNPer.julia_main()' -- data/YOUR_V.fasta data/coordinates.tsv OUTPUT_V.tsv
```
This command will:

- Download necessary dependencies
- Run the analysis on `YOUR_V.fasta` using `coordinates.tsv`
- Save the result to `OUTPUT_V.tsv`

3. For help and additional options:
```bash
julia --project=@. -e 'using Pkg; Pkg.instantiate(); include("src/IgSNPer.jl"); IgSNPer.julia_main()' -- --help
```
❗ Note: The double dash (--) is necessary to pass arguments to the program instead of the Julia compiler.

## Required files
Files must be placed in a `data/` folder in the root directory of the project.
- Genome assemblies:
    - [GCF_000001405.25_GRCh37.p13 (GRCh37)](ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.fna.gz)
    - [GCF_000001405.40_GRCh38.p14 (GRCh38)](ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz)
    or alternatively run:
    ```bash
    wget -P data/ ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.fna.gz
    wget -P data/ ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz
    ```

- Variant calls (VCF)
    - [GCF_000001405.25.gz (GRCh37)](https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz)
    - [GCF_000001405.40.gz (GRCh38)](https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz)
    or alternatively run:
    ```bash
    wget -P data/ https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz
    wget -P data/ https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz
    ```

- Mapping file 
    - [JSON](mapping.json) Maps chromosomes to their identifiers and provides locations of downloaded data (already provided in the git repository).

Files must be manually indexed after downloading (one time only):
```bash
 gzip -d data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz
 bgzip data/GCF_000001405.25_GRCh37.p13_genomic.fna
 samtools faidx data/GCF_000001405.25_GRCh37.p13_genomic.fna.gz
 gzip -d data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz
 bgzip data/GCF_000001405.40_GRCh38.p14_genomic.fna
 samtools faidx data/GCF_000001405.40_GRCh38.p14_genomic.fna.gz
 bcftools index data/GCF_000001405.25.gz
 bcftools index data/GCF_000001405.40.gz
```

# Automatic analsysis
Convinence bash script to download the necessary data, recompress, index and run the analysis is also provided `run_igsnper.sh`

1. Make it executable: `chmod +x run_igsnper.sh`
2. Run it: `./run_igsnper.sh IGHV.fasta IGHV-output.tsv`

This script will download the necessary files if they don't exist and then run the analysis if all required files are available.

## Pipeline Overview

1. **Loading Sequences**: Input sequences are loaded and mapped to genomic locations.
2. **Extracting Genomic Sequences**: Genomic sequences are extracted and aligned using BWA and Smith-Waterman alignment.
3. **Variant Extraction**: SNPs from the dbSNP database are extracted for each gene.
4. **Variant Reporting**: Variants are classified as common or uncommon based on population frequencies.

## Data Sources
IgSNPer uses dbSNP build 156 for humans, which contains 1,130,597,309 RS calls in total. Of these, 33,714,196 are on chromosome 14, where IGH genes are located. This dbSNP build incorporates data from various population databases, including:
- 1000Genomes: The 1000 Genomes dataset contains data for 2,504 individuals from 26 populations.
- GnomAD: A catalog containing 602M SNVs and 105M indels based on the whole-genome sequencing of 71,702 samples mapped to the GRCh38
- ExAC: The Exome Aggregation Consortium (ExAC) dataset contains 60,706 unrelated individuals sequenced as part of various disease-specific and population genetic studies.
- TOPMED: The TOPMED dataset contains freeze 8 panel that includes about 158,000 individuals. The approximate ethnic breakdown is European(41%), African (31%), Hispanic or Latino (15%), East Asian (9%), and unknown (4%) ancestry.
- TOMMO: An allele frequency panel of 8380 Japanese individuals.
- dbGaP_PopFreq: A new source of dbGaP aggregated frequency data (>1 Million Subjects) provided by dbSNP.
- KOREAN: 1465 Korean individuals

## Input Requirements

1. A `mapping.json` file that maps specific genomic identifiers to chromosomes (provided in the git repository along with the project)

2. A list of coordinates in TSV format (`coordinates.tsv`) with the following mandatory columns:
   - `gene`: The name of the gene (e.g., IGHV1-18)
   - `coordinates`: The genomic coordinates in the format chromosome:start-end (e.g., 14:106641561-106641856)
   - `assembly`: The genome assembly version (e.g., 37 for GRCh37 or 38 for GRCh38)

   Example content of `coordinates.tsv`:
   ```
   gene	coordinates	assembly
   IGHV1-18	14:106641561-106641856	37
   IGHV1-2	14:106452669-106452964	37
   IGHV1-24	14:106733142-106733437	37
   IGHV1-3	14:106471244-106471539	37
   ```
   Where assembly is a numeric value either 37 or 38.

3. Sequences to be validated in standard FASTA format, with identifiers matching genes in the TSV coordinates file.

## Output Files and Content
IgSNPer generates several output files during its analysis:

1. _group.tsv:
    - Contains mappings of gene names to their locations.
    - Columns: gene name, location
2. _query.fa:
3. _reference.fa:
    - FASTA files containing subsets of sequences matching each gene.
    - FASTA files containing extracted genomic sequences for each gene.
4. _variants.tsv:
    - TSV files containing all SNPs available from the VCF files of the dbSNP database for each gene.
    - Columns: position, reference allele, alternate allele, SNP identifier, frequency information
5. common.tsv (or user-specified output file):
    - Final output file containing the variant report.
    - Columns:
        - Gene name
        - Variant position
        - Reference allele
        - Alternate allele
        - SNP identifier (if available)
        - Classification (common/uncommon)
        - Additional frequency information (if available)

For variants that differ between the genomic reference sequence and the new allele:
- If a matching dbSNP variant is found, it's classified as common or uncommon based on population frequencies.
- If no matching dbSNP variant is found, the first identifier is reported along with both genomic and alignment positions.
