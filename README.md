# IgSNPer

IgSNPer is a software package designed for mapping single nucleotide polymorphisms (SNPs) from the GRCh37 and GRCh38 human genome assemblies and their corresponding dbSNP VCF files to gene sequences. This tool facilitates the identification of both common and uncommon genetic variants. To obtain the binary, visit the [releases](https://gitlab.com/gkhlab/IgSNPer.jl/-/releases).

[![Release](https://gitlab.com/gkhlab/IgSNPer.jl/-/badges/release.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/-/releases)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://gkhlab.gitlab.io/IgSNPer.jl/dev)
[![Build Status](https://gitlab.com/gkhlab/IgSNPer.jl/badges/main/pipeline.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/pipelines)
[![Coverage](https://gitlab.com/gkhlab/IgSNPer.jl/badges/main/coverage.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/commits/main)

## Usage
Required files are genomes
- [GCF_000001405.25_GRCh37.p13 (GRCh37)](ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_genomic.fna.gz)
- [GCF_000001405.40_GRCh38.p14 (GRCh38)](ftp://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/GCF_000001405.40_GRCh38.p14_genomic.fna.gz)

Required files are variant calls (VCF)
- [GCF_000001405.25.gz (GRCh37)](https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.25.gz)
- [GCF_000001405.40.gz (GRCh38)](https://ftp.ncbi.nih.gov/snp/latest_release/VCF/GCF_000001405.40.gz)

Required file is also JSON which maps chromsomes to their identifiers and provides location of the downloaded data
- [JSON](mapping.json)

Required programs that need to be in PATH can be installed in Debian based GNU/Linux distribution
```bash
sudo apt install bwa bcftools samtools
```

Required Julia >= 1.0 can be installed with standard juliaup
```bash
curl -fsSL https://install.julialang.org | sh
```

To start a program type which will download necessary dependencies and run the analysis on test_V.fasta using coordinates.tsv and save result to common.tsv.
```bash
julia --project=@. -e 'using Pkg; Pkg.instantiate(); include("src/IgSNPer.jl"); IgSNPer.julia_main()' -- data/test_V.fasta data/coordinates.tsv common.tsv
```
Before running the program see the `--help`
```bash
julia --project=@. -e 'using Pkg; Pkg.instantiate(); include("src/IgSNPer.jl"); IgSNPer.julia_main()' -- --help
```
❗ Double dash is necessary to pass arguments to program instead of Julia compiler.

