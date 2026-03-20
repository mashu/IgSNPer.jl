```@meta
CurrentModule = IgSNPer
```

# IgSNPer

IgSNPer maps SNP evidence from dbSNP (GRCh37/GRCh38) to allele sequences and reports common/uncommon variants per allele.

## API Reference

```@docs
IgSNPer.IgSNPer
```

```@autodocs
Modules = [IgSNPer]
Order = [:type, :function]
```

## Requirements

- Julia (recommended: 1.10+)
- `samtools`, `bwa`, `bcftools` in `PATH`

Debian/Ubuntu:

```bash
sudo apt install bwa bcftools samtools
```

## Install

```bash
git clone https://gitlab.com/gkhlab/IgSNPer.jl.git
cd IgSNPer.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Running

Core runner:

```bash
julia --project=. scripts/start_igsnper.jl INPUT.fasta data/coordinates.tsv OUTPUT.tsv --json mapping.json
```

Setup + run wrapper:

```bash
scripts/run_igsnper.sh INPUT.fasta OUTPUT.tsv
```

Reproducibility script:

```bash
julia --project=. scripts/reproduce_ki_short.jl
```

## Pipeline

```mermaid
flowchart TD
    A[Input FASTA + coordinates.tsv + mapping.json] --> B[Name mapping]
    B --> C[Join alleles with coordinates]
    C --> D[Group by assembly/chromosome/gene]
    D --> E[Extract reference region: samtools faidx]
    D --> F[Extract variants: bcftools view]
    E --> G[Align query to reference: bwa mem]
    G --> H[Realign + variant positions]
    F --> I[Parse VCF records + frequencies]
    H --> J[Significance strategy]
    I --> J
    J --> K[Per-allele common/uncommon classification]
    K --> L[TSV outputs]
```

## Inputs

- `mapping.json`: assembly file paths, chromosome aliases, optional allele remapping and thresholds/weights.
- coordinates TSV (for example `data/coordinates.tsv`) with required columns:
  - `gene`
  - `coordinates` (`chrom:start-end`)
  - `assembly` (`37` or `38`)
- FASTA with allele records (`GENE*ALLELE` naming recommended).

## Outputs

- final report TSV (user-provided output path)
- optional aggregated TSV (`--aggtsv`)
- per-gene intermediates in `--run-dir`:
  - `*_group.tsv`
  - `*_query.fa`
  - `*_reference.fa`
  - `*_variants.tsv`

## Notes on interpretation

IgSNPer uses threshold/evidence-based classification, not a formal hypothesis-testing framework.

```@index
```
