# IgSNPer

IgSNPer maps SNP evidence from dbSNP (GRCh37/GRCh38) to allele sequences and reports common/uncommon variants per allele.

[![Release](https://gitlab.com/gkhlab/IgSNPer.jl/-/badges/release.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/-/releases)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://gkhlab.gitlab.io/IgSNPer.jl/dev)
[![Build Status](https://gitlab.com/gkhlab/IgSNPer.jl/badges/main/pipeline.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/pipelines)
[![Coverage](https://gitlab.com/gkhlab/IgSNPer.jl/badges/main/coverage.svg)](https://gitlab.com/gkhlab/IgSNPer.jl/commits/main)

## Documentation

- Full usage, pipeline details, reproducibility workflow, and interpretation notes are in the generated docs:
  - [Documentation (dev)](https://gkhlab.gitlab.io/IgSNPer.jl/dev)

## Quick Start

```bash
julia --project=. scripts/start_igsnper.jl INPUT.fasta data/coordinates.tsv OUTPUT.tsv --json mapping.json
```

With automatic data setup (download/index + run):

```bash
scripts/run_igsnper.sh INPUT.fasta OUTPUT.tsv
```

Reproducibility check for KI short dataset:

```bash
julia --project=. scripts/reproduce_ki_short.jl
```
