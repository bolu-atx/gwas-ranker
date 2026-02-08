# variant-genie

GWAS variant prioritization via AlphaGenome. Takes lead SNPs from GWAS, expands them to LD proxies via PLINK2 + 1000 Genomes Phase 3, lifts coordinates to hg38, scores all variants with AlphaGenome, and produces ranked prioritization tables.

## Installation

```bash
uv sync
```

For AlphaGenome scoring:
```bash
uv sync --extra alphagenome
```

## Prerequisites

- **PLINK2** binary on PATH
- **1000 Genomes Phase 3** pgen/pvar/psam files (per-chromosome)
- **AlphaGenome API key** (set as `ALPHAGENOME_API_KEY` environment variable)

## Usage

```bash
# Run full pipeline
variant-genie run --config config.yaml

# Resume interrupted run (automatic)
variant-genie run --config config.yaml

# Force fresh run
variant-genie run --config config.yaml --no-resume

# Validate config
variant-genie validate --config config.yaml

# Check pipeline status
variant-genie status --output-dir ./results
```

## Configuration

```yaml
input:
  snp_file: ./lead_snps.txt
  format: auto                    # auto | rsid | coordinate

reference_data:
  plink2_binary: plink2
  kg_phase3_dir: /data/1kg_phase3

ld:
  population: EUR
  r2_threshold: 0.8
  window_kb: 500

liftover:
  on_unmapped: skip               # skip | error

alphagenome:
  api_key: ${ALPHAGENOME_API_KEY}
  sequence_length: 500KB
  modalities:
    - RNA_SEQ
    - CAGE
    - ATAC
    - DNASE
    - CHIP_HISTONE
    - CHIP_TF
    - SPLICE_SITES
    - SPLICE_SITE_USAGE
    - SPLICE_JUNCTIONS
    - CONTACT_MAPS
    - PROCAP
  max_retries: 5

output:
  output_dir: ./results
  formats: [csv, tsv, anndata]
```

## Input Format

One SNP per line, rsID or chr:pos format:

```
rs12345
rs6789
chr1:12345678
chr6:32000000
```

## Output

- `ranked_variants.csv` / `.tsv` — All variants ranked by max absolute score
- `gene_summary.csv` / `.tsv` — Per-SNP-per-gene effect summary
- `scored_variants.h5ad` — Combined AnnData object

## Pipeline Steps

1. **Parse Input** — Resolve rsIDs via 1KG pvar files or NCBI E-utils
2. **LD Expansion** — PLINK2 LD proxy lookup (r² ≥ 0.8, 500kb window)
3. **Liftover** — hg19 → hg38 coordinate conversion
4. **AlphaGenome** — Score variants with RECOMMENDED_VARIANT_SCORERS
5. **Aggregate** — Rank and output tables

Checkpoints are saved after each step. Interrupted runs resume automatically.

## Development

```bash
uv sync --extra dev
uv run pytest
```
