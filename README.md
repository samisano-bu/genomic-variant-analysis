# ClinVar pathogenic variant analysis

A small three-step pipeline (Bash, Python, R) that pulls the ClinVar GRCh38 VCF, keeps the variants classified as pathogenic, flattens them into a table, and summarises where they fall: by gene, condition, chromosome and variant type.

## What the data shows

From the ClinVar release used here (downloaded early 2026), 219,022 variants had a classification starting with "Pathogenic". That includes "Pathogenic/Likely_pathogenic" (36,035) but not "Likely_pathogenic" on its own.

- **They are concentrated in a few genes.** 4,900 genes carry at least one variant, but the median gene has 9. BRCA2 (5,186), NF1 (4,752), BRCA1 (3,791), ATM (3,117) and FBN1 (2,337) lead.
- **Half are single-nucleotide changes.** SNVs are 49.9%, deletions 34.0%, insertions (including duplications) 15.6%, and other length-preserving changes 0.5%.
- **Chromosomes 2 and 17 have the most,** about 20,000 each. 17 holds NF1, BRCA1 and TP53; 2 holds the Lynch syndrome genes MSH2 and MSH6, plus SCN1A. X is third at about 16,500, led by DMD.
- **Condition names needed cleaning.** 37% of records list more than one condition, separated by `|`, and 17% have no named condition ("not provided"). Counting the raw strings gives 40,824 "diseases"; splitting them gives 12,128.

![Top genes](results/figures/top_genes_pathogenic_variant_counts.png)

## Caveats

- These are counts of *submitted* variants. Genes on common clinical panels (BRCA1/2, Lynch genes) are tested far more often, so they collect more entries. The counts reflect testing activity as much as biology.
- "Distinct conditions per gene" depends on ClinVar's naming. HBB tops that list with 119 conditions, but 93 of them are individually named haemoglobin variants ("HEMOGLOBIN ..."), not separate diseases.
- Variant type is inferred from REF/ALT length, so a duplication counts as an insertion.
- The script downloads the current ClinVar release, so a fresh run will give somewhat different numbers.

## Running it

```bash
pip install -r requirements.txt
Rscript install_r_packages.R

bash scripts/01_preprocess.sh          # large download (100+ MB), then filters
python scripts/02_parse_variants.py    # VCF -> results/tables/pathogenic_variants.csv
Rscript scripts/03_analyze_variants.R  # tables and figures
```

Run from the repository root. The raw VCF goes in `data/raw/` and is not committed.

| Step | Script | Output |
|---|---|---|
| Download and filter | `scripts/01_preprocess.sh` | `data/raw/pathogenic_variants.vcf` |
| Parse INFO fields (gene symbol, condition, classification) | `scripts/02_parse_variants.py` | `results/tables/pathogenic_variants.csv` |
| Summaries and plots | `scripts/03_analyze_variants.R` | `results/tables/*.csv`, `results/figures/*.png` |

The R step writes:

- gene counts
- gene–condition pairs
- the chromosome distribution
- variant types
- genes linked to the most conditions
- a one-table summary (`pipeline_summary_stats.csv`)

## Requirements

Python 3.8+ with pandas; R 4.0+ with the tidyverse; curl and gunzip.
