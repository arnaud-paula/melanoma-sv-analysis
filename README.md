# Structural variation in melanoma: reproducibility repository

This repository contains source code and non-patient-level configuration files supporting the manuscript and revision analyses in:

> Cunha et al. **Structural variation reveals alternative alterations in the RAS–MAPK signaling pathway and genomic instability in melanoma.** International Journal of Cancer, manuscript IJC-26-3747.

## Analyses included

1. **WGS–targeted-panel gene-space benchmark.** Estimates the proportion of structural variants (SVs) detected by whole-genome sequencing (WGS) that involve at least one gene represented on successive MSK-IMPACT panel versions. This is a gene-space representation analysis, not a direct analytical-sensitivity benchmark: panel membership does not establish that a particular breakpoint was baited or detectable.
2. **Panel-background pathway analysis.** Tests whether the pathway patterns displayed in Figure 4E–F remain overrepresented when the background universe is restricted to the genes on each MSK-IMPACT panel version.
3. **Core manuscript analyses.** Calculates patient-level SV recurrence and subtype frequencies, pathway-frequency matrices, two-sided Fisher exact tests, and two-sided Mann–Whitney U tests from authorized de-identified inputs.

The exact manuscript-ready summary tables are provided in `results/`. Patient-level and controlled-access genomic data are not redistributed.

## Repository structure

```text
config/     Panel membership, recurrent-gene set, and pathway definitions
docs/       Input-file requirements and data provenance
results/    Validated Supplementary Tables S4 and S5
scripts/    Analysis scripts
```

## Installation

Python 3.10 or later is recommended.

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Reproduce the pathway-background analysis

This analysis uses only files included in the repository:

```bash
python scripts/pathway_panel_background_analysis.py
```

The command writes `results/pathway_panel_background_analysis.xlsx`.

## Reproduce the core manuscript analyses

`scripts/core_manuscript_analyses.py` provides four concise subcommands: `frequencies`, `categorical`, `continuous`, and `pathway-matrix`. Required input schemas and counting rules are documented in [`docs/CORE_ANALYSIS_INPUTS.md`](docs/CORE_ANALYSIS_INPUTS.md). For example:

```bash
python scripts/core_manuscript_analyses.py categorical \
  --input /path/to/aggregate_2x2_counts.csv \
  --output results/categorical_tests.csv
```

Protected patient-level inputs are not included in the repository.

## Reproduce the WGS–panel gene-space benchmark

Obtain the source cohort files described in [`docs/INPUTS.md`](docs/INPUTS.md), preserve their original sheet and column names, and run:

```bash
python scripts/wgs_panel_gene_space_analysis.py \
  --hayward-sv /path/to/hayward_sv.xlsx \
  --hayward-clinical /path/to/hayward_clinical.xlsx \
  --pcawg-sv /path/to/pcawg_sv.xlsx \
  --pcawg-key /path/to/pcawg_sample_key.xlsx \
  --pcawg-clinical /path/to/pcawg_clinical.tsv
```

The command writes `results/wgs_panel_gene_space_benchmark.xlsx`. The manuscript cohort contains 98 non-overlapping Hayward et al. cases and 107 PCAWG cases. See the input documentation for the cohort-exclusion and annotation requirements.

## Statistical methods

For each MSK-IMPACT version, the pathway analysis uses a one-sided upper-tail hypergeometric test with that panel's genes as the background universe. Benjamini–Hochberg correction is applied across the two displayed pathway groups within each panel version.

## Data availability

This repository contains no patient-level data. The Hayward et al. source files are associated with the original publication. PCAWG data access and use remain subject to the applicable ICGC/TCGA access conditions. Further information is available from the corresponding author upon request.

## License

The analysis code is released under the MIT License. Source datasets remain governed by their original terms and are not covered by this license.
