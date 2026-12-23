# Input files and provenance

The WGS–panel benchmark requires patient-level source files that are not redistributed in this repository. The script expects the original field names used in the analysis.

## Hayward et al. cohort

- **SV file:** supplementary SV table from Hayward et al., filtered to remove cases represented in PCAWG. Expected sheet: `Table_S3`; header row: 2.
- **Clinical file:** supplementary sample table from Hayward et al., similarly filtered. Expected sheet: `Table_S1`; header row: 2.
- Required SV fields include `analyzed_sample_id`, `sv_id`, `category`, breakpoint context, gene, chromosome, and position fields.
- Required clinical fields include `Donor ID` and `subtype`.
- Final non-overlapping manuscript cohort: 98 patients (76 cutaneous, 15 acral, and 7 mucosal melanomas).

## PCAWG cohort

- **Annotated SV file:** one or more annotation rows per variant record. Expected sheet: `Sheet1`.
- **Sample key:** links ICGC specimen identifiers to melanoma subtype. Expected sheet: `Sheet1`; header row: 3.
- **Clinical file:** tab-separated PCAWG clinical table containing `Sample ID`.
- Repeated annotation rows with identical sample, coordinates, alleles, and SV class are collapsed while retaining the union of breakpoint-associated genes.
- Final manuscript cohort: 107 patients (86 cutaneous, 20 acral, and 1 mucosal melanoma); one cutaneous melanoma had no reported SVs and is retained in patient-level denominators.

## Panel definitions

`config/msk_impact_panel_membership.tsv` records gene membership for the nested 341-, 410-, 468-, and 505-gene MSK-IMPACT versions used in the analysis. It was derived from the supplementary panel definitions accompanying the MSK 50K study.

## Recurrent-gene input

`config/recurrent_sv_genes.tsv` contains the 47 unique genes recurrently affected by SVs in Supplementary Table S1. It contains no sample identifiers or patient-level information.

## Interpretation

The benchmark assesses potential representation in targeted-panel **gene space**. It does not estimate breakpoint-level detection sensitivity because version-specific capture regions and baited intronic intervals were unavailable.
