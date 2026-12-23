# Core manuscript analysis inputs

The core analysis script uses de-identified tables supplied by an authorized user. These protected tables are not included in the repository.

## Patient table

One row per patient after the manuscript's deduplication rules.

| Column | Description |
|---|---|
| `patient_id` | De-identified identifier used only to join authorized local files |
| `cohort` | Source cohort |
| `subtype` | Melanoma histologic subtype |

Additional clinical and genomic variables may remain in the authorized local table but are not required for frequency calculations.

## SV-event table

Long-format table containing at least:

| Column | Description |
|---|---|
| `patient_id` | De-identified identifier matching the patient table |
| `gene` | SV-affected HGNC gene symbol; may be missing for intergenic SVs |

Every SV record must retain its `patient_id`, including intergenic events without a gene annotation, so that patients harboring only intergenic SVs remain in SV-positive denominators. Repeated events affecting the same gene in one patient are counted once at the patient level.

## Categorical comparisons

Aggregate long-format 2×2 tables with columns `analysis_id`, `group`, `outcome`, and `count`. Each analysis must contain exactly two groups and two outcomes. The script applies a two-sided Fisher exact test.

## Continuous comparisons

Authorized patient-level long-format values with columns `analysis_id`, `group`, and `value`. Missing values are excluded without imputation. Each analysis must contain two independent groups. The script reports group sizes, medians, the Mann–Whitney U statistic, and the two-sided p value.

## Pathway-frequency matrix

The patient and SV-event tables described above are combined with `config/pathway_definitions.tsv` and filtered to genes in `config/recurrent_sv_genes.tsv`. For each subtype and recurrently SV-affected gene, the denominator is the number of patients harboring at least one SV in that subtype. Patients with multiple SVs affecting the same gene are counted once.

## Scope

The script reproduces the principal patient-level frequency calculations and statistical test families described in the manuscript. Manual functional classification of individual SVs, protein-domain diagrams, oncoprint layout, and final figure assembly are outside its scope.
