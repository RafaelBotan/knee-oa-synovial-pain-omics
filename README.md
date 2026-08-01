# knee-oa-synovial-pain-omics

Analysis code for: **An epithelial–mesenchymal transition-like synovial stromal-remodeling
programme associated with knee osteoarthritis pain: exploratory transcriptomic discovery and
spatial analysis.**

A multi-dataset reanalysis of publicly available transcriptomic data. The discovery cohort (n = 10)
is treated as exploratory; inference rests on an independent, patient-level spatial cohort.

> **v2.0.0 (August 2026)** adds the full analysis behind the revised manuscript: detection (LOQ)
> filtering, Freedman–Lane permutation of residuals adjusting for age and nuclei count, a targeted
> family of six with Holm correction alongside an exploratory family of 150 with Benjamini–Hochberg,
> abundance- and detection-matched null gene sets, a within-patient contrast, and a per-gene view of
> the OA-versus-healthy comparison. Several claims in v1.0.0 did not survive that reanalysis and were
> withdrawn; see **Which script produces which reported number** below.

## Datasets

| GEO | Tissue / model | Role |
|---|---|---|
| GSE99662 | Knee OA synovium, high vs low pain (n = 10) | Discovery (exploratory) |
| GSE248454 | Knee OA synovium, GeoMx WTA spatial, 16 more- vs 16 less-pain (Philpott 2025) | **Independent corroboration** |
| GSE89408 | Knee synovium, OA vs healthy (n = 50) | Disease dissociation |
| GSE283079 | Knee OA synovium, OA subtypes (n = 36 OA) | Inflammatory/fibrotic context |
| GSE176308 | Knee OA synovium scRNA-seq (3 patients) | Fibroblast context (exploratory) |
| GSE157364 | Synovial fibroblasts + monocyte-derived macrophages, ACP±TNF | Exploratory (Discussion only) |
| GSE176223 | Knee OA synovium, painful vs non-painful sites | Portability (supplement) |

## Core pipeline (`scripts/`)

Run sequentially; fixed seed `20260312`.

| # | Script | Description |
|---|---|---|
| 00–02 | install / download / QC-preprocess | dependencies, GEO download (MD5), QC |
| 03 | `03_discovery_deseq2.R` | DESeq2 + apeglm on GSE99662 |
| 03b/03c | `03b_…`, `03c_…` | preranked fgsea (GO/Reactome/KEGG/Hallmark) |
| 04/04b | `04_…`, `04b_…` | scRNA fibroblast context (descriptive) |
| 05 | `05_acp_mechanism.R` | exploratory ACP analysis |
| 06 | `06_disease_dissociation.R` | OA-vs-healthy enrichment |
| 07 | `07_pathotype_continuous.R` | inflammatory/fibrotic contextualization |
| S1–S3 | `S1…`–`S3…` | supplementary portability/WGCNA/miRNA analyses |

## Robustness & independent corroboration (`scripts/_gate/`)

Discovery robustness (exact phenotype-label permutation, leave-one-out, ranking-metric
reconciliation) and the first pass at the spatial cohort GSE248454 (CAMERA, patient-label
permutation, composition control). See `scripts/_gate/README.md`. These analyses are retained for
provenance; the spatial results reported in the revised manuscript come from `scripts/revision2/`,
which adds detection filtering and covariate adjustment and supersedes them.

## Revision analyses (`scripts/revision2/`)

Everything added for the revised manuscript. Each script writes a `.log` next to it, and those logs
are committed, so every reported number can be traced to the run that produced it. The figure
scripts assert their inputs against Table 2 before plotting and abort on any mismatch;
`verify_legends.R` re-checks all 33 numerical claims in the three figure legends against the source
tables.

| Script | What it does |
|---|---|
| `reanalysis_loq.R` | Detection filtering against the limit of quantification; validates the Q3 scale against the deposited raw counts |
| `reanalysis_confirm.R`, `integrity_checks.R` | Independent recomputation and internal consistency checks |
| `freedman_lane.R`, `final_fast.R` | Freedman–Lane permutation of residuals (same permutation across all genes), four-model covariate decomposition, B = 10,000 |
| `balance_and_robustness.R` | Covariate balance between pain groups; sensitivity to the zero-nuclei region |
| `robustness_fixed.R` | Abundance- and detection-matched null gene sets, leave-one-patient-out, patient-level bootstrap |
| `paired_within_patient.R` | Within-patient compartment contrast (immune to patient-level confounders) |
| `recheck_discovery.R`, `regen_enrichment_table.R` | Recomputation of the discovery enrichment under the pre-specified apeglm ranking |
| `leading_edge.R`, `matrisome_sens.R` | Leading-edge composition and sensitivity to structural ECM genes |
| `perm_highB.R` | Higher-B permutation for the Monte-Carlo intervals |
| `fig*.R`, `compose_figs.py`, `verify_legends.R` | Figures, assembled at final print size, plus the legend verifier |

## Which script produces which reported number

| Reported quantity | Script | Output |
|---|---|---|
| 38 exploratory DEGs (35 up, 3 down) | `03_discovery_deseq2.R` | `results/tables/GSE99662_deseq2_all_results.csv` |
| Discovery Hallmark-EMT NES = 1.885, p<sub>adj</sub> = 0.0022 | `revision2/regen_enrichment_table.R` | `results/tables/revision2/enrichment_Hallmark_preranked_REGENERATED.csv` |
| Spatial Hallmark-EMT, adjusted p and the four-model decomposition | `revision2/freedman_lane.R`, `revision2/final_fast.R` | `results/tables/revision2/final_four_models.csv` |
| Holm over the targeted family of six (0.0102 and 0.0054) | derived from the above | `results/tables/revision2/TABLE2.md` |
| Exploratory scan, 50 Hallmark sets × 3 compartments | `revision2/freedman_lane.R` | `results/tables/revision2/freedman_lane_hallmarks.csv` |
| CAMERA competitive test (Hallmark family) | `scripts/_gate/` + `revision2/` | `results/tables/revision2/camera_hallmark_family.csv` |
| OA-vs-healthy competitive rank test, NES = −1.65, p<sub>adj</sub> = 0.039 | `06_disease_dissociation.R` | `results/tables/GSE89408_disease_dissociation.csv` |
| Per-gene OA-vs-healthy differences (16 lower / 14 higher) | `revision2/fig3b_heatmap.R` | `results/tables/revision2/Fig3B_per_gene_OA_vs_healthy.csv` |
| Module score vs inflammatory activation, ρ = −0.56 | `07_pathotype_continuous.R` | `results/tables/GSE283079_correlation_results.csv` |

`results/tables/GSE89408_fgsea_pain_validation_v2.csv` was removed in v2.0.0. It was an orphan
output of a script that is not part of this repository, and its NES (−1.697) differed in the second
decimal from the value reported in the manuscript (−1.65) purely because fgsea normalises against a
random permutation null and that run was not seeded — the enrichment score itself is identical.
`GSE89408_disease_dissociation.csv`, written by `06_disease_dissociation.R`, is the canonical file.

## Requirements

- R 4.5 / Bioconductor 3.22
- Key packages: DESeq2, limma, edgeR, fgsea, GSVA, Seurat, msigdbr, readxl

## Data

Raw data are not included (see `data/README.md`); all datasets are public on NCBI GEO and are
downloaded by `scripts/01_download_and_checksum.R`.

## Use of AI-assisted technologies

AI tools were used to assist with code generation and statistical review. All code was reviewed,
validated, and executed by the authors, who take full responsibility for the content. Per ICMJE
guidelines, AI tools do not meet authorship criteria.

## License

MIT
