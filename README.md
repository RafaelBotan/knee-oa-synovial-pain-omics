# knee-oa-synovial-pain-omics

Analysis code for: **An epithelial–mesenchymal transition (EMT)-like synovial stromal-remodeling
transcriptomic axis associated with knee osteoarthritis pain: exploratory transcriptomic discovery
with independent spatial corroboration.**

A multi-dataset reanalysis of publicly available transcriptomic data. The discovery cohort (n = 10)
is treated as exploratory; inference rests on an independent, patient-level spatial cohort.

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
reconciliation) and the independent spatial corroboration in GSE248454 (CAMERA, patient-label
permutation, composition control). See `scripts/_gate/README.md`.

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
