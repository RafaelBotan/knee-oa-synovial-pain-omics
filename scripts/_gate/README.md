# Independent validation & robustness analyses

Reproducible R scripts for the robustness and independent-corroboration analyses reported in the
manuscript. Paths are relative to the repository root; run from there. A fixed seed (20260312) is
used throughout.

## Discovery robustness (GSE99662)
- `discovery_gate.R` — leave-one-out and label-permutation robustness of the Hallmark-EMT enrichment.
- `exact_perm.R` — exact phenotype-label permutation across all 252 balanced 5-vs-5 relabelings
  (weighted GSEA enrichment score; Welch-t and limma moderated-t ranking variants).
- `perm_gsea_es.R`, `perm_pure.R`, `perm_only.R` — sample-label permutation variants (pure-R and
  limma-based) of the EMT enrichment.
- `recon_ranking.R` — reconciliation of the preranked-enrichment ranking metric (apeglm shrunken
  LFC/SE vs DESeq2 Wald statistic).

## Independent corroboration (GSE248454; Philpott et al. 2025, GeoMx WTA spatial)
- `inspect_philpott.R`, `inspect2_philpott.R`, `inspect3_philpott.R` — dataset/annotation inspection.
- `philpott_validation.R` — per-compartment module score, enrichment, and permutation.
- `philpott_patientlevel.R` — patient-level CAMERA (correlation-aware) + EMT label-permutation.
- `composition_control.R` — adjustment for fibroblast-identity content and region cellularity.
- `philpott_controls.R` — full Hallmark specificity scan; `philpott_figure.R` — main figure.

## Other
- `gse157364_meta.R` — GSE157364 cell-model/tissue metadata check.
- `probe.R`, `debug_deseq.R`, `debug2.R` — environment/probe utilities.

Note: these analyses were run under R 4.5.3 with Bioconductor 3.22; some scripts use pure-base-R or
`limma::squeezeVar` implementations to remain robust to a local compiled-package instability.
