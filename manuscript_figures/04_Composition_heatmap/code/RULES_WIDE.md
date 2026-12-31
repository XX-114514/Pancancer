# Wider ICI version (04B/04D _wide): rules fixed before its output (2026-12-31). Requested by the user after the main version.
This departs from the project rule that lineage-enriched cohorts are not used for composition. Within-lineage states only, no major-lineage rows.
- Samples: gate_tumour, pretreatment or untreated, any capture. Metastasis-only cohort (GSE294273) stays excluded. BCC and CSCC are split by the library name in GSE123813.
- T and NK are separate parents. T denominator = TNK cells outside the two NK nodes (includes cycling/stress/unresolved clusters, which may hold a few NK cells). NK denominator = the two NK nodes.
- Masked as missing: NK in CD3-sorted, T-enriched and T-only captures and in CD8-sorted samples; T in CD8-sorted samples; stromal and endothelial in CD45-enriched captures.
- Everything else as in RULES.md: >=20 parent cells, patient mean, >=3 patients, unweighted cancer reference, epsilon 0.001.
- Columns with only the T block are a separate slice. Clustering is within slice, on enrichment. Rows are clustered within lineage.
- Check: dataset-level proportions inside BRCA and HNSC, whole-tissue against enriched.
- Amendment (code fix, before any output): one GSE123813 patient has both BCC and CSCC libraries and is counted once in each cancer, by library.
