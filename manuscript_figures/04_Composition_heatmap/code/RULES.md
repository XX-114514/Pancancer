# 04A-04D composition heatmaps: rules fixed before any output (2026-12-31)
Guardrail cards read: annotation, stats, server.
- Labels: Atlas31 L4 v1.4 / ICI Atlas v2 L4 v1, clusters with l4_main_analysis=1 only. Rows = identity_node (the release's main view). state_node and cluster_node matrices are exported only; views are never summed.
- Fine-state denominator: all admitted cells of the same release group in the same sample, including cells without a node. Coverage is reported. A state that is alone in its group (always 1) is not drawn.
- Major-lineage denominator: all admitted non-epithelial cells of the sample (TME). Atlas31 contains no epithelial group; ICI epithelial cells are removed.
- Sample minimum: >=20 parent-lineage cells (fine states), >=100 TME cells (major lineages). Below = missing, never zero. Zero cells with a sufficient denominator = true zero.
- Atlas samples: tumour, composition_valid, matched to metadata, site = primary_organ_site. Metastatic, tumour-thrombus and unspecified sites are excluded. If a patient has an untreated/pretreatment sample, documented on/after-treatment samples of that patient are dropped; treated-only patients are kept.
- ICI samples: gate_composition_backbone (tumour, whole-tissue capture), phase pre or explicitly untreated, primary site not contradicted. Lineage-enriched query cohorts are not used for composition.
- Patient value = unweighted mean of that patient's eligible sample proportions. Cancer value = unweighted mean of patients.
- Cancer x lineage shown only with >=3 patients, else missing (grey). A cancer needs >=3 patients in the TME denominator to be a column.
- Reference = unweighted mean of the cancer values that are not missing. Enrichment = log2((p+e)/(ref+e)), e = 0.001. Sensitivity e = 0.0001, 0.0005, 0.005, 0.01.
- Other sensitivities: Atlas without treated samples; Atlas with all tumour sites; patient-weighted reference; parent minimum 50; ICI all pretreatment tumours including enriched cohorts (fine states only).
- Order: average linkage, Euclidean distance on unclipped fine-state enrichment (pairwise-complete), columns once per cohort, rows within lineage; the proportion figure reuses the order of the enrichment figure.
- Descriptive only. No test is performed.
