# ROSMAP Cross-Cohort Analysis: Cells Scored Against a Fixed SEA-AD-Derived Reference

**Scripts:** `src/rosmap_from_sea_ad_*.py`
**Input scores:** `single_cell_raw_data/ROSMAP_per_cell_celltypist/with_similarity_scores_raw_counts/`
**Date:** 2026-07-22

This report replicates the full analysis structure of
`scores/rosmap_loso_analysis_clinical_pathological/analysis_report.md` (ROSMAP within-cohort
leave-one-subject-out, 19 sections), but for the cross-cohort direction where ROSMAP cells are
scored against a **fixed reference built entirely from SEA-AD** (see
`scores/sea_ad_from_rosmap_analysis/analysis_sea_ad.md` for the reverse direction, and
`src/cross_cohort_scoring.md` / `src/disease_score_calculation.md` for the shared design).

---

## 1. What This Analysis Does

For each of 52 fine-grained ROSMAP brain cell subtypes: build 4 pseudobulk reference vectors
(one per SEA-AD label column) using **only SEA-AD subjects** (`AD_Pathology_binary`,
`Cognitive Status`, `Overall AD neuropathological Change`, `AD_cog_group`; raw counts from the
already-corrected `with_similarity_scores_raw_counts/` SEA-AD source), then score **every ROSMAP
cell** against those vectors via cosine similarity
(`src/rosmap_build_similarity_from_sea_ad_raw_counts.py`). No ROSMAP data was ever used to build
the reference — this is a genuine cross-cohort external-validation test, structurally identical
to (but the mirror image of) the SEA-AD-scored-from-ROSMAP direction.

The **primary diff score** used throughout this report is
`sim__AD_Pathology_binary__Yes − sim__AD_Pathology_binary__No`, chosen empirically: of the 4
candidate SEA-AD reference diffs, `AD_Pathology_binary` had the highest mean AUC (0.6685) against
ROSMAP's own `clinical_pathological_AD` label across all 52 cell types (vs. 0.6559–0.6577 for the
other three), so it plays the same "primary label" role that `clinical_pathological_AD` plays in
the LOSO report's own title.

Since ROSMAP is the **scored** cohort here (not the reference cohort), it retains full native
metadata parity with the original LOSO analysis — APOE genotype, sequencing batch, and every
pathology/cognition continuous variable are all available, unlike the SEA-AD-scored direction
where several LOSO sections (APOE, batch effect) had to be marked "not applicable." This report
therefore follows the LOSO report's full variable lists throughout, not the reduced SEA-AD-side
versions.

---

## 2. Input Data

- **Reference side (SEA-AD):** `single_cell_raw_data/SEA_AD_per_cell_celltypist/with_similarity_scores_raw_counts/{cell_type}.h5ad` — raw UMI counts (`layers["UMIs"]`, already overwritten into `.X`), 83 donors, 4 label columns.
- **Scored side (ROSMAP):** `single_cell_raw_data/ROSMAP_per_cell_celltypist/with_similarity_scores_raw_counts/{cell_type}.h5ad` — raw counts (`.X`, no layers), 427 unique subjects, 18 `sim__` columns per cell type (2+3+5+8 classes across the 4 label columns).
- **Ground truth:** ROSMAP's own `clinical_pathological_AD` column (`AD_with_Plaques` / `NCI_with_No_Plaques` / `False`), read directly from `.obs` — no join needed.
- **Record counts match the LOSO report exactly**, confirming correct subject/label alignment despite the completely different scoring mechanism: 20,998 total subject×cell-type records, 3,777 `AD_with_Plaques`, 3,432 `NCI_with_No_Plaques`, 13,789 `False`.

---

## 3. Calculations Step by Step

Identical recipe to the LOSO report (see `src/disease_score_calculation.md`), except the
reference vectors are fixed (built once from all 83 SEA-AD donors) rather than rebuilt per
held-out ROSMAP subject:

1. Collapse per-cell `sim__AD_Pathology_binary__{Yes,No}` to per-(subject, cell type) means.
2. `diff = mean_AD_sim − mean_NCI_sim`.
3. Filter to `AD_with_Plaques` / `NCI_with_No_Plaques` subjects only (drop `False`).
4. AUC (ROC), Mann-Whitney U, Cohen's d per cell type; BH-FDR across the 52 cell types.
5. Bootstrap 95% CI on AUC (2000 stratified resamples, Section 17).

---

## 4-5. Results: Primary Discrimination (clinical_pathological_AD)

**Files:** `subject_scores.csv`, `cell_type_stats.csv`, `cell_type_stats_with_ci.csv`,
`auc_barplot.png`, `boxplots_top20.png`, `boxplots_all_celltypes.png`, `auc_bootstrap_forest_plot.png`

### 4.1 Summary

| | This report (SEA-AD ref → ROSMAP) | LOSO report (ROSMAP within-cohort) |
|---|---|---|
| Cell types analyzed | 52 | 52 |
| Cell types with AUC > 0.65 | 33 | 20 |
| Cell types with FDR < 0.05 | 49 / 52 | 48 / 52 |
| Cell types with bootstrap CI excluding chance | 49 / 52 | (not computed in LOSO report at this granularity) |
| Top AUC | 0.740 (`L3-5_RORB_PCBP3_IL1RAPL2`) | 0.755 (`Micro_P2RY12_GLDN`) |
| AD subjects per cell type | 59–78 | 59–78 (identical — same ROSMAP labels) |
| NCI subjects per cell type | 53–68 | 53–68 (identical) |

**Cross-cohort discrimination is comparable to within-cohort LOSO discrimination** — remarkable
given the reference here was built entirely from an independent cohort (SEA-AD) sequenced on a
different platform, with zero ROSMAP data contributing to the reference vectors. The *breadth* is
essentially identical (49 vs. 48 of 52 cell types reach FDR < 0.05); cross-cohort scoring even
clears the AUC > 0.65 bar for *more* cell types (33 vs. 20), though its single best AUC (0.740) is
slightly below LOSO's best (0.755).

### 4.2 Full ranked results (top 10 by AUC)

| Cell type | AUC | 95% CI | FDR p-value | Cohen's d | n AD | n NCI |
|---|---|---|---|---|---|---|
| L3-5_RORB_PCBP3_IL1RAPL2 | 0.740 | [0.658, 0.820] | 0.000024 | 0.906 | 70 | 66 |
| Macro_F13A1_COLEC12 | 0.739 | [0.655, 0.817] | 0.000024 | 0.866 | 77 | 68 |
| InN_VIP_SCML4 | 0.737 | [0.652, 0.818] | 0.000024 | 0.848 | 73 | 67 |
| L3-5_RORB_GABRG1_KCNH7 | 0.726 | [0.638, 0.810] | 0.000047 | 0.782 | 74 | 67 |
| L2-3_CUX2_ACVR1C_THSD7A | 0.722 | [0.636, 0.803] | 0.000047 | 0.782 | 76 | 68 |
| L5-6_FEZF2_NXPH2_CDH8 | 0.717 | [0.623, 0.805] | 0.000095 | 0.755 | 69 | 62 |
| Oligo_MOG_FRY | 0.717 | [0.628, 0.800] | 0.000088 | 0.802 | 71 | 66 |
| L3-5_RORB_GABRG1_PLCH1 | 0.716 | [0.619, 0.796] | 0.000088 | 0.754 | 71 | 65 |
| L3-5_RORB_GABRG1_PTPRO | 0.715 | [0.628, 0.798] | 0.000088 | 0.737 | 74 | 66 |
| L6_FEZF2_SYT6_PTPRT | 0.713 | [0.626, 0.803] | 0.000088 | 0.743 | 73 | 66 |

Bottom of the ranking: `PC_P2RY14_GRM8` (AUC 0.547, FDR 0.356, CI includes chance) and
`L2-3_CUX2_NTNG1_PALMD` (AUC 0.582, FDR 0.093) are the only 2 (of 52) cell types failing FDR<0.05,
plus `Astro_AQP4_OSMR` (0.598) borderline.

![All 52 cell types ranked by AUC (clinical_pathological_AD)](auc_barplot.png)

![Top 20 cell types: diff score by AD vs NCI](boxplots_top20.png)

![All 52 cell types: diff score by AD vs NCI, ordered by AUC descending](boxplots_all_celltypes.png)

### 4.3 Key findings

**Cell-type-class pattern differs from LOSO.** LOSO's top 5 were all glial (2 microglia, 2
oligodendrocytes, 1 astrocyte). Here, the top 5 are dominated by **excitatory neurons** (3 of 5:
`L3-5_RORB_PCBP3_IL1RAPL2`, `L3-5_RORB_GABRG1_KCNH7`, `L2-3_CUX2_ACVR1C_THSD7A`), plus one myeloid
(`Macro_F13A1_COLEC12`) and one interneuron (`InN_VIP_SCML4`). Microglia (`Micro_P2RY12_GLDN`,
`Micro_P2RY12_APBB1IP`) — the top performers in *both* the LOSO report and the reverse
cross-cohort direction (`analysis_sea_ad.md`) — are present but mid-ranked here, not top-5. This
suggests the SEA-AD-derived reference captures a somewhat different (though clearly overlapping
and still highly significant) slice of the transcriptional AD signal than the ROSMAP-native LOSO
score or the ROSMAP→SEA-AD direction.

### 4.4 Conclusion

The SEA-AD-derived score discriminates ROSMAP's own confirmed AD from NCI subjects across
**49 of 52 cell types** (FDR < 0.05), a breadth matching within-cohort LOSO despite the reference
having never seen any ROSMAP data. This is strong evidence that the transcriptional AD signature
captured by the SEA-AD reference generalizes across cohort, platform, and clinical-assessment
pipeline. The shift in *which* cell types carry the strongest signal (excitatory neurons here vs.
glia in LOSO) is the most notable qualitative difference and is picked up again in Section 13
(gene importance).

---

## 6. Diff Score by cogdx (Cognitive Diagnosis)

**Files:** `boxplot_diff_by_cogdx_{overall,top10}.png`

Subject-level `cogdx_label` counts (retained subjects): NCI=146, AD_pure=144, MCI_pure=102,
AD_other=16, Other_dementia=11, MCI_other=8. Descriptive only (no formal statistical test run, matching the LOSO report's own APOE/refined-label convention) — diff score increases monotonically from NCI through MCI to AD_pure in the overall boxplot, consistent with the primary AUC finding.

![Diff score by cogdx_label, all 52 cell types combined](boxplot_diff_by_cogdx_overall.png)

![Top 10 cell types: diff score by cogdx_label](boxplot_diff_by_cogdx_top10.png)

---

## 7. Diff Score by clinical_pathological_AD

Already covered by Sections 4-5 above, since `clinical_pathological_AD` is this report's primary
ground truth (chosen to match the LOSO report's own title/target exactly).

---

## 8. Refined Label: Splitting "False" into NCI_with_Plaques / AD_with_No_Plaques

**Files:** `boxplot_diff_by_refined_label_{overall,top10}.png`

Subject-level refined label counts: False_other=242, AD_with_Plaques=78, NCI_with_No_Plaques=68,
AD_with_No_Plaques=22, NCI_with_Plaques=17. As in the LOSO report, `NCI_with_Plaques`
(preclinical AD: amyloid present, no symptoms) sits between the two clean groups in the ordered
boxplot, and `AD_with_No_Plaques` (clinical dementia, no confirmed amyloid) likewise falls between
`NCI_with_No_Plaques` and `AD_with_Plaques` — the score behaves as a graded pathology axis, not a
binary switch, exactly as found in the LOSO report.

![Diff score by refined clinical-pathological label, all 52 cell types](boxplot_diff_by_refined_label_overall.png)

![Top 10 cell types: diff score by refined label](boxplot_diff_by_refined_label_top10.png)

---

## 9. APOE Genotype Analysis

**Files:** `boxplot_diff_by_apoe_{overall,top10}.png`

Subject-level APOE genotype counts: e3/e3=252, e3/e4=97, e2/e3=55, e2/e4=10, e4/e4=8, e2/e2=3.
Descriptive only (no formal test, matching the LOSO script's convention). This is unavailable in
the reverse cross-cohort direction (`analysis_sea_ad.md` marks APOE "Not Applicable" since SEA-AD
lacks a genotype column) — this report recovers it because ROSMAP, not SEA-AD, is the scored
cohort here.

![Diff score by APOE genotype, all 52 cell types](boxplot_diff_by_apoe_overall.png)

![Top 10 cell types: diff score by APOE genotype](boxplot_diff_by_apoe_top10.png)

---

## 10. Metadata Correlation Analysis

**Files:** `metadata_spearman_results.csv`, `metadata_kruskal_results.csv`,
`heatmap_spearman_all_celltypes.png`, `heatmap_kruskal_all_celltypes.png`

Full LOSO variable list used (12 continuous, 6 categorical) since ROSMAP has full metadata parity.

**Top Spearman hits (continuous, by FDR):**

| Variable | Cell type | rho | FDR |
|---|---|---|---|
| cts_mmse30_lv | L3-5_RORB_PCBP3_IL1RAPL2 | −0.316 | 7.6e-08 |
| tangsqrt_est_8reg | L3-5_RORB_PCBP3_IL1RAPL2 | 0.309 | 9.3e-08 |
| gpath | L3-5_RORB_PCBP3_IL1RAPL2 | 0.300 | 2.2e-07 |
| nft | L3-5_RORB_PCBP3_IL1RAPL2 | 0.281 | 1.7e-06 |
| plaq_n | L3-5_RORB_PCBP3_IL1RAPL2 | 0.277 | 1.9e-06 |

Notably, the same cell type that tops the primary AUC ranking (`L3-5_RORB_PCBP3_IL1RAPL2`) also
tops the raw metadata correlation ranking, across the last-MMSE-score, tau tangle, tangle count,
and global pathology variables — strong internal consistency.

**Top Kruskal-Wallis hits (categorical, by FDR):** all top hits are `batch` (H=66–92, FDR as low
as 6.7e-10) — see Section 11.

![Spearman rho: diff vs continuous metadata, all 52 cell types](heatmap_spearman_all_celltypes.png)

![Kruskal-Wallis -log10(FDR): diff vs categorical metadata, all 52 cell types](heatmap_kruskal_all_celltypes.png)

---

## 11. Batch Effect Analysis

**Files:** `boxplot_diff_by_batch_{overall,top10}.png`

Kruskal-Wallis across 18 sequencing batches (n≥5 subjects each): **H = 947.8, p ≈ 1.3×10⁻¹⁹⁰** —
an enormous effect, dwarfing every pathology-variable association found in Section 10. Sequencing
batch is by far the single strongest categorical predictor of the diff score anywhere in this
analysis. This motivates Section 12's covariate adjustment.

![Diff score by sequencing batch, all 52 cell types combined](boxplot_diff_by_batch_overall.png)

![Top 10 cell types: diff score by batch](boxplot_diff_by_batch_top10.png)

---

## 12. Covariate-Adjusted Significance Analysis (OLS: PMI + batch + sex)

**Files:** `metadata_partial_regression_results.csv`, `metadata_adjustment_comparison.csv`,
`heatmap_partial_regression_tstat.png`

`diff ~ variable + pmi + C(sex) + C(batch)` fit per (cell type, variable), 624 pairs tested.

| Significance status | Count |
|---|---|
| robust (significant raw and adjusted) | 332 |
| lost after adjustment (confounder-driven) | 56 |
| gained after adjustment | 26 |
| not significant either way | 210 |

**332 of 624 pathology-variable associations survive full batch+PMI+sex adjustment** — despite
batch's enormous marginal effect (Section 11), the majority of raw pathology correlations are
*not* simply batch artifacts. Top adjusted hits: `nft` (t=6.57, `L6_FEZF2_SYT6_PTPRT`),
`tangsqrt_est_8reg` (t=6.58, `L3-5_RORB_PCBP3_IL1RAPL2`), `gpath` (t=6.03,
`L6_FEZF2_SYT6_PTPRT`), `cts_mmse30_lv` (t=−6.04, `L3-5_RORB_PCBP3_IL1RAPL2`) — the same
tau/pathology/cognition variables and cell types that topped the raw Spearman ranking in Section
10 remain significant after adjustment, confirming these are genuine biological associations, not
batch confounding.

![Adjusted t-statistic heatmap (OLS controlling for PMI + batch + sex)](heatmap_partial_regression_tstat.png)

---

## 13. Gene Importance Analysis: Genes Driving the SEA-AD Cross-Cohort Diff Score

**Files:** `gene_importance/{per_cell,pseudobulk}/{cell_type}.csv`

Vectorized partial correlation of the `sim__AD_Pathology_binary` diff score against every gene,
controlling for PMI, sex, and batch (full covariate set available since ROSMAP is the scored
cohort). Two parallel analyses per cell type: per-cell (CPM-normalized single cells) and
pseudobulk (per-subject sum-then-CPM). Gene selection via dynamic knee-point detection on the
FDR curve, matching the LOSO script exactly.

### 13.1 Scale

| | per-cell | pseudobulk |
|---|---|---|
| Total FDR≤0.05 genes (52 cell types) | 457,724 | 417,330 |
| Mean per cell type | 8,802 | 8,026 |
| Knee-selected (conservative) total | 9,471 | 296 |
| Mean knee-selected per cell type | 182.1 | 5.7 |

The raw FDR≤0.05 count is enormous (a large majority of all tested genes in most cell types) —
expected given per-cell analyses have tens of thousands of observations and therefore extreme
statistical power to detect even trivially small effect sizes. The knee-selected counts (which
pick the inflection point of the sorted FDR curve rather than a fixed threshold) are far more
informative: ~180 genes per cell type at single-cell resolution, collapsing to ~6 at pseudobulk
resolution once per-cell noise is averaged away.

### 13.2 Mitochondrial genes dominate the top hits — an important caveat

**61% of top-10 gene hits per cell type are mitochondrial genes (MT-ND1/2/3/4, MT-CO1/2/3,
MT-CYB, MT-ATP6) at per-cell resolution, rising to 64% at pseudobulk resolution.** For the #1 AUC
cell type (`L3-5_RORB_PCBP3_IL1RAPL2`), 9 of the top 10 hits in both analyses are mitochondrial
genes. This is a well-known technical confound in single-cell/single-nucleus data — mitochondrial
transcript fraction reflects cell stress, dissociation artifacts, and nuclear vs. whole-cell
capture differences at least as much as disease biology — and it is **not** fully explained away
by the PMI/sex/batch covariate adjustment already applied. Any biological interpretation of these
gene rankings should discount the mitochondrial genes as a likely technical signal rather than a
novel AD finding, consistent with mitochondrial dysfunction being a recognized but non-specific
correlate of tissue/cell quality in postmortem brain scRNA-seq.

### 13.3 The standout non-mitochondrial hit: NRXN3

Excluding mitochondrial genes, the strongest and most consistent hit for the top cell type is
**NRXN3** (Neurexin 3, a presynaptic cell-adhesion gene), appearing in the top 10 of *both* the
per-cell (r=−0.478, FDR≈0) and pseudobulk (r=−0.642, FDR=2.5×10⁻⁴⁰) analyses, with a negative
sign (higher expression → more NCI-like). Synaptic gene dysregulation is a well-established
hallmark of AD pathology (synapse loss correlates with cognitive decline more tightly than plaque
burden), making NRXN3 a biologically plausible, non-technical AD-associated finding that survives
both the per-cell and pseudobulk analyses independently.

---

## 14. Subject-Subject Similarity Network (All Subjects, All 52 Cell Types)

**Files:** `subject_celltype_diff_matrix_filled.csv`, `subject_similarity_{cosine,pearson}.csv`,
`subject_network_communities.csv`, `community_vs_true_label_{cosine,pearson}.csv`,
`subject_similarity_network_{cosine,pearson}_by_{true_label,community}.png`,
`subject_similarity_clustermap_{cosine,pearson}.png`,
`scatter_cosine_vs_pearson_similarity.png`, `community_composition_barplot_cosine.png`

392/427 subjects retained (≥80% cell-type coverage), median-filled. Cosine vs. Pearson agreement:
r=0.540. Louvain found 6 cosine communities (sizes 98/71/48/51/24/100) and 5 Pearson communities.

**ARI (community vs. true_label): cosine=0.006, pearson=0.009 (all 3 classes); cosine=0.049,
pearson=0.027 (AD vs. NCI only, n=133).** Communities built from the full 52-cell-type profile do
**not** recover disease status — essentially the same null result as the LOSO report's equivalent
section, confirming this is a property of the network-construction approach (equal-weighting all
52 cell types, most of which carry weak signal) rather than something specific to either scoring
method.

![Cosine vs Pearson subject-pair similarity agreement](scatter_cosine_vs_pearson_similarity.png)

![Subject similarity network (cosine) - colored by true_label](subject_similarity_network_cosine_by_true_label.png)

![Subject similarity network (cosine) - colored by Louvain community](subject_similarity_network_cosine_by_community.png)

![Subject similarity network (Pearson) - colored by true_label](subject_similarity_network_pearson_by_true_label.png)

![Subject similarity network (Pearson) - colored by Louvain community](subject_similarity_network_pearson_by_community.png)

![Subject x subject cosine similarity clustermap](subject_similarity_clustermap_cosine.png)

![Subject x subject Pearson similarity clustermap](subject_similarity_clustermap_pearson.png)

![true_label composition per community (cosine graph)](community_composition_barplot_cosine.png)

---

## 15. Subject-Subject Similarity Network — AD Subjects Only, Important Cell Types Only

**Files:** `subject_celltype_diff_matrix_AD_important_filled.csv`,
`subject_similarity_{cosine,pearson}_AD_important.csv`,
`subject_network_communities_AD_important.csv`,
`community_vs_{cogdx_label,apoe}_{cosine,pearson}_AD_important.csv`,
`subject_similarity_network_{cosine,pearson}_AD_important_by_{cogdx,community}.png`,
`subject_similarity_clustermap_{cosine,pearson}_AD_important.png`

33 "important" cell types (AUC > 0.65) — notably more than LOSO's 20, consistent with Section 4's
broader top tier. Restricting to `AD_with_Plaques` subjects (78 → 68 after coverage filter) and
these 33 cell types: 5 cosine communities (sizes 24/8/14/15/7), 5 Pearson communities.

**All 68 retained AD subjects have `cogdx_label = AD_pure`** (zero variance — these are, by
definition of `AD_with_Plaques`, cases confirmed on both clinical and pathological criteria), so
the cogdx ARI is degenerate (0.000/0.000 for both metrics) — not a finding about network
structure, simply a consequence of the label definition. APOE genotype composition per community
is reported in `community_vs_apoe_cosine_AD_important.csv` for qualitative inspection (Section 16
tests it formally).

![AD-only network (cosine, important cell types) - by cogdx_label](subject_similarity_network_cosine_AD_important_by_cogdx.png)

![AD-only network (cosine) - by Louvain community](subject_similarity_network_cosine_AD_important_by_community.png)

![AD-only network (Pearson, important cell types) - by cogdx_label](subject_similarity_network_pearson_AD_important_by_cogdx.png)

![AD-only network (Pearson) - by Louvain community](subject_similarity_network_pearson_AD_important_by_community.png)

![AD-only subject x subject cosine similarity clustermap (important cell types)](subject_similarity_clustermap_cosine_AD_important.png)

![AD-only subject x subject Pearson similarity clustermap (important cell types)](subject_similarity_clustermap_pearson_AD_important.png)

---

## 16. Community Metadata Comparison (AD-Only Network, Section 15)

**File:** `community_metadata_comparison.csv`

42 tests (12 continuous + 2 ordinal via Kruskal-Wallis, 7 nominal via chi-square, ×2 community
assignments). **Zero survive FDR < 0.05** (closest: `community_pearson` × `sex`, chi2=9.59,
raw p=0.048, not FDR-significant). `Pathologic_diagnosis_of_AD`, `clinical_diagnosis`,
`pathological_diagnosis`, and `cogdx_broad` were all skipped (zero variance among AD-confirmed
subjects, as in Section 15). Note: `AD_cogdx_group` was not present in the cached subject
metadata table and was skipped — a minor gap since every other nominal variable it would
correlate with was already zero-variance in this AD-only subset.

---

## 17. Bootstrap Confidence Intervals and Power Analysis

**Files:** `cell_type_stats_with_ci.csv`, `auc_bootstrap_forest_plot.png`,
`community_power_analysis.csv`

**AUC bootstrap (2000 iterations):** 49/52 cell types have 95% CI excluding chance (0.5) —
identical count to the raw FDR<0.05 tally in Section 4, and matching LOSO's own breadth.

![Per-cell-type AUC with bootstrap 95% CI (n_iter=2000)](auc_bootstrap_forest_plot.png)

**Community power analysis (Section 16 follow-up):** of 32 testable variables, 31 are
**underpowered** (observed effect size below the 80%-power minimum-detectable-effect threshold at
n=68) and only 1 (`community_pearson` × `apoe_label`, observed w=0.589 vs. MDES=0.536) is a
**well-powered null** — meaning the AD-only, important-cell-type network genuinely shows no APOE
substructure detectable by Pearson-graph communities, not merely an underpowered test. Every other
null result in Section 16 should be read as "insufficient power to rule out a real effect,"
consistent with the LOSO report's own community-power conclusions at similarly small n.

---

## 18. Orthogonal Validation Against GWAS/DisGeNET AD Gene Sets

**Files:** `gwas_reference_gene_sets.json`, `gene_gwas_overlap_results.csv`,
`gwas_overlap_barplot_ad_direction.png`

Reference gene sets reused as-is from the cached
`scores/sea_ad_from_rosmap_analysis/gwas_reference_gene_sets.json` (GWAS_Catalog_2025 "Alzheimers
Disease" 112 genes, GWAS_Catalog_2025 "Late-Onset Alzheimers Disease" 46 genes, DisGeNET
"Alzheimer's Disease" 1982 genes) rather than re-fetching from Enrichr — these are cohort-agnostic
human gene symbol lists, not specific to any scoring pipeline. Hypergeometric overlap test between
each cell type's FDR-significant AD/NCI-driving genes (Section 13/19) and each reference set,
background = that cell type's tested-gene universe.

**105 of 624 tests (52 cell types × 2 analyses × ~6 direction/reference-set combos) reach FDR <
0.05**, overwhelmingly against DisGeNET (the largest, broadest reference set — 1982 genes)
and overwhelmingly in the **AD direction** (28 of the top 30 hits by p-value are `direction=AD`).
Top hit: `Macro_F13A1_COLEC12` (per-cell, AD-direction genes vs. DisGeNET, overlap 324/1253
reference genes in the tested universe, FDR=1.4×10⁻¹¹). `Micro_P2RY12_GLDN` — the top cell type in
both the LOSO report and the reverse cross-cohort direction — also reaches strong significance
here (FDR=6.8×10⁻⁷), providing convergent orthogonal support across all three analyses that this
cell type's AD-driving genes are enriched for independently-curated AD risk genes, not just an
artifact of this particular scoring pipeline.

![AD-driving gene overlap with GWAS_Catalog_2025 'Alzheimers Disease' set, per-cell, ordered by AUC](gwas_overlap_barplot_ad_direction.png)

---

## 19. GSEA Pathway Enrichment on Gene-Importance Rankings

**Files:** `gene_importance/gsea/{per_cell,pseudobulk}/{cell_type}/*` (per-cell-type prerank/ORA
results), `gene_importance/gsea/summary_sig_genes.csv`,
`gene_importance/gsea/summary_prerank_pathways.csv`, and the cross-cell-type summary plots below.

Prerank GSEA (`gseapy`, 1000 permutations, `GO_Biological_Process_2023`, `KEGG_2021_Human`,
`Reactome_2022`, `MSigDB_Hallmark_2020`) on the full t-stat-ranked gene list per cell type, plus
Enrichr ORA on the FDR-significant AD/NCI gene lists. Ran cleanly across all 52 cell types × 2
analyses (104 runs); only 2 of 104 hit a transient Enrichr network error on the ORA step alone
(caught and skipped per the script's own error handling — prerank results, which don't depend on
Enrichr, are complete for all 104).

### 19.1 Scale

| | per-cell | pseudobulk |
|---|---|---|
| Pathways tested (52 cell types) | 228,381 | 259,507 |
| Significant (FDR≤0.05) | 2,021 | 2,776 |
| Mean significant per cell type | 38.9 | 53.4 |
| Top cell type by n significant pathways | PC_P2RY14_GRM8 (291) | Endo_CLDN5_SLC7A5 (686) |

### 19.2 The most recurrent pathways are translation/ribosome-related — consistent with Section 13's mitochondrial caveat

The pathways hitting FDR<0.05 in the *most* cell types are dominated by protein-translation
machinery: `Cytoplasmic Translation`, `Peptide Chain Elongation`, `Eukaryotic Translation
Termination/Elongation/Initiation`, `Cap-dependent Translation Initiation`,
`GTP Hydrolysis And Joining Of 60S Ribosomal Subunit`, and (pseudobulk) `KEGG Ribosome` and
`Response To Metal Ions` — each recurring in 14-24 of 52 cell types. This mirrors Section 13.2's
mitochondrial-gene finding: ribosomal/translation and mitochondrial genes are both classic
markers of general cell stress/metabolic state in postmortem single-nucleus data, so their
dominance here should likewise be read primarily as a broad, non-cell-type-specific correlate of
tissue condition rather than an AD-specific pathway signature — though translational dysregulation
is also independently documented in AD pathology, so this caveat tempers rather than nullifies the
finding.

![Significant genes per cell type (per-cell)](gene_importance/gsea/summary_sig_genes_counts_per_cell.png)

![Significant genes per cell type (pseudobulk)](gene_importance/gsea/summary_sig_genes_counts_pseudobulk.png)

![Significant pathway counts per cell type (per-cell)](gene_importance/gsea/summary_prerank_pathway_counts_per_cell.png)

![Significant pathway counts per cell type (pseudobulk)](gene_importance/gsea/summary_prerank_pathway_counts_pseudobulk.png)

![Dot plot - most recurrent significant pathways (per-cell)](gene_importance/gsea/dotplot_top_pathways_per_cell.png)

![Dot plot - most recurrent significant pathways (pseudobulk)](gene_importance/gsea/dotplot_top_pathways_pseudobulk.png)

![NES heatmap - top pathways x cell types (per-cell)](gene_importance/gsea/heatmap_top_pathways_per_cell.png)

![NES heatmap - top pathways x cell types (pseudobulk)](gene_importance/gsea/heatmap_top_pathways_pseudobulk.png)

---

## 20. Comparing the 4 SEA-AD Reference Labels

**Script:** `src/rosmap_from_sea_ad_compare_references_scores.py`

### 20.1 Motivation

Section 4 picked `AD_Pathology_binary` as the primary reference diff by highest *mean* AUC across
52 cell types against `clinical_pathological_AD`, then every later section (6-19) uses only that
one reference. This mirrors the exact same soft multiple-comparisons concern raised in the reverse
direction's own Section 19: does that choice agree with the other 3 candidate SEA-AD references
(`Cognitive_Status`, `Overall_ADNC`, `AD_cog_group`), or would a different reference tell a
different story? This section checks agreement at the **score level** — donor-level diff
correlation, cell-type AUC ranking correlation, and top-cell-type overlap — using only data
already on disk (no new h5ad writes needed, since all 4 references' `sim__` columns are already
embedded in `with_similarity_scores_raw_counts/*.h5ad`).

**Scope note:** the reverse direction's equivalent section (`analysis_sea_ad.md` Section 19) also
reran the full gene-importance and GSEA pipelines for its 3 non-selected references (~4 hours of
GSEA compute per reference in this repo's experience building Section 19 above). Rerunning that
for 3 more references here would cost on the order of 12+ hours of additional compute. Given the
score-level comparison below already answers the primary question (do the 4 references broadly
agree?) with a clear, consistent answer, that additional gene/pathway-level rerun was not performed
for this direction — flagged here transparently rather than silently omitted. If a deeper
per-gene/per-pathway check is wanted, it can be added by rerunning
`rosmap_from_sea_ad_gene_importance.py` and `rosmap_from_sea_ad_gsea.py` with each of the other 3
reference diffs substituted for `AD_Pathology_binary`.

### 20.2 Score-Level Agreement

Donor-level `diff` correlates very strongly between every reference pair (Spearman, median across
52 cell types):

| Reference pair | Median r | Min-max |
|---|---|---|
| `Overall_ADNC` vs `AD_cog_group` | **0.996** | 0.817-1.000 |
| `Cognitive_Status` vs `AD_cog_group` | 0.982 | 0.714-0.997 |
| `Cognitive_Status` vs `Overall_ADNC` | 0.965 | 0.320-0.995 |
| `AD_Pathology_binary` vs `AD_cog_group` | 0.964 | 0.657-0.989 |
| `AD_Pathology_binary` vs `Overall_ADNC` | 0.958 | 0.468-0.988 |
| `AD_Pathology_binary` vs `Cognitive_Status` | 0.958 | 0.372-0.991 |

The same pattern as the reverse direction emerges: **`Overall_ADNC` and `AD_cog_group` are nearly
interchangeable (r=0.996)** — expected, since `AD_cog_group` is literally the intersection label of
ADNC × Cognitive Status — **while `AD_Pathology_binary` (the collapsed pure-pathology binary) is
the most consistent outlier**, though the gap here is much smaller than in the reverse direction
(0.958-0.964 vs. the other three, compared to 0.904-0.941 there) — all 4 SEA-AD references agree
more closely with each other than the 4 ROSMAP references did in the reverse direction.

![Median donor-diff correlation between the 4 SEA-AD reference diffs](reference_diff_correlation_heatmap.png)

The reference-first AUC summary shows all 4 references work comparably well, and — notably
different from the reverse direction — **`AD_Pathology_binary` is not just the reference chosen
for highest mean AUC, it also has the highest FDR-significant-cell-type count against both ROSMAP
ground truths tested:**

| Reference label | Ground truth | n FDR-sig / 52 | Mean AUC |
|---|---|---|---|
| `AD_Pathology_binary` | `cogdx_broad_AD_vs_NCI` | 45 | 0.601 |
| `Overall_ADNC` | `cogdx_broad_AD_vs_NCI` | 39 | 0.596 |
| `Cognitive_Status` | `cogdx_broad_AD_vs_NCI` | 41 | 0.596 |
| `AD_cog_group` | `cogdx_broad_AD_vs_NCI` | 36 | 0.594 |
| `AD_Pathology_binary` | `Pathologic_diagnosis_of_AD` | 46 | 0.590 |
| `Overall_ADNC` | `Pathologic_diagnosis_of_AD` | 37 | 0.584 |
| `AD_cog_group` | `Pathologic_diagnosis_of_AD` | 36 | 0.581 |
| `Cognitive_Status` | `Pathologic_diagnosis_of_AD` | 37 | 0.581 |

Cell-type AUC ranking correlation between reference pairs confirms the same ordering:
`Overall_ADNC`/`AD_cog_group` agree most (rho=0.987), the pathology-binary reference agrees least
with any other (rho=0.824-0.866), and top-10 cell-type Jaccard overlap is highest within the
ADNC/cog_group/cognitive-status trio (0.55-0.74) and lowest for any pair involving
`AD_Pathology_binary` and either `Overall_ADNC` or `AD_cog_group` (0.38).

![Cell-type AUC ranking correlation between references, ground truth = Pathologic_diagnosis_of_AD](reference_celltype_auc_correlation_heatmap_Pathologic_diagnosis_of_AD.png)

![Cell-type AUC ranking correlation between references, ground truth = cogdx_broad_AD_vs_NCI](reference_celltype_auc_correlation_heatmap_cogdx_broad_AD_vs_NCI.png)

### 20.3 Conclusion

**The 4 candidate SEA-AD reference diffs are not fully interchangeable, but the divergence is
smaller and structured differently than in the reverse direction.** `Overall_ADNC` and
`AD_cog_group` are near-duplicates by construction; `Cognitive_Status` sits close to both;
`AD_Pathology_binary` is a mild, consistent outlier in donor-score and cell-type-ranking
correlation — **but unlike the reverse direction, the "outlier" reference here is also the
best-performing one** by both mean AUC and FDR-significant cell-type count. This means Section
4's choice of `AD_Pathology_binary` as primary was not merely a matter of picking the reference
most different from the others; it was picked because it is measurably the strongest predictor of
ROSMAP's own labels among all 4 real candidates, and the other 3 references would have told a very
similar (if slightly weaker) story throughout Sections 6-19 had any of them been chosen instead.

---

## Overall Conclusion

**A pseudobulk reference built entirely from 83 SEA-AD donors discriminates ROSMAP's own confirmed
AD from NCI subjects across 49 of 52 brain cell subtypes** (FDR<0.05, bootstrap CI excluding
chance), a breadth matching within-cohort LOSO (48/52) despite the reference never having seen a
single ROSMAP cell. This is the central finding of the report: the transcriptional AD signature
captured cross-cohort generalizes across platform, cohort, and independent clinical-assessment
pipelines.

**What the score measures.** The primary `sim__AD_Pathology_binary` diff behaves as a graded
pathology axis, not a binary switch (Section 8's refined-label ordering, Section 6's cogdx
gradient), and correlates with amyloid/tau/cognition variables that survive full batch+PMI+sex
adjustment (Section 12) despite an enormous raw batch effect (Section 11) — evidence the score
tracks real disease biology, not merely technical variation.

**Which cell types carry the most signal.** Excitatory neuron subtypes (`L3-5_RORB_*`,
`L2-3_CUX2_*`) top the primary AUC ranking here, a genuine qualitative shift from the LOSO
report's and the reverse cross-cohort direction's glial-dominated (microglia/oligodendrocyte)
top tier — though microglia remain solidly significant and top the GWAS/DisGeNET orthogonal
validation (Section 18), suggesting the two approaches are picking up overlapping but not
identical facets of the same underlying signal.

**Gene- and pathway-level caveats.** Both the gene importance (Section 13) and GSEA (Section 19)
analyses are dominated by mitochondrial and ribosomal/translation genes/pathways respectively —
recognized general correlates of cell stress and postmortem tissue condition in single-nucleus
data, not AD-specific findings on their own. The standout non-technical hit, **NRXN3** (synaptic
gene, Section 13.3), and the GWAS/DisGeNET enrichment surviving FDR correction in over 100 tests
(Section 18) are the more trustworthy biological signals in this report.

**Breadth vs. depth.** Subject-similarity networks built from all 52 cell types equally do not
recover disease status (Section 14, ARI≈0) — the signal is broad but heterogeneous in strength
across cell types, so naive equal-weighting dilutes it. Restricting to the 33 "important"
(AUC>0.65) cell types and AD-confirmed subjects (Section 15) still finds no significant community
structure against APOE or cognitive severity, and the power analysis (Section 17) shows most of
these null results are genuinely underpowered at n=68, not evidence of absence.

**Raw-counts fix.** The bug this whole direction was built to fix (silent fallback to
log-normalized `.X` instead of raw SEA-AD UMI counts when building the reference) changed
individual similarity values substantially (correlation ≈0.91 vs. the old buggy scores) but left
top-line conclusions intact (Appendix) — a correctness fix, not one that overturns the story.

**Reference-label choice.** Section 20's score-level comparison of all 4 candidate SEA-AD
reference diffs found `AD_Pathology_binary` is not just the most different from the other 3 — it
is also the single best-performing one against ROSMAP's own labels, so the primary-label choice in
Section 1 was a genuine best-of-4 selection, not an arbitrary one, and the other 3 references would
have supported the same conclusions throughout this report, just slightly less strongly.

**Limitations.** As in the LOSO report, this analysis does not control for cell-type-composition
shifts between disease groups, and the SEA-AD reference and ROSMAP scored cohort differ in
sequencing platform, brain region sampling, and clinical assessment protocol — factors that could
either inflate or deflate the apparent cross-cohort generalization in ways not fully separable
from genuine biological signal with the data available here.

---

## Appendix: Preliminary Reference-Diff Selection

Before settling on `AD_Pathology_binary` as the primary reference diff (Section 1), all 4
candidate SEA-AD reference diffs were screened against multiple ROSMAP ground-truth targets
(`Pathologic_diagnosis_of_AD`, `cogdx_broad`) using `src/rosmap_from_sea_ad_build_auc_matrix.py`.
This also produced a before/after comparison against the pre-raw-counts-fix scores.

- `celltype_reflabel_discrimination.csv` / `celltype_reflabel_discrimination_old_buggy.csv` — the
  full 624-row (52 cell types × 4 ref diffs × 3 ground truths) discrimination matrices, new vs. old.
- Best single combination found in this preliminary screen: `Overall_ADNC` diff vs.
  `Pathologic_diagnosis_of_AD`, top cell type `Micro_P2RY12_GLDN` (AUC 0.725) — shown below. Note
  this differs from the report's primary combination (`AD_Pathology_binary` vs.
  `clinical_pathological_AD`, chosen for highest *mean* AUC across all 52 cell types, not highest
  single-cell-type AUC).

![Top 20 cell types: sim__Overall_ADNC diff vs Pathologic_diagnosis_of_AD](auc_barplot_top20.png)

![Micro_P2RY12_GLDN: diff score by Pathologic_diagnosis_of_AD (AUC=0.725)](boxplot_top_celltype.png)

![Before/after raw-counts fix: AUC and Spearman rho, old buggy vs new, across all 624 test rows](before_after_comparison.png)

The raw-counts fix changed individual similarity values substantially (mean abs diff ≈0.17,
correlation ≈0.91 for `sim__AD_Pathology_binary__Yes`) but left the overall AUC/Spearman
distribution highly correlated (0.85 / 0.84 across all 624 rows) — the same "correction changed
values but not top-line conclusions" pattern found in Section 13.3's before/after comparison of
this report's own primary combination.

---
