# SEA-AD Cross-Cohort Analysis: Cells Scored Against a Fixed ROSMAP-Derived Reference

**Scripts:** `src/sea_ad_*.py`
**Input scores:** `single_cell_raw_data/SEA_AD_per_cell_celltypist/with_similarity_scores/`
**Date:** 2026-07-16

---

## 1. What This Analysis Does

This report analyzes SEA-AD single-cell data that was scored, cell by cell, against a **fixed reference built entirely from ROSMAP** (`src/calculating_disease_score_of_sea_ad_from_rosmap.ipynb`; see `src/cross_cohort_scoring.md`). Unlike the companion report `scores/rosmap_loso_analysis_clinical_pathological/analysis_report.md` (within-cohort leave-one-subject-out, where each ROSMAP subject is scored against a reference built from the *other* ROSMAP subjects), this is a genuine **cross-cohort external validation**: no SEA-AD donor's own data was ever used to build the reference vectors it is being compared against, and no SEA-AD label was used to train anything. The question this report asks is simple and strong: *does a disease score trained purely on ROSMAP generalize to a completely unseen cohort, sequenced on different platforms, with independent clinical assessment?*

The reference was built from 4 ROSMAP clinical/pathological label columns (`Pathologic_diagnosis_of_AD`, `cogdx_label`, `cogdx_broad`, `AD_cogdx_group`), each split into classes, each class's pseudobulk expression vector computed by averaging all ROSMAP subjects assigned to it. Every SEA-AD cell was CPM-normalized and scored (cosine similarity) against every one of those class vectors, producing `sim__{ref_label}__{class}` columns in each cell's `.obs`. This report treats those `sim__` columns as raw material and asks which combination of (ROSMAP reference label, SEA-AD's own independent ground truth) shows the strongest cross-cohort signal, then goes deep on that combination with the same statistical toolkit used in the ROSMAP report: AUC ranking, metadata correlation, covariate-adjusted regression, gene-level partial correlation, GSEA pathway enrichment, subject-similarity networks, bootstrap confidence intervals, and orthogonal GWAS validation.

52 fine-grained CellTypist cell subtypes are analyzed, the same 52 used throughout the ROSMAP report.

---

## 2. Differences From the ROSMAP Within-Cohort LOSO Design

### 2.1 Cross-cohort fixed-reference scoring vs. LOSO

The ROSMAP report's LOSO design rebuilds the reference 427 times per cell type (once per held-out subject), because reference and scored population are the same cohort and leakage must be prevented. Here, reference (ROSMAP) and scored population (SEA-AD) are entirely disjoint cohorts, so no leave-one-out loop is needed or possible - every SEA-AD donor is scored against the same fixed reference vectors. This is a *stronger* form of held-out evaluation than LOSO (the reference has literally never seen any SEA-AD data), at the cost of introducing a genuine batch/platform difference between reference and test data that a within-cohort design does not have.

### 2.2 Input data structure differences

- Subject/donor column is `Donor ID`, not `subject`.
- Similarity scores are already present as `sim__{ref_label}__{class}` columns in `.obs` - no pkl reconstruction, no per-cell barcode alignment needed. This is *simpler* than the ROSMAP pipeline's `load_loso_diff_series()`.
- Raw counts live in `adata.layers["UMIs"]`, not `"counts"`.
- **No batch/library column and no APOE genotype column exist anywhere in the SEA-AD data** (confirmed by direct inspection of all 52 files). Both are dropped from every downstream analysis, not approximated.
- SEA-AD carries its own independent AD pathology and cognitive assessment fields (`AD_Pathology_binary`, `Cognitive Status`, `Overall AD neuropathological Change`, `Braak`, `CERAD score`, `Thal`, `Overall CAA Score`) - none of these were used anywhere in building the ROSMAP reference, making them clean, independent validation targets.
- Donor counts per cell type range 42-83 (median ~83, 83 unique donors total), versus ROSMAP's ~427 - expect meaningfully less statistical power throughout, especially in regression and network sections.

### 2.3 Why a data-driven AUC matrix replaces a single hardcoded primary label

The ROSMAP report analyzes one label (`clinical_pathological_AD`) throughout. Here there are 4 candidate ROSMAP reference labels and 3 independent SEA-AD ground-truth targets - 12 plausible combinations, with no *a priori* reason to prefer one. Section 4 below computes discrimination for all of them and empirically selects the strongest, rather than assuming an answer.

### 2.4 Sections dropped or merged relative to the ROSMAP report

- **Section 9 (APOE genotype)** and **Section 11 (batch effect)** are kept as numbered stubs with a one-paragraph note - no APOE or batch column exists in SEA-AD data, so there is nothing to test.
- The ROSMAP report's separate `_top10`/`_all_celltypes` boxplot script pairs are consolidated into one script per label here (overall + top10 + all-52 panels), since the split was a historical artifact, not a methodological choice.
- Section 12's continuous-variable table is deliberately thin under strict ROSMAP parity (`Age at Death`, `PMI` only - SEA-AD has no plaque/tangle counts or cognitive-decline slopes); a beyond-parity Section 12b extends the same OLS design to ordinal-coded pathology staging variables so the section still has substance.

---

## 3. Input Data

### 3.1 The h5ad files and sim__ columns

52 files at `single_cell_raw_data/SEA_AD_per_cell_celltypist/with_similarity_scores/{cell_type}.h5ad`. Each carries up to 24 `sim__{ref_label}__{class}` columns (23 in `Astro_AQP4_OSMR.h5ad`, missing one `AD_cogdx_group` class - handled by per-file column-existence checks throughout, never assumed present).

### 3.2 The four reference-label diffs

| Reference label | Positive class | Negative class | Rationale |
|---|---|---|---|
| `Pathologic_diagnosis_of_AD` | `yes` | `no` | Simplest binary pathology label |
| `cogdx_broad` | `AD` | `NCI` | Cognition-based, coarse |
| `cogdx_label` | `AD_pure` | `NCI` | "Pure" AD cases only (excludes mixed/other dementia), mirroring ROSMAP's own `AD_with_Plaques`/`NCI_with_No_Plaques` pure-case philosophy |
| `AD_cogdx_group` | `yes_AD_pure` | `no_NCI` | Intersection of pathology-binary and cogdx axes - the tightest possible contrast |

### 3.3 The three SEA-AD ground-truth targets

| Target | Type | Definition |
|---|---|---|
| `AD_Pathology_binary` | Binary | Yes = {Intermediate, High} / No = {Reference, Not AD, Low} `Overall AD neuropathological Change` - confirmed to be exactly this collapse by direct inspection |
| `Cognitive_Status_binary` | Binary | Dementia vs. {No dementia, Reference} |
| `Overall_AD_neuropathological_Change` (ordinal) | Ordinal | Not AD(0) < Low(1) < Intermediate(2) < High(3); the 3 `Reference` donors excluded from this scale (enrolled as neurotypical is conceptually distinct from "assessed and found Not AD") |

Cohort: **83 unique donors** (48 female / 35 male, mean age at death 89.0 among the 80 non-Reference donors), `AD_Pathology_binary` 59 Yes / 24 No, `Cognitive Status` 41 No dementia / 39 Dementia / 3 Reference.

---

## 4. The AUC/Discrimination Matrix

**Script:** `src/sea_ad_build_auc_matrix.py`

### 4.1 Method

For each of 52 cell types x 4 reference-label diffs x 3 ground-truth targets: collapse per-cell diff to per-donor mean, then test discrimination. Binary targets use ROC-AUC + Mann-Whitney U + Cohen's d; the ordinal target uses Spearman rho (Reference donors excluded). BH-FDR is applied separately within each of the 12 (reference_label x ground_truth) families, across their 52 cell-type tests - never pooled across families.

### 4.2 Full ranked results

| Reference label | Ground truth | n FDR-sig / 52 | Mean AUC | Median AUC |
|---|---|---|---|---|
| `cogdx_broad` | `Cognitive_Status_binary` | **51** | **0.767** | **0.773** |
| `AD_cogdx_group` | `Cognitive_Status_binary` | 51 | 0.762 | 0.769 |
| `cogdx_label` | `Cognitive_Status_binary` | 50 | 0.764 | 0.772 |
| `AD_cogdx_group` | `AD_Pathology_binary` | 50 | 0.709 | 0.707 |
| `Pathologic_diagnosis_of_AD` | `AD_Pathology_binary` | 50 | 0.704 | 0.705 |
| `Pathologic_diagnosis_of_AD` | `Cognitive_Status_binary` | 49 | 0.738 | 0.740 |
| `cogdx_broad` | `AD_Pathology_binary` | 49 | 0.715 | 0.716 |
| `cogdx_label` | `AD_Pathology_binary` | 49 | 0.709 | 0.712 |

The ordinal target (`Overall AD neuropathological Change`, Spearman) shows the same broad pattern: all 4 reference labels correlate with it (mean |rho| 0.36-0.38, 50-51/52 cell types FDR-significant), confirming the signal isn't an artifact of one particular label choice.

![Discrimination matrix: AUC / |Spearman rho| per (reference_label x ground_truth) x cell_type](gene_importance/gsea/../../auc_matrix_heatmap.png)

### 4.3 Selection

**Winner: reference label `cogdx_broad`, ground truth `Cognitive_Status_binary`** (51/52 cell types FDR-significant, mean AUC 0.767). All 8 candidate pairs clear a strong bar (49-51/52 significant), which is itself the headline finding (Section 4.4) - but `cogdx_broad`/`Cognitive_Status_binary` is marginally the strongest and is used as "the" diff score for all remaining sections of this report (`selected_pair.json`).

**Caveat, stated explicitly:** this selection is a best-of-8 choice made on the same 52-cell-type data it is validated against (no independent train/test split for the selection step itself) - a soft form of multiple-comparisons optimism. Given that all 8 candidates clear FDR significance in the vast majority of cell types, this is a low-stakes caveat: the substantive finding (cross-cohort generalization) does not hinge on which of the 8 was picked.

### 4.4 Conclusion

**A ROSMAP-trained disease score generalizes to SEA-AD, a completely independent cohort, in 49-51 of 52 cell types regardless of which reference label or which SEA-AD ground truth is used.** This is a materially stronger result than anything in the ROSMAP LOSO report itself - the ROSMAP report's own within-cohort AUCs top out around 0.75-0.84 for its best individual cell types (Section 13.5 there), whereas here the *mean* AUC across all 52 cell types is 0.767. Cognition-based reference labels (`cogdx_broad`, `cogdx_label`, `AD_cogdx_group`) predict SEA-AD's own cognitive status slightly better than pathology-based labels predict SEA-AD's own pathology status - a genuinely interesting asymmetry, though the margin between the best and worst of the 8 pairs is modest (mean AUC 0.704-0.767) relative to how consistently all 8 beat chance.

### 4.5 Output Files

| File | Contents |
|---|---|
| `subject_scores_matrix_long.csv` | cell_type x reference_label x donor, long format, all 4 reference diffs |
| `celltype_reflabel_discrimination.csv` | Full 624-row (12 combos x up to 52 cell types) discrimination table |
| `subject_metadata.csv` | Cached union-of-52-h5ads donor metadata (83 donors) |
| `auc_matrix_heatmap.png` | 12 rows x 52 cols heatmap |
| `selected_pair.json` | Winning pair + full ranked comparison table |

---

## 5. Primary Result: diff Score Discrimination for the Selected Pair

**Script:** `src/sea_ad_build_auc_matrix.py` (materialization step)

Using the selected pair (`cogdx_broad` reference diff, `Cognitive_Status_binary` ground truth), per-cell-type AUC ranges from 0.555 (`Endo_CLDN5_SLC7A5`, the sole non-significant cell type) up to 0.837 (`L3-5_RORB_PCBP3_IL1RAPL2`).

Top 10 cell types:

| Cell type | AUC | p (MWU) | FDR | Cohen's d | n Dementia | n No-dementia |
|---|---|---|---|---|---|---|
| `L3-5_RORB_PCBP3_IL1RAPL2` | 0.837 | 3.1e-07 | 8e-06 | 1.42 | 35 | 44 |
| `Oligo_MOG_OPALIN` | 0.833 | 1.8e-07 | 8e-06 | 1.33 | 39 | 44 |
| `InN_PVALB_PDE3A` | 0.825 | 4.3e-07 | 8e-06 | 1.19 | 38 | 44 |
| `L6_FEZF2_SYT6_PTPRT` | 0.813 | 9.8e-07 | 9e-06 | 1.32 | 39 | 44 |
| `L2-3_CUX2_NTNG1_PALMD` | 0.810 | 6.9e-04 | 7.3e-04 | 0.83 | 18 | 24 |
| `InN_VIP_HS3ST3B1` | 0.809 | 1.3e-06 | 9e-06 | 1.13 | 39 | 44 |
| `InN_VIP_MEGF11_LHFP` | 0.809 | 1.3e-06 | 9e-06 | 1.20 | 39 | 44 |
| `L3-5_RORB_MKX_SCN5A` | 0.809 | 1.3e-06 | 9e-06 | 1.14 | 39 | 44 |
| `L2-3_CUX2_ACVR1C_THSD7A` | 0.808 | 1.5e-06 | 9e-06 | 1.15 | 39 | 44 |
| `L6_OPRK1_THEMIS_RGS6` | 0.808 | 1.5e-06 | 9e-06 | 1.20 | 39 | 44 |

Effect sizes here (Cohen's d 0.83-1.42 for the top 10) are considerably larger than the ROSMAP LOSO report's comparable top cell types, likely reflecting that this is a between-cohort comparison with cleaner separation in the reference-building step (whole ROSMAP cohorts per class, not per-subject-excluded folds).

![AUC ranked barplot, all 52 cell types](auc_barplot.png)
![diff score boxplots, top 20 cell types](boxplots_top20.png)

### Output Files

| File | Contents |
|---|---|
| `subject_scores.csv` | cell_type x donor rows for the selected pair (4224 rows) |
| `cell_type_stats.csv` | AUC, p-value, Cohen's d, FDR per cell type, AUC-sorted |
| `auc_barplot.png`, `boxplots_top20.png` | |

---

## 6. diff Score by Cognitive Status

**Script:** `src/sea_ad_plot_diff_by_cognitive_status.py`

The 3-level descriptive view (No dementia / Dementia / Reference, vs. the binary fold used for selection in Section 4). The pattern is consistent with Section 5: Dementia donors show higher diff scores across nearly all cell types, and the small Reference group (3 donors, 153 cell-type-rows) tracks closer to No dementia than to Dementia, consistent with its intended role as a neurotypical control group.

![Overall diff by Cognitive Status](boxplot_diff_by_cognitive_status_overall.png)
![Top 10 cell types: diff by Cognitive Status](boxplot_diff_by_cognitive_status_top10.png)
![All 52 cell types: diff by Cognitive Status](boxplot_diff_by_cognitive_status_all_celltypes.png)

---

## 7. diff Score by cogdx_broad-Derived Label, All 52 Cell Types

**Script:** `src/sea_ad_plot_diff_by_primary_label_all_celltypes.py`

The strictly binary Positive/Negative view for the selected pair (n=1973 Positive-class rows, n=2251 Negative-class rows across all cell-type x donor combinations), ordered by AUC. Separation is visibly cleanest in the top-ranked cell types from Section 5 and narrows toward `Endo_CLDN5_SLC7A5` at the bottom, matching the AUC ranking exactly by construction.

![Overall diff by primary label](boxplot_diff_by_primary_label_overall.png)
![Top 10 cell types](boxplot_diff_by_primary_label_top10.png)
![All 52 cell types](boxplot_diff_by_primary_label_all_celltypes.png)

---

## 8. diff Score by Overall AD Neuropathological Change (Refined/Ordinal Resolution)

**Script:** `src/sea_ad_plot_diff_by_neuropath_change.py`

The full 5-level pathology severity scale (Reference, Not AD, Low, Intermediate, High). Section 4.2 already showed this ordinal target correlates with the diff score (Spearman) about as strongly as the binary targets discriminate - this section visualizes that as a graded dose-response rather than a single boundary. Composition: High=1975, Intermediate=1022, Low=612, Not AD=462, Reference=153 (cell-type x donor rows).

![Overall diff by neuropathological change](boxplot_diff_by_neuropath_change_overall.png)
![Top 10 cell types](boxplot_diff_by_neuropath_change_top10.png)
![All 52 cell types](boxplot_diff_by_neuropath_change_all_celltypes.png)

### 8b. diff Score by Braak Stage (Tau Pathology)

**Script:** `src/sea_ad_plot_diff_by_braak.py`

`Overall AD neuropathological Change` (Section 8 above) is a composite amyloid+tau severity score; Braak staging is the tau-tangle-specific axis on its own (Reference, Braak 0, II-VI; SEA-AD's cohort has no Braak I donors). Composition across the 4224 cell-type x donor rows: Braak V=1678, Braak IV=1128, Braak VI=653, Braak III=304, Braak II=204, Reference=153, Braak 0=104 - this cohort is weighted heavily toward advanced tau pathology (Braak IV-VI = 82% of non-Reference rows), consistent with SEA-AD's enrollment strategy of oversampling higher Braak stages. Section 12b already showed Braak survives PMI+Sex-adjusted regression in 48/52 cell types; this section visualizes that association directly.

![Overall diff by Braak stage](boxplot_diff_by_braak_overall.png)
![Top 10 cell types: diff by Braak stage](boxplot_diff_by_braak_top10.png)
![All 52 cell types: diff by Braak stage](boxplot_diff_by_braak_all_celltypes.png)

---

## 9. APOE Genotype Analysis: Not Applicable

No APOE genotype column exists anywhere in the 52 SEA-AD h5ad files (confirmed by direct inspection). ROSMAP's Section 9 (`plot_diff_by_apoe*.py`) has no SEA-AD analog and is not run here. This is a genuine data-availability gap, not an oversight - the cross-cohort scoring notebook did not carry APOE genotype through from the source SEA-AD data.

---

## 10. Metadata Correlation Analysis

**Script:** `src/sea_ad_correlate_diff_with_metadata.py`

Only 2 continuous variables are available (`Age at Death`, `PMI`) vs. ROSMAP's 12 - SEA-AD's metadata schema carries no quantitative plaque/tangle counts or cognitive-decline slopes. Braak/CERAD/Thal/CAA are treated as categorical (Kruskal-Wallis), matching how the ROSMAP report treated its own ordinal `braaksc`/`ceradsc`.

**Continuous (Spearman):** 0/104 tests significant after FDR. The strongest raw hits (uncorrected) are `PMI` in a handful of interneuron subtypes (rho 0.30-0.36), none surviving correction.

**Categorical (Kruskal-Wallis):** 288/364 tests significant after FDR - a striking result. Breakdown of significant hits by variable:

| Variable | n cell types significant (of 52) |
|---|---|
| `Cognitive Status` | 51 |
| `AD_Pathology_binary` | 49 |
| `CERAD score` | 47 |
| `Thal` | 43 |
| `Braak` | 40 |
| `Overall CAA Score` | 29 |
| `Sex` | 29 |

Every SEA-AD AD-pathology and cognition variable associates with the diff score across nearly all cell types - the diff score is not narrowly tied to the one axis it was optimized to predict, but tracks the whole AD neuropathology/cognition syndrome. `Sex` also shows a significant association in 29/52 cell types; this is worth flagging as a potential confound to check against the covariate-adjusted results in Section 12.

![Spearman rho heatmap: diff vs continuous metadata](heatmap_spearman_all_celltypes.png)
![Kruskal-Wallis heatmap: diff vs categorical metadata](heatmap_kruskal_all_celltypes.png)

### Output Files

| File | Contents |
|---|---|
| `metadata_spearman_results.csv` | 104 rows (2 continuous vars x 52 cell types) |
| `metadata_kruskal_results.csv` | 364 rows (7 categorical vars x 52 cell types) |
| `heatmap_spearman_all_celltypes.png`, `heatmap_kruskal_all_celltypes.png` | |

---

## 11. Batch Effect Analysis: Not Applicable

No batch or sequencing-library column exists in the SEA-AD `.obs` data (the per-cell `sample_id`/`exp_component_name` index is a cell-level barcode string, not a donor-level batch identifier). ROSMAP's Section 11 (`plot_diff_by_batch.py`) has no SEA-AD analog and is not run here.

---

## 12. Covariate-Adjusted Significance Analysis (OLS: PMI + Sex Only)

**Script:** `src/sea_ad_partial_regression_analysis.py`

No batch covariate is available (Section 11), so the model here is `diff ~ target_var + PMI + C(Sex)` rather than ROSMAP's `diff ~ target_var + pmi + C(sex) + C(batch)`. Section 10 flagged `Sex` as independently associated with the diff score in 29/52 cell types - controlling for it here is important, not optional.

### 12a. Strict ROSMAP-parity table (Age at Death, PMI)

Only **4/104** tests significant after FDR (all `PMI`, all classified `gained_after_adjustment` - i.e. not significant in the raw Section 10 Spearman test, but reaching significance once Sex is controlled for). No pair is `robust` (significant both raw and adjusted) and none is `lost_after_adjustment`. This strict table is necessarily thin: SEA-AD offers only 2 continuous variables versus ROSMAP's 12, and max achievable n here (~83 donors) gives roughly 5x less power per cell type than ROSMAP even before missingness.

### 12b. Beyond-parity extension: ordinal pathology staging (marked explicitly as going past strict ROSMAP parity)

The same OLS design (`diff ~ ordinal_var + PMI + C(Sex)`) applied to numeric-coded Braak/CERAD/Thal/Overall CAA Score/Overall AD neuropathological Change: **202/260 tests significant** after FDR.

| Variable | n cell types significant (of 52) |
|---|---|
| `CERAD score` | 51 |
| `Overall AD neuropathological Change` | 50 |
| `Braak` | 48 |
| `Thal` | 48 |
| `Overall CAA Score` | 5 |

**This is the most important robustness check in the report**: every core AD pathology staging variable (CERAD, Braak, Thal, the composite neuropathological-change score) remains overwhelmingly significant across nearly all 52 cell types *after* controlling for PMI and Sex - the association in Sections 8 and 10 is not an artifact of sex composition or postmortem interval. `Overall CAA Score` (cerebral amyloid angiopathy) is the outlier, staying significant in only 5/52 cell types, suggesting the diff score tracks classic AD tau/amyloid-plaque pathology far more tightly than CAA specifically.

![Adjusted t-statistic heatmap (OLS controlling for PMI + Sex; 12a continuous + 12b ordinal combined)](heatmap_partial_regression_tstat.png)

### Output Files

| File | Contents |
|---|---|
| `metadata_partial_regression_results.csv` | 12a: t-stat, p-value, FDR per (cell_type x variable), 104 pairs |
| `metadata_partial_regression_results_12b.csv` | 12b: same, 260 pairs (5 ordinal vars x 52 cell types) |
| `metadata_adjustment_comparison.csv` | raw vs. adjusted status, 12a variables |
| `heatmap_partial_regression_tstat.png` | |

---

## 13. Gene Importance Analysis: Genes Driving the SEA-AD Cross-Cohort diff Score

**Script:** `src/sea_ad_gene_importance_analysis.py`

### 13.1 Method

Per cell type, two analyses: **per-cell** (diff computed directly from the two `sim__` columns per cell - no pkl, no barcode alignment needed, strictly simpler than ROSMAP's LOSO reconstruction) and **pseudobulk** (donor-level aggregation). Both use CPM-normalized `layers["UMIs"]` counts, vectorized partial correlation controlling for `[intercept, PMI, sex dummies]` (no batch - unavailable), BH-FDR, and dynamic knee-point gene selection, identical methodology to ROSMAP Section 13.

**New guardrail** (ROSMAP never needed this): per-cell analysis is skipped for cell types with <500 cells or <20 donors, with a `SKIPPED_low_n.txt` note written instead. This triggered for exactly the two cell types flagged during planning: `L2-3_CUX2_NTNG1_PALMD` (96 cells, 42 donors) and `L3-5_RORB_GABRG1_PTPRO` (393 cells, 67 donors). Pseudobulk still ran for both (donor counts clear the 10-donor pseudobulk filter). Result: **50/52 cell types have per-cell results, 52/52 have pseudobulk results.**

### 13.2 Results

Total genes selected: **10,989** (per-cell, summed across 50 cell types) and **373** (pseudobulk, summed across 52 cell types) - the same qualitative pattern as ROSMAP (per-cell's large-n design selects far more genes than the more conservative pseudobulk test).

Top hits are dominated by **mitochondrial genes** across multiple cell types, positively associated with the Dementia-class diff score - the same finding highlighted in the ROSMAP report's Section 13.8, now independently replicated in a different cohort:

| Cell type | Top per-cell genes (t-stat) |
|---|---|
| `L3-5_RORB_PCBP3_IL1RAPL2` (AUC 0.837) | MT-ND3 (t=17.4), MT-CO3 (t=16.7), MT-ATP6 (t=16.3), MT-CO2 (t=16.0), MT-ND4 (t=15.8) |
| `InN_PVALB_PDE3A` (AUC 0.825) | MT-ND4 (t=22.7), MT-ND3 (t=22.2), MT-ATP6 (t=21.9), MT-ND1 (t=20.9), MT-CO2 (t=20.8) |
| `Oligo_MOG_OPALIN` (AUC 0.833) | SLC38A2 (t=83.6), MT-ND3 (t=73.2), MT-ND4 (t=52.7), CLDND1 (t=52.5), USP31 (t=42.6) |

Per-cell/pseudobulk concordance is strong at the top of the AUC ranking: for `L3-5_RORB_PCBP3_IL1RAPL2` (the #1 cell type by AUC), 5 of 7 per-cell-selected genes and 5 of 6 pseudobulk-selected genes are shared (`MT-ATP6`, `MT-CO2`, `MT-CO3`, `MT-CYB`, `MT-ND3`) - the same mitochondrial signature survives both the large-n per-cell test and the conservative independent-donor pseudobulk test.

### 13.3 Conclusion

- **Mitochondrial transcript elevation in Dementia-class cells replicates across cohorts.** ROSMAP's LOSO analysis (within-cohort) and this SEA-AD cross-cohort analysis independently identify the same MT-ND/MT-CO/MT-ATP6/MT-CYB gene family as the top driver of the disease-similarity score, in different (though overlapping in cell-type composition) subsets of cell types. This cross-cohort replication is stronger evidence for the finding than either cohort alone.
- **The guardrail behaved as designed**: it silently would have produced a near-meaningless per-cell result for the two sparsest cell types; instead it flagged and skipped them while still running the better-powered pseudobulk test.

### 13.4 Output Files

| File | Contents |
|---|---|
| `gene_importance/per_cell/{cell_type}.csv` | gene, r, t_stat, pval, fdr_pval, selected, knee_rank - 50 files |
| `gene_importance/per_cell/{cell_type}_SKIPPED_low_n.txt` | 2 files, guardrail notes |
| `gene_importance/pseudobulk/{cell_type}.csv` | same structure, donor-level - 52 files |

---

## 14. Subject-Subject Similarity Network (Cross-Cell-Type diff Profiles)

**Script:** `src/sea_ad_subject_similarity_network.py`

### 14.1 Method

Each donor's diff score across all 52 cell types is a profile vector. Donor coverage was diagnosed first (histogram: 45-52 cell types covered per donor, median 51-52) rather than assuming ROSMAP's `MIN_CELLTYPE_FRAC=0.8` would transfer - it did: **all 83 donors retained** at the 0.8 threshold (>= 42/52 cell types), no lowering needed. Cosine and Pearson similarity, k-NN graph (k=12), Louvain community detection - identical method to ROSMAP Section 14.

### 14.2 Results

3 cosine communities (sizes 29/27/27), 4 Pearson communities. **ARI (community vs. true_label): cosine=0.164, pearson=0.110** - modest but genuinely non-trivial structure, in sharp contrast to the ROSMAP report's own Section 14 finding of ARI ~ 0 (null) on the same kind of analysis within ROSMAP alone.

Community composition (cosine): community 2 is 88.9% Negative-class donors (24/27), community 0 leans 72.4% Positive-class (21/29) - the network's unsupervised structure partially recovers disease status without ever being told the label.

![Subject network, colored by true_label (cosine)](subject_similarity_network_cosine_by_true_label.png)
![Subject network, colored by Louvain community (cosine)](subject_similarity_network_cosine_by_community.png)
![Community composition by true_label](community_composition_barplot_cosine.png)
![Cosine vs Pearson similarity clustermaps](subject_similarity_clustermap_cosine.png)

### 14.3 Conclusion

Cross-cell-type diff profiles carry real, unsupervised, disease-status-relevant structure in SEA-AD - a stronger result than the equivalent ROSMAP within-cohort analysis produced. This is consistent with Section 4's finding that the cross-cohort score generalizes well: if 51/52 individual cell types already discriminate, a joint 52-dimensional profile should carry more signal than any one dimension, and the network partially confirms that (ARI=0.164 is far from perfect clustering, but far from the ROSMAP report's null).

### 14.4 Output Files

| File | Contents |
|---|---|
| `subject_celltype_diff_matrix_filled.csv` | 83 x 52 donor x cell_type diff matrix, median-filled |
| `subject_similarity_cosine.csv`, `subject_similarity_pearson.csv` | 83x83 similarity matrices |
| `subject_network_communities.csv` | community assignments, degree, coverage |
| `community_vs_true_label_cosine.csv`, `..._pearson.csv` | crosstabs |

---

## 15. Subject-Subject Similarity Network: Positive-Class Donors, Important Cell Types Only

**Script:** `src/sea_ad_subject_similarity_network_primary_important_celltypes.py`

### 15.1 Method

SEA-AD's discrimination matrix (Section 4) is much stronger overall than ROSMAP's (mean AUC 0.767 vs. ROSMAP's more modest spread), so a fixed AUC>0.65 threshold (ROSMAP's Section 15 cutoff) would retain 51/52 cell types here - not a useful filter. Instead this section uses a quantile-based threshold retaining the top ~40% by AUC: **21 cell types, AUC >= 0.7786**. Restricted to the 39 Dementia-class donors, coverage-filtered (>=17/21 important cell types), k=8.

No APOE genotype or `cogdx_label`-equivalent exists in SEA-AD's own metadata for validation (unlike ROSMAP's Section 15, which validates against those). Validation targets here are SEA-AD's own richer-resolution pathology labels: `Overall AD neuropathological Change`, `Braak`, `CERAD score`, `Thal`.

### 15.2 Results

2 cosine communities (18/21), 3 Pearson communities. Among the 39 Dementia-class donors: 28 are High neuropathology, 7 Intermediate, 4 Low. **ARI (community vs. Overall AD neuropathological Change) = 0.030 (cosine), 0.014 (pearson); ARI vs. Braak = -0.011** - essentially null, unlike the all-donor network in Section 14.

### 15.3 Conclusion

Once the network is restricted to Dementia-only donors and the most discriminative cell types, community structure no longer aligns with finer pathology-severity gradations. This mirrors the ROSMAP report's own Section 15 finding (restricting to AD-only subjects also produced a near-null result there) and is consistent with Section 17's power analysis below: with only 39 donors split 2-3 ways, detecting a graded sub-structure effect is a fundamentally harder statistical problem than the binary Dementia-vs-not discrimination in Sections 4-5, which used the full 83-donor cohort.

### 15.4 Output Files

| File | Contents |
|---|---|
| `subject_celltype_diff_matrix_primary_important_filled.csv` | 39 x 21 diff matrix |
| `subject_similarity_cosine_primary_important.csv`, `..._pearson_...csv` | |
| `subject_network_communities_primary_important.csv` | |
| `community_vs_neuropath_change_cosine_primary_important.csv`, `..._pearson_...csv` | |

---

## 16. Community Metadata Comparison

**Script:** `src/sea_ad_compare_communities_metadata.py`

Kruskal-Wallis (continuous/ordinal) and chi-square (nominal) tests of the Section 15 community assignments against Age at Death, PMI, Braak, CERAD, Thal, CAA, Sex, AD_Pathology_binary, Cognitive Status, and neuropathological change (`Cognitive Status` itself could not be tested against these communities - no variance, since every donor in this Dementia-only cohort has the same Cognitive Status value by construction).

**Result: 0/18 tests significant after FDR.** Uncorrected, `CERAD score` shows the strongest raw signal against `community_cosine` (H=6.98, p=0.008) and `Age at Death` against `community_pearson` (H=8.59, p=0.014), but neither survives correction.

### Output Files

| File | Contents |
|---|---|
| `community_metadata_comparison.csv` | 20 rows (10 variables x 2 community columns), statistic, p-value, FDR |

---

## 17. Bootstrap Confidence Intervals and Power Analysis

**Scripts:** `src/sea_ad_bootstrap_auc_ci.py`, `src/sea_ad_community_power_analysis.py`

### 17.1 Bootstrap AUC CIs

Stratified bootstrap (N=2000 iterations) per cell type, using the same donor-level diff scores as Section 5. **51/52 cell types have a 95% CI that excludes chance (AUC=0.5)** - only `Endo_CLDN5_SLC7A5` (AUC=0.555, 95% CI [0.426, 0.684]) fails to exclude chance, consistent with it being the sole cell type not reaching FDR significance in Section 5. This is a remarkably high hit rate given SEA-AD's much smaller per-cell-type donor counts (42-83) than ROSMAP's (~427) - wider individual CIs would ordinarily be expected to push more cell types across the chance line, but the underlying effect sizes here (Section 5's Cohen's d up to 1.42) are large enough to remain detectable even with a smaller cohort.

![Bootstrap AUC forest plot, all 52 cell types](auc_bootstrap_forest_plot.png)

### 17.2 Power analysis (Section 16 follow-up)

Back-calculates observed effect size vs. minimum-detectable-effect-size (MDES, 80% power, alpha=0.05) for each Section 16 test. **All 18 testable comparisons are classified "underpowered"** (plausible real effect below the detection threshold at n=39) - none are "well-powered null." Given Section 15's cohort (39 Dementia-only donors split 2-3 ways), this is the expected outcome: the null result in Section 16 should be read as "not enough data to tell," not "no effect."

### Output Files

| File | Contents |
|---|---|
| `cell_type_stats_with_ci.csv` | AUC + 95% CI per cell type |
| `auc_bootstrap_forest_plot.png` | |
| `community_power_analysis.csv` | observed effect size, MDES, verdict per Section 16 test |

---

## 18. GSEA Pathway Enrichment on Gene-Importance Rankings

**Script:** `src/sea_ad_gene_importance_gsea.py`

### 18.1 Motivation

Section 13 ranks individual genes by their partial-correlation association with the SEA-AD cross-cohort diff score (t-statistic, per cell type). As in the ROSMAP report (`analysis_report.md` Section 19), pathway-level analysis is more robust than single-gene inspection: coordinated shifts across a whole pathway are harder to obtain by chance than any one noisy gene. This section runs the identical pipeline - pre-ranked GSEA (`gseapy.prerank`, full `t_stat`-ordered gene list) plus complementary Enrichr ORA on the FDR-significant gene subsets - for every available cell type x data type (`per_cell`, `pseudobulk`). Direction here is **Positive = Dementia-end, Negative = No-dementia-end** (the selected pair's ground truth, Section 5), not literally "AD"/"NCI" - see the script docstring.

### 18.2 Method

Identical to ROSMAP Section 19.2: 4 gene set libraries (`GO_Biological_Process_2023`, `KEGG_2021_Human`, `Reactome_2022`, `MSigDB_Hallmark_2020`), `min_size=10`, `max_size=500`, `permutation_num=1000`, `seed=42`. Positive NES = pathway enriched toward the Dementia end of the ranking; negative NES = enriched toward the No-dementia end. Complementary Enrichr ORA runs on the FDR<=0.05 significant gene subsets, split by direction (skipped if a sub-list has <5 genes).

Coverage: 50 `per_cell` cell types (2 skipped upstream by Section 13's low-n guardrail) + 52 `pseudobulk` cell types = 102 analyses, all complete.

### 18.3 Results: Prerank GSEA Overview

| Data type | Pathways tested (sum) | Significant FDR<=0.05 (sum) | Dementia-end hits | No-dementia-end hits |
|---|---|---|---|---|
| per_cell | 233,456 | 5,254 | 2,726 | 2,528 |
| pseudobulk | 257,477 | 4,262 | 2,030 | 2,232 |

**49/50** `per_cell` cell types and **52/52** `pseudobulk` cell types have at least one FDR-significant pathway - only `L3-5_RORB_MKX_DCC` returns zero in `per_cell` (and it still has pseudobulk hits). This near-universal pathway-level signal mirrors Section 4's headline finding (49-51/52 cell types FDR-significant on AUC) and stands in sharp contrast to the ROSMAP LOSO report, where only 42/52 cell types had at least one significant pathway in *both* data types and a recognizable low-signal cluster of interneuron subtypes returned nothing. The SEA-AD cross-cohort score is not just more discriminative on average (Section 4.4) - its pathway-level signal is also far more uniformly distributed across cell types.

![Significant pathway counts per cell type (per-cell)](gene_importance/gsea/summary_prerank_pathway_counts_per_cell.png)
![Significant pathway counts per cell type (pseudobulk)](gene_importance/gsea/summary_prerank_pathway_counts_pseudobulk.png)

### 18.4 Results: The Same Translation/Ribosome Technical Signature Recurs

Exactly as flagged in ROSMAP Section 19.4, the single most recurrent cross-cell-type finding here is **not** cell-type-specific biology: a broad translation/ribosome/nonsense-mediated-decay program dominates the most-recurrent-term lists in both `per_cell` and `pseudobulk` - *Peptide Chain Elongation*, *Eukaryotic Translation Elongation/Termination*, *Cap-dependent Translation Initiation*, *Selenocysteine Synthesis*, *SRP-dependent Cotranslational Protein Targeting to Membrane*, *Nonsense Mediated Decay*, *GTP Hydrolysis and Joining of 60S Ribosomal Subunit*, *KEGG Ribosome* - hitting 16-30 of the 50-52 cell types. `pseudobulk` additionally surfaces *MSigDB Hallmark Oxidative Phosphorylation* and *KEGG Ribosome* as the single most recurrent terms of all (32/52 and 30/52 cell types respectively).

**Caveat, carried over verbatim from ROSMAP Section 19.4:** this is a well-known GSEA failure mode reflecting global RNA-content/library-depth differences between Dementia-like and No-dementia-like cells or subjects, not a specific AD pathway effect. It should not be read as evidence that translation machinery is mechanistically central to AD here. That the *identical* signature (down to specific Reactome term names) recurs independently in a different cohort, scored against a completely different reference, is itself informative: it confirms this is a generic technical artifact of the scoring/ranking approach rather than something particular to the ROSMAP pipeline's own preprocessing.

A second, biologically more interesting layer sits just below the translation cluster in `pseudobulk`: *Oxidative Phosphorylation*, *Respiratory Electron Transport*, *TCA Cycle*, *Mitochondrial Biogenesis* recur in 25-32/52 cell types - consistent with, and likely the pathway-level echo of, the mitochondrial-gene finding already reported at the single-gene level in Section 13.2/13.3.

### 18.5 Results: Cell-Type-Specific Biology, and Direct Replication of ROSMAP Findings

Looking past the translation/ribosome cluster at the top-AUC cell types from Section 5 (excluding the generic terms from 18.4):

| Cell type | AUC | Direction | Notable enriched pathways (prerank, FDR<=0.05) |
|---|---|---|---|
| `Oligo_MOG_OPALIN` | 0.833 | No-dementia-end (per_cell) | Nicotine Addiction (NES=-3.08), Neuroactive Ligand-Receptor Interaction (NES=-2.86), Voltage Gated Potassium Channels (NES=-2.84), Taste Transduction (NES=-2.78), Neuronal System (NES=-2.74) |
| `InN_PVALB_PDE3A` | 0.825 | Dementia-end (pseudobulk) | Protein-Protein Interactions At Synapses (NES=3.20), Regulation Of Trans-Synaptic Signaling (NES=2.60), Neuron Cell-Cell Adhesion (NES=2.53), Synaptic Transmission Glutamatergic (NES=2.47) |
| `L3-5_RORB_MKX_SCN5A` | 0.809 | Dementia-end (pseudobulk) | Regulation Of Trans-Synaptic Signaling (NES=2.99), Glutamate Receptor Signaling (NES=2.41), Positive Regulation Of Synapse Assembly (NES=2.35) |
| `Astro_AQP4_SLC1A2` (n_sig cell type, not top-10 AUC) | - | Dementia-end (per_cell) | TNF-alpha Signaling via NF-kB, Inflammatory Response, Angiogenesis, IL-4/IL-13/IL-10 Signaling |
| `Astro_GFAP_AQP1` (n_sig cell type, not top-10 AUC) | - | Dementia-end (per_cell) | Response To Copper/Zinc Ion, Response To Metal Ions, Oxidative Phosphorylation, Mitochondrial ATP Synthesis, Respiratory Electron Transport |

**Direct, near-literal replication of the ROSMAP report's Section 19.5 findings, in a fully independent cohort scored against a fixed external reference:**

- **`Oligo_MOG_OPALIN` reproduces its exact ROSMAP signature.** ROSMAP's own `Oligo_MOG_OPALIN` (Section 19.5 there) showed *Nicotine Addiction* (NES=-3.12), *Neuronal System* (NES=-2.94), *Chemical Synaptic Transmission* (NES=-2.90), *Taste Transduction* (NES=-2.87) enriched toward the NCI end. Here, the same cell type, same pathway names (down to *Nicotine Addiction* and *Taste Transduction*), same sign of enrichment (toward the healthy/No-dementia end), with near-identical NES magnitudes (-3.08 vs -3.12). This is the single strongest piece of cross-cohort pathway-level replication in either report - the same oligodendrocyte subtype loses the same synaptic-interaction transcriptional program in disease-like cells in two independent cohorts, scored two structurally different ways (within-cohort LOSO vs. fixed cross-cohort reference).
- **The astrocyte metal-ion + mitochondrial-bioenergetics signature also replicates, in a different (but related) astrocyte subtype.** ROSMAP's `Astro_AQP4_SLC1A2` showed *Cellular Response to Copper/Zinc Ion* and, at the pseudobulk level, *Oxidative Phosphorylation*/*ATP Synthesis* enriched toward the AD end. In SEA-AD, the copper/zinc-response-plus-oxidative-phosphorylation combination reappears intact in `Astro_GFAP_AQP1` (not `Astro_AQP4_SLC1A2` itself, which here shows the inflammatory signature instead - see below) - the same coupled biological program (metal dyshomeostasis + mitochondrial stress) is present in the astrocyte compartment of both cohorts, just distributed slightly differently across the finer-grained astrocyte subtypes each cohort happens to resolve.
- **The neuroinflammatory/DAM-like signature also replicates, but shifts compartment.** ROSMAP found TNF-alpha/NF-kB signaling, angiogenesis, and monocyte chemotaxis in `Micro_P2RY12_GLDN` (microglia) toward the AD end. In SEA-AD, the identical pathway cluster (TNF-alpha via NF-kB, Inflammatory Response, Angiogenesis, IL-4/IL-13/IL-10 signaling) appears toward the Dementia end in `Astro_AQP4_SLC1A2` (astrocyte) rather than in the SEA-AD microglial subtypes, which instead show milder or mixed-direction immune signal (`Micro_P2RY12_GLDN`: IL-3/IL-5/GM-CSF and IL-2-family signaling enriched toward the *No-dementia* end; `Micro_P2RY12_APBB1IP`: metal-ion-transport enriched toward No-dementia). The broad theme - glial neuroinflammatory activation tracking disease status - replicates; the exact glial cell type carrying it does not line up one-to-one between cohorts, which is a genuine (and honestly reported) partial rather than exact replication.
- **Excitatory/inhibitory neuron subtypes show a consistent synaptic-signaling axis, mostly at the pseudobulk (donor) level**, enriched toward the *Dementia* end (`InN_PVALB_PDE3A`, `L3-5_RORB_MKX_SCN5A`: synaptic transmission, trans-synaptic signaling, synapse assembly, glutamate receptor signaling all *positive* NES). This is the inverse framing of the same biological axis ROSMAP found depleted in glia (`Oligo_MOG_GSN`, `Micro_P2RY12_APBB1IP`: synaptic/neuron-adhesion pathways enriched toward NCI) - read together, both cohorts point at synaptic-system transcriptional change as a cross-cell-type-compartment correlate of disease status, just detected from different cellular vantage points (glial loss-of-program vs. neuronal gain-of-signal).

![Dot plot - most recurrent significant pathways (per-cell)](gene_importance/gsea/dotplot_top_pathways_per_cell.png)
![NES heatmap - top pathways x cell types (per-cell)](gene_importance/gsea/heatmap_top_pathways_per_cell.png)
![NES heatmap - top pathways x cell types (pseudobulk)](gene_importance/gsea/heatmap_top_pathways_pseudobulk.png)

### 18.6 Complementary Enrichr ORA on FDR-Significant Gene Sets

As in ROSMAP Section 19.6, ORA on the hard-thresholded FDR<=0.05 gene lists from Section 13 returns a much larger, more redundant set of nominally significant terms than the rank-based prerank analysis (the underlying per-cell gene lists here are large - Section 13.2 reports 10,989 knee-selected genes summed across cell types). The prerank results in 18.3-18.5 are the statistically defensible summary; ORA outputs are retained per cell type on disk as a secondary cross-check only.

### 18.7 Conclusion: SEA-AD vs. ROSMAP GSEA, Side by Side

| Aspect | ROSMAP (within-cohort LOSO) | SEA-AD (cross-cohort, fixed ROSMAP reference) |
|---|---|---|
| Cell types with >=1 sig. pathway | 42/52 in both data types | 49/50 per_cell, 52/52 pseudobulk |
| Sig. pathways, per_cell (sum) | 4,045 | 5,254 |
| Sig. pathways, pseudobulk (sum) | 2,397 | 4,262 |
| Dominant recurring artifact | Translation/ribosome program | Same translation/ribosome program (identical term names) |
| Secondary recurring signal | - | Oxidative phosphorylation/mitochondrial (pseudobulk) |
| Microglia (`Micro_P2RY12_GLDN`) | Neuroinflammatory/DAM-like, AD-end | Weaker, partly opposite-direction immune signal |
| Astrocyte (`Astro_*`) | Metal-ion + mitochondrial stress, AD-end (`AQP4_SLC1A2`) | Same signature replicates, in `GFAP_AQP1`; `AQP4_SLC1A2` instead shows the inflammatory signature |
| Oligodendrocyte (`Oligo_MOG_OPALIN`) | Nicotine Addiction/Neuronal System/Synaptic Transmission depleted, NCI-end | **Same pathways, same direction, near-identical NES**, No-dementia-end |
| Neuron subtypes | Synaptic pathways depleted in glia toward NCI-end | Synaptic pathways enriched directly in neuron subtypes toward Dementia-end |

- **GSEA pathway enrichment is complete for all 50 (`per_cell`) + 52 (`pseudobulk`) SEA-AD cell types (102/102 analyses)**, extending Section 13's single-gene rankings to the pathway level, exactly mirroring ROSMAP's Section 19 design.
- **The translation/ribosome technical signature recurs identically across both cohorts** - strong evidence this is a generic property of rank-based GSEA on similarity-score-derived gene rankings, not an artifact specific to either cohort's preprocessing, and should be discounted the same way in both reports.
- **The strongest positive finding of this section is that `Oligo_MOG_OPALIN`'s synaptic/neuronal-system depletion signature replicates almost exactly across two independent cohorts, scored two structurally different ways** - the best evidence in either report that these pathway-level results reflect real biology rather than pipeline-specific noise.
- **The astrocyte metal-ion/mitochondrial and the glial neuroinflammatory signatures replicate at the level of "the same biological theme recurs in the same broad cell class"**, but not always in the identical fine-grained subtype (`Astro_GFAP_AQP1` vs `Astro_AQP4_SLC1A2`; astrocyte vs microglia for the inflammatory theme) - a genuine partial replication, reported here without overstating it as exact.
- **SEA-AD's pathway-level signal is both stronger and more uniformly spread across cell types than ROSMAP's** (49-52/52 vs 42/52 cell types with any hits; more significant pathways summed despite SEA-AD's much smaller per-cell-type donor counts), consistent with, and reinforcing, Section 4's headline discrimination-matrix finding.

### 18.8 Output Files

| File | Contents |
|---|---|
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/significant_genes_fdr0p05.csv` | FDR<=0.05 genes from Section 13, with Positive/Negative direction - 102 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/significant_genes_selected.csv` | Knee-selected genes from Section 13 - 102 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/prerank_results.csv` | All tested pathways, NES + FDR q-val - 102 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/prerank_significant_fdr0p05.csv` | FDR<=0.05 pathway subset - 102 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/enrichr_{positive,negative}_fdr0p05.csv` | ORA results per direction |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/gsea_barplot_prerank.png`, `enrichr_barplot_{positive,negative}.png` | Per-cell-type bar plots |
| `gene_importance/gsea/summary_sig_genes.csv`, `summary_prerank_pathways.csv` | Cross-cell-type summary tables |
| `gene_importance/gsea/summary_sig_genes_counts_{per_cell,pseudobulk}.png`, `summary_prerank_pathway_counts_{per_cell,pseudobulk}.png` | Cross-cell-type bar plots |
| `gene_importance/gsea/dotplot_top_pathways_{per_cell,pseudobulk}.png`, `heatmap_top_pathways_{per_cell,pseudobulk}.png` | Cross-cell-type recurrent-pathway plots |

---

## 19. Comparing the 4 ROSMAP Reference Labels

**Scripts:** `src/sea_ad_compare_references_scores.py`, `src/sea_ad_gene_importance_analysis.py --reference_label {...}`, `src/sea_ad_gene_importance_gsea.py --reference_label {...}`, `src/sea_ad_compare_references_genes_pathways.py`

### 19.1 Motivation

Section 4 tests each of the 4 candidate ROSMAP reference labels (`Pathologic_diagnosis_of_AD`, `cogdx_broad`, `cogdx_label`, `AD_cogdx_group`) against 3 independent SEA-AD ground-truth targets, one (reference, ground truth) pair at a time, then Section 4.3 picks `cogdx_broad` + `Cognitive_Status_binary` as "the" pair used for every later section - flagging that choice as "a soft form of multiple-comparisons optimism" since it was picked on the same data it's validated against. What Section 4 never asks directly is whether the 4 references **agree with each other**: do they rank donors and cell types the same way, do they implicate the same genes, and - the deepest version of the question - would Sections 13-18's biological conclusions have come out differently under a different reference label? This section answers that at three levels: donor scores, genes, and pathways.

### 19.2 Method

**Score level** (`sea_ad_compare_references_scores.py`, no new h5ad access - uses `subject_scores_matrix_long.csv` and `celltype_reflabel_discrimination.csv` already on disk from Section 4): Spearman correlation of donor-level `diff` between each of the 6 reference pairs, per cell type; a reference-first transpose of the Section 4 AUC ranking table; Spearman correlation of per-cell-type AUC ranking between reference pairs; Jaccard overlap of top-10/top-20 cell types by AUC.

**Gene and pathway level** (the deeper check): Sections 13 and 18's gene-importance partial-correlation and GSEA prerank pipelines were rerun in full for the 3 non-selected reference labels (`gene_importance_by_reference/{reference_label}/...`, same methodology, same guardrails, same 4 GSEA gene-set libraries, `permutation_num=1000` - `cogdx_broad`'s results are the existing Section 13/18 output, reused as-is). `sea_ad_compare_references_genes_pathways.py` then computes, per cell type x data type, across all 4 references: Spearman correlation of the full `t_stat` gene ranking; Jaccard overlap of FDR<=0.05 significant gene sets by direction; Jaccard overlap of FDR<=0.05 significant pathway sets; and a targeted check of whether Section 18's 3 headline findings (translation/ribosome artifact, `Oligo_MOG_OPALIN` synaptic depletion, astrocyte metal-ion/mitochondrial signature) hold under all 4 references or only `cogdx_broad`. Coverage: 50 cell types common to all 4 references for `per_cell`, 52 for `pseudobulk` (matching Section 13's own guardrail-driven counts).

### 19.3 Score-Level Agreement

Donor-level `diff` correlates very strongly between every reference pair (Spearman, median across 52 cell types):

| Reference pair | Median r | Min-max |
|---|---|---|
| `cogdx_broad` vs `cogdx_label` | **0.997** | 0.852-1.000 |
| `AD_cogdx_group` vs `cogdx_label` | 0.991 | 0.721-0.999 |
| `AD_cogdx_group` vs `cogdx_broad` | 0.989 | 0.803-0.999 |
| `AD_cogdx_group` vs `Pathologic_diagnosis_of_AD` | 0.941 | 0.692-0.998 |
| `Pathologic_diagnosis_of_AD` vs `cogdx_label` | 0.907 | 0.513-0.991 |
| `Pathologic_diagnosis_of_AD` vs `cogdx_broad` | 0.904 | 0.552-0.993 |

A clear pattern emerges immediately, and holds at every level in this section: **the 3 cognition-based references (`cogdx_broad`, `cogdx_label`, `AD_cogdx_group`) are nearly interchangeable with each other (r >= 0.989), while `Pathologic_diagnosis_of_AD` - the one purely pathology-based reference - is a consistent, moderate outlier (r = 0.904-0.941).**

The reference-first AUC summary confirms all 4 "work" about equally well as predictors, regardless of which SEA-AD ground truth is used:

| Reference label | Ground truth | n FDR-sig / 52 | Mean AUC |
|---|---|---|---|
| `cogdx_broad` | `Cognitive_Status_binary` | 51 | 0.767 |
| `AD_cogdx_group` | `Cognitive_Status_binary` | 51 | 0.762 |
| `cogdx_label` | `Cognitive_Status_binary` | 50 | 0.764 |
| `Pathologic_diagnosis_of_AD` | `Cognitive_Status_binary` | 49 | 0.738 |
| `AD_cogdx_group` | `AD_Pathology_binary` | 50 | 0.709 |
| `cogdx_broad` | `AD_Pathology_binary` | 49 | 0.715 |
| `cogdx_label` | `AD_Pathology_binary` | 49 | 0.709 |
| `Pathologic_diagnosis_of_AD` | `AD_Pathology_binary` | 50 | 0.704 |

But the *same* cell types are not always on top: Spearman correlation of per-cell-type AUC ranking between reference pairs (for `Cognitive_Status_binary`) is 0.924-0.970 among the cognition trio but only 0.621-0.768 for any pair involving `Pathologic_diagnosis_of_AD`. Top-10 cell-type overlap (Jaccard) between `Pathologic_diagnosis_of_AD` and the other 3 ranges 0.25-0.43, versus 0.54-0.82 within the cognition trio.

![Mean donor-diff correlation between the 4 references](reference_diff_correlation_heatmap.png)
![Cell-type AUC ranking correlation between references, Cognitive_Status_binary](reference_celltype_auc_correlation_heatmap_Cognitive_Status_binary.png)

### 19.4 Gene-Level Agreement

The pattern from Section 19.3 repeats almost exactly at the single-gene level. Median Spearman correlation of the full `t_stat` ranking between reference pairs:

| Reference pair | `per_cell` | `pseudobulk` |
|---|---|---|
| `cogdx_broad` vs `cogdx_label` | 0.997 | 0.999 |
| `cogdx_label` vs `AD_cogdx_group` | 0.987 | 0.995 |
| `cogdx_broad` vs `AD_cogdx_group` | 0.986 | 0.995 |
| `Pathologic_diagnosis_of_AD` vs `AD_cogdx_group` | 0.896 | 0.970 |
| `Pathologic_diagnosis_of_AD` vs `cogdx_broad` | 0.845 | 0.930 |
| `Pathologic_diagnosis_of_AD` vs `cogdx_label` | 0.835 | 0.943 |

FDR<=0.05 significant-gene Jaccard overlap shows the same split, but also reveals a **direction asymmetry** not visible at the score level: the Negative-direction (No-dementia-end) gene sets overlap strongly across all pairs (median 0.73-0.98), while the Positive-direction (Dementia-end) sets overlap more modestly, and are where the `Pathologic_diagnosis_of_AD` outlier effect is sharpest (median Jaccard 0.46-0.70 vs. `Pathologic_diagnosis_of_AD`, versus 0.76-0.94 within the cognition trio).

![Mean gene t_stat correlation between references (per_cell)](gene_tstat_correlation_heatmap_per_cell.png)
![Mean gene t_stat correlation between references (pseudobulk)](gene_tstat_correlation_heatmap_pseudobulk.png)

### 19.5 Pathway-Level Agreement and the Targeted Replication Check

**Pathway-level FDR-significant term overlap is noticeably lower than gene-level overlap** - the divergence that's small at the gene-ranking level compounds once a hard significance threshold is applied to test pathways instead of genes. Median Jaccard overlap of FDR<=0.05 significant pathway sets:

| Reference pair | `per_cell` | `pseudobulk` |
|---|---|---|
| `cogdx_broad` vs `cogdx_label` | 0.641 | 0.749 |
| `cogdx_label` vs `AD_cogdx_group` | 0.542 | 0.620 |
| `cogdx_broad` vs `AD_cogdx_group` | 0.429 | 0.588 |
| `Pathologic_diagnosis_of_AD` vs `AD_cogdx_group` | 0.149 | 0.349 |
| `Pathologic_diagnosis_of_AD` vs `cogdx_label` | 0.106 | 0.250 |
| `Pathologic_diagnosis_of_AD` vs `cogdx_broad` | 0.106 | 0.199 |

This is the clearest statement of the "same interpretation?" question in score/gene/pathway terms: **the 3 cognition-based references would lead a reader to broadly the same pathway-level conclusions; substituting `Pathologic_diagnosis_of_AD` would not** - only 10-35% of its significant pathways overlap with any other reference's, versus 43-75% among the cognition trio.

The targeted check of Section 18's 3 headline findings gives a more specific, and more reassuring, answer for the biology that actually made it into this report:

- **Translation/ribosome technical artifact**: present under **all 4 references** (19-38 of the 50 `per_cell` cell types show >=1 FDR-significant matched term, depending on reference) - confirming this is a generic property of the scoring/ranking approach, not tied to which reference label was chosen. `Pathologic_diagnosis_of_AD` actually shows it in the *most* cell types (38/50), consistent with it being a technical, not biological, signal.
- **`Oligo_MOG_OPALIN` synaptic/neuronal-system depletion**: **replicates under all 4 references**, essentially unchanged. 7-8 of the 8 checked terms (Nicotine Addiction, Neuronal System, Chemical Synaptic Transmission, Taste Transduction, Voltage Gated Potassium Channels, Neuroactive Ligand-Receptor Interaction) are FDR-significant under every reference, all with negative NES (No-dementia/NCI end): mean NES across matched terms is `Pathologic_diagnosis_of_AD` -2.24, `cogdx_broad` -2.64, `cogdx_label` -1.95, `AD_cogdx_group` -2.14. **This is the single most reference-independent finding in the whole report** - the reference-selection caveat from Section 4.3 does not touch it at all.
- **`Astro_GFAP_AQP1` metal-ion/mitochondrial signature**: **replicates under the 3 cognition-based references, but not under `Pathologic_diagnosis_of_AD`.** `cogdx_broad`, `cogdx_label`, and `AD_cogdx_group` each find 14 of 17 checked terms (zinc/copper response, oxidative phosphorylation, respiratory electron transport, mitochondrial biogenesis) FDR-significant, mean NES across matched terms 1.79-1.92 (Dementia end). Under `Pathologic_diagnosis_of_AD`, none of the 17 terms reach FDR<=0.05, though the direction is the same (mean NES=1.26, just short of significance). This is exactly the kind of divergence Section 4.3's caveat warned about - and here it materializes concretely for one specific finding.

### 19.6 Conclusion

- **The 4 candidate reference labels are not fully interchangeable, and the divergence has a clear, consistent structure**: `cogdx_broad`, `cogdx_label`, and `AD_cogdx_group` (all cognition-based) agree closely with each other at every level checked (donor scores, cell-type ranking, gene ranking, significant genes, significant pathways - r/Jaccard typically 0.6-1.0), while `Pathologic_diagnosis_of_AD` (the one purely pathology-based reference) is a systematic partial outlier at every level (typically 0.10-0.55 lower).
- **Section 4.3's reference selection (`cogdx_broad`) would not have materially changed this report's headline biological conclusions** - the strongest and most-replicated finding (`Oligo_MOG_OPALIN` synaptic/neuronal-system depletion) is fully reference-independent, and the translation/ribosome technical artifact (correctly discounted in Section 18.4) is, if anything, even more pronounced under other references, reinforcing that it should be discounted regardless of which reference is used.
- **One finding is reference-*dependent*, and is reported here rather than hidden**: the `Astro_GFAP_AQP1` metal-ion/mitochondrial signature (Section 18.5) is real and robust under any cognition-based reference, but does not clear FDR significance under `Pathologic_diagnosis_of_AD`. Framed positively, this suggests the metal-ion/mitochondrial astrocyte signature tracks *cognitive* decline more tightly than *pathological* AD status per se in this cohort - itself a modest, testable biological claim, not just a methodological loose end.
- **Practical implication for reading this report**: findings that are called out as "reference-independent" in this section (Section 19.5) can be trusted regardless of the Section 4.3 selection caveat; any other Sections 13-18 finding not explicitly checked here inherits the general pattern above - treat findings involving the Positive/Dementia-end direction with slightly more caution than Negative/No-dementia-end findings, since Positive-direction gene/pathway overlap between references is consistently the more variable of the two.

### 19.7 Output Files

| File | Contents |
|---|---|
| `reference_diff_correlation_by_celltype.csv`, `reference_diff_correlation_heatmap.png` | Donor-diff Spearman correlation between the 6 reference pairs, per cell type |
| `reference_auc_summary.csv` | Reference-first transpose of Section 4's AUC ranking table |
| `reference_celltype_auc_correlation.csv`, `reference_celltype_auc_correlation_heatmap_{ground_truth}.png` | Cell-type AUC ranking correlation between reference pairs, per ground truth |
| `reference_top_celltype_overlap.csv` | Jaccard overlap of top-10/top-20 cell types by AUC, per reference pair x ground truth |
| `gene_importance_by_reference/{reference_label}/{per_cell,pseudobulk}/{cell_type}.csv` | Gene-importance rerun for the 3 non-selected references (150 + 156 files) |
| `gene_importance_by_reference/{reference_label}/gsea/{per_cell,pseudobulk}/{cell_type}/...` | GSEA rerun for the 3 non-selected references |
| `gene_tstat_correlation_by_celltype.csv`, `gene_tstat_correlation_heatmap_{per_cell,pseudobulk}.png` | Full t_stat ranking Spearman correlation between all 4 references |
| `gene_fdr_overlap_jaccard.csv` | Jaccard overlap of FDR<=0.05 significant genes, by direction |
| `pathway_fdr_overlap_jaccard.csv`, `pathway_fdr_overlap_heatmap_{per_cell,pseudobulk}.png` | Jaccard overlap of FDR<=0.05 significant pathways |
| `targeted_replication_check.csv` | Per-reference NES/significance for Section 18's 3 headline findings |

---

## 20. Cognitive Resilience Gene Importance: Genes Distinguishing Resilient from Typical Donors, Holding Pathology Constant

**Script:** `src/sea_ad_resilience_gene_importance.py`

### 20.1 Motivation

Every prior section asks "does the diff score track AD pathology/cognition?" This section asks a sharper, harder question: **among SEA-AD donors who all have the same pathology burden** (`AD_Pathology_binary == "Yes"`, 59 donors: 24 "Resilient" - no dementia despite AD-level pathology - vs. 35 "Typical" - dementia, as expected from that pathology), which genes distinguish the two groups? This is the resilience analog of Section 13: same partial-correlation machinery, but the predictor is now the binary `resilience_status` (Resilient=1, Typical=0) from `resilience_cohort.csv`, and the covariate set adds `Braak_ordinal` on top of PMI+Sex - since Resilient/Typical donors can still differ somewhat in tau staging even within the pathology-matched cohort, and that needs to be regressed out before attributing anything to "resilience" per se.

### 20.2 Method

Identical two-track design to Section 13 (per-cell + pseudobulk, CPM-normalized `layers["UMIs"]`, BH-FDR, dynamic knee-point selection), with the same low-n guardrail (skip per-cell if <500 cells or <20 donors). It triggered for **3 cell types**: `L2-3_CUX2_NTNG1_PALMD`, `L3-5_RORB_GABRG1_PTPRO`, `Oligo_MOG_FRY` (pseudobulk still ran for all 3). Result: **49/52 cell types have per-cell results, 52/52 have pseudobulk results.** Sign convention: **positive `t_stat` = higher expression in Resilient donors; negative = higher in Typical (impaired) donors.**

For context, the donor-level diff score itself (`resilience_celltype_stats.csv`, produced upstream of this script) already discriminates Resilient from Typical donors in **49/52 cell types** (BH-FDR<=0.05, AUC defined as P(diff score of Typical > Resilient)). AUC is **below 0.5 in every one of the 52 cell types** - Resilient donors consistently show a *lower* AD-similarity diff score than Typical donors at matched pathology - and the strongest cell types (`Oligo_MOG_OPALIN` AUC=0.187, `Astro_AQP4_SLC1A2` AUC=0.198, `InN_PVALB_PDE3A` AUC=0.212, Cohen's d up to -1.27) are largely the same top cell types that led Section 5's primary Dementia-vs-No-dementia discrimination table - a first hint that this isn't a cell-type-specific fluke. A Braak+PMI+Sex-adjusted OLS regression of the diff score on resilience status (`resilience_regression_results.csv`) confirms the effect survives covariate adjustment in **43/52 cell types** (FDR<=0.05) - the Resilient/Typical separation is not simply a Braak-staging artifact.

### 20.3 Results: the Knee-Selection Heuristic Breaks Down on This Weaker Contrast - Report Using FDR<=0.05 Directly

The knee-point gene-selection method (Section 13's `detect_knee`, second-derivative max on the -log10(FDR) curve) was designed for, and validated on, the much stronger Dementia-vs-No-dementia contrast in Sections 13/18. On the resilience contrast - a genuinely harder problem, since it holds pathology constant and looks only at the residual cognition-vs-pathology gap - it **fails in opposite directions in the two analyses**:

- **Per-cell**: knee-selected gene counts are tiny (2-25 genes per cell type, **300 total across 49 cell types**) even though **184,802 gene-tests reach FDR<=0.05** across those same 49 cell types. The knee detector is picking only the first, sharpest bend in a curve that in fact has thousands of genuinely significant genes behind it - badly under-selecting.
- **Pseudobulk**: the opposite failure. Knee-selected counts are enormous (**143,184 total across 52 cell types**, several cell types - e.g. `Astro_GFAP_AQP1`: 15,824/15,830 tested genes "selected"; `Astro_AQP4_OSMR`: 15,164/15,223 - nearly the *entire* gene universe) while **only 5 gene-tests total reach FDR<=0.05 in the whole pseudobulk analysis, across only 5 of 52 cell types**, and there is no shared biology among those 5 hits (`NANOG`, `ARAP3`, `AGRN`, `B9D2`, `DCDC2B` - one hit each, no cross-cell-type recurrence). With a flat, near-monotonic FDR curve and no real "shoulder" (because pseudobulk, with only 24 vs. 35 donors on the harder resilience contrast, has genuinely little donor-level power left after Section 20.2's regression already used up much of the signal), the second-derivative knee detector locks onto noise and returns almost the whole gene list.

**This is reported here as an honest methodological finding, not smoothed over**: `selected`/`knee_rank`/`knee_fdr` in the resilience_gene_importance CSVs should not be trusted at face value for this analysis. The FDR<=0.05 column is the reliable one, and it tells a consistent, interpretable story (below). The knee heuristic is a reasonable default when there is a strong, well-separated true-positive population (as in Sections 13/18's Dementia-vs-No-dementia contrast); it is not a substitute for checking the FDR<=0.05 count directly when the contrast is weaker.

![Per-cell (log scale) vs pseudobulk (linear scale) FDR<=0.05 gene counts per cell type, ordered by resilience-AUC strength](resilience_gene_importance/resilience_gene_importance_fdr_counts.png)

### 20.4 Results: a Mitochondrial Signature Replicates in the Per-Cell Analysis, Almost Universally

Using FDR<=0.05 as the metric, the per-cell analysis reproduces **the same mitochondrial gene family flagged in Sections 13 and 18** as the dominant, most-recurrent hit - now in a completely different contrast (resilience within pathology-matched donors, rather than AD-vs-NCI):

| Gene | % of 49 cell types FDR<=0.05 | Mean t-stat | Direction |
|---|---|---|---|
| `MT-ATP6` | 98.0% (48/49) | -12.14 | Higher in Typical (non-resilient) |
| `MT-CO3` | 98.0% (48/49) | -11.04 | Higher in Typical |
| `MT-ND3` | 98.0% (48/49) | -11.61 | Higher in Typical |
| `MT-CYB` | 95.9% (47/49) | -11.02 | Higher in Typical |
| `MT-CO2` | 95.9% (47/49) | -11.69 | Higher in Typical |
| `MT-ND4` | 95.9% (47/49) | -10.89 | Higher in Typical |
| `MT-ND1` | 93.9% (46/49) | -10.13 | Higher in Typical |
| `MT-ND2` | 93.9% (46/49) | -10.12 | Higher in Typical |

Of the 528 MT-gene FDR-significant gene-tests across all 49 cell types, **525/528 (99.4%) have negative t-stat** - i.e. mitochondrial transcripts are essentially always elevated in Typical (cognitively impaired) donors relative to Resilient donors, never the reverse. Pseudobulk shows zero MT-gene hits (consistent with Section 20.3's power finding), so this specific replication is a per-cell-only result - but the direction and gene identity match Section 13.2's ROSMAP/SEA-AD Dementia-vs-No-dementia finding exactly.

![Mitochondrial gene recurrence: % of cell types with each MT-gene FDR<=0.05, per-cell vs pseudobulk](resilience_gene_importance/resilience_mt_gene_recurrence.png)

One caveat on interpretation: per-cell FDR<=0.05 counts do **not** correlate with resilience-AUC strength across cell types (Spearman rho=0.09, n.s.) - nearly every cell type returns thousands of FDR-significant genes regardless of how strong its donor-level discrimination is, because per-cell tests operate on thousands of non-independent cells per donor and are saturated with statistical power. The *identity* of the top-recurring genes (dominated by the MT- family) is the informative signal here, not the raw hit count.

### 20.5 Conclusion

- **The mitochondrial transcript signature already reported in Sections 13 and 18 (elevated in AD/Dementia-like cells) also distinguishes cognitively Typical from cognitively Resilient donors who carry the same amyloid/tau pathology burden.** This is a stronger, more specific claim than the earlier sections' AD-vs-NCI framing: it shows the mitochondrial signal tracks the clinical/cognitive outcome even when pathology is held constant, consistent with it reflecting cellular stress associated with cognitive decline rather than pathology accumulation per se.
- **The knee-based gene-selection heuristic (`selected`/`knee_rank`/`knee_fdr` columns) is unreliable on this weaker contrast** and fails in opposite directions for per-cell (drastic under-selection despite abundant real signal) and pseudobulk (drastic over-selection - up to ~100% of tested genes - with essentially zero real signal underneath). Anyone consuming these two output directories should use the `fdr_pval<=0.05` column directly rather than the `selected` flag.
- **The pseudobulk (donor-level, n=59) resilience gene-importance test is essentially null** (5 gene-hits total, no coherent biology) - this is consistent with, not contradictory to, Section 20.2's donor-level diff-score findings: the *aggregate* diff score discriminates Resilient from Typical donors well (49/52 cell types significant, 43/52 surviving Braak/PMI/Sex adjustment), but that signal is spread thinly enough across thousands of genes that no single gene clears a strict per-gene FDR threshold at n=59 donors. The per-cell analysis, with far more statistical units, is what recovers the underlying gene-level signature.

### 20.6 Output Files

| File | Contents |
|---|---|
| `resilience_gene_importance/per_cell/{cell_type}.csv` | gene, r, t_stat, pval, pct_expressed, fdr_pval, selected, knee_rank, knee_fdr - 49 files |
| `resilience_gene_importance/per_cell/{cell_type}_SKIPPED_low_n.txt` | 3 files, guardrail notes |
| `resilience_gene_importance/pseudobulk/{cell_type}.csv` | same structure, donor-level, n_donors_expressed instead of pct_expressed - 52 files |
| `resilience_gene_importance/summary_per_cell.csv`, `summary_pseudobulk.csv` | Per-cell-type gene counts, MT-gene counts, top-5-by-|t_stat| genes |
| `resilience_gene_importance/gene_recurrence_per_cell.csv`, `gene_recurrence_pseudobulk.csv` | Genes ranked by number of cell types with `selected==True` |
| `resilience_gene_importance/resilience_gene_importance_fdr_counts.png` | Fig. 20.3: per-cell vs pseudobulk FDR<=0.05 gene counts |
| `resilience_gene_importance/resilience_mt_gene_recurrence.png` | Fig. 20.4: MT-gene recurrence bar chart |

---

## 21. Exact, Regression-Free Gene Attribution: Decomposing the Cosine-Similarity Score Directly

**Script:** `src/sea_ad_gene_contribution_decomposition.py`

### 21.1 Motivation

Sections 13 and 20 both answer "which genes *correlate* with the diff score?" via partial correlation against covariates - a statistical-inference question, and one whose knee-selection step just broke down on the weaker resilience contrast (Section 20.3). This section asks a different, exact question instead: **which genes are mathematically responsible for the diff score itself?** Every diff score in this report is built from `sklearn.metrics.pairwise.cosine_similarity`, which L2-normalizes both operands internally. Writing `x_hat = x / ||x||` for a cell's CPM vector and `r_hat = r / ||r||` for a reference vector:

```
diff = cos_sim(x, r_AD) - cos_sim(x, r_NCI) = x_hat . r_AD_hat - x_hat . r_NCI_hat = x_hat . (r_AD_hat - r_NCI_hat) = x_hat . w
```

`w = r_AD_hat - r_NCI_hat` is a fixed, per-gene weight vector, independent of which cell is being scored. This makes `diff` an **exact** linear function of `x_hat`, so every gene's contribution to any cell's or group's diff score is `x_hat_i * w_i`, and these contributions **sum exactly** to the true diff score - no model fit, no p-value, no FDR correction, no knee-detection. Because `w_i` is constant per gene, the mean contribution of gene `i` over any group of cells reduces to `w_i * mean(x_hat_i over that group)` - a column-mean, never an `n_cells x n_genes` materialization.

### 21.2 Method

**Reference vectors**: the original AD/NCI (`cogdx_broad`) reference-vector pkls used to build the `sim__` columns were only ever written to Chalmers HPC, which is not mounted locally, so they were rebuilt from ROSMAP raw counts (`single_cell_raw_data/ROSMAP_per_cell_celltypist/{cell_type}.h5ad`, `.X` confirmed to hold raw integer counts, no `layers`), using the exact same `aggregate_avg_pseudobulk_sparse` function as the original cross-cohort notebook (group by `obs["subject"]`, CPM-normalize per subject, mean across subjects), grouped by `obs["cogdx_broad"] == "AD"`/`"NCI"`. Cached per cell type as pkls in `cogdx_broad_reference_vectors/` (resumable). Gene order was asserted identical between the ROSMAP and SEA-AD files for every cell type (18,468 genes, confirmed).

**SEA-AD cells**: `layers["UMIs"]` (raw counts - the correct convention used throughout this project, see Section 13), CPM-normalized then L2-normalized per cell to get `x_hat`.

**Two group splits**, same underlying `x_hat` and `w`, computed once per cell type:
- **Primary**: `Cognitive_Status_binary` (Dementia vs {No dementia, Reference}) - parity with Section 13.
- **Resilience**: `resilience_status` (Resilient vs Typical), `AD_Pathology_binary=="Yes"` cohort only - parity with Section 20.

Each with two aggregation weightings: **cell-weighted** (every cell counts equally) and **donor-weighted** (per-donor mean `x_hat` first, then averaged across donors - avoids donors with more cells dominating). Output per gene: `weight`, `mean_xhat_groupA/B`, `contribution_groupA/B`, `contribution_diff`, and `pct_of_gap_explained = contribution_diff / sum(contribution_diff) * 100` - which sums to exactly 100% across all genes, an exact accounting of the group-mean gap with no significance threshold involved.

**Known caveat, surfaced by validation rather than assumed away**: the already-stored `sim__cogdx_broad__AD/NCI` columns in the SEA-AD h5ads were found (by direct inspection) to have been computed from SEA-AD's pre-existing `.X` - non-integer, *not* raw counts - because the original notebook's `try: layers["counts"] / except: .X` fallback silently hit the except branch (`layers["counts"]` doesn't exist there, only `layers["UMIs"]`). This script instead uses `layers["UMIs"]` consistently (matching every other gene-level analysis in this report), so the recomputed `diff_new` is expected to correlate strongly with, but not be bit-identical to, the originally stored score. That expectation is checked directly rather than assumed.

### 21.3 Results: Exact Identity Confirmed, Recomputed Score Strongly Validated

The mathematical identity was checked directly, not just trusted: for a spot-checked cell type, `sum(contribution_diff)` over all genes reconstructed the true `mean(diff_new | Dementia) - mean(diff_new | No_dementia)` gap to **2.4e-9** (float32 rounding only) - confirming this is exact accounting, not an approximation.

The recomputed `diff_new` correlates strongly with the originally stored `sim__cogdx_broad__AD - sim__cogdx_broad__NCI` diff across all 52 cell types: **Spearman rho 0.53-0.93 (median 0.83, mean 0.79)**, consistent with the flagged normalization discrepancy above - strong agreement, not identity. Weakest: `Astro_GFAP_FABP7` (0.53), `InN_VIP_MEGF11_LHFP` (0.54), `InN_PVALB_PDE3A` (0.57); strongest: `L3-5_RORB_PCBP3_IL1RAPL2` (0.93), `Micro_P2RY12_APBB1IP` (0.92), `L3-5_RORB_MKX_GALR1` (0.91).

![Validation: recomputed diff_new vs stored sim__ diff, all 52 cell types](gene_contribution/validation_rho_barplot.png)

### 21.4 Results: The Mitochondrial Signature Is Independently Corroborated by an Exact, Non-Statistical Method

Using `pct_of_gap_explained` (cell-weighted) as the ranking, **44/52 cell types (primary) and 45/52 cell types (resilience) have at least one MT- gene among the top 10 contributors** to the group gap - often 6-9 of the top 10. Aggregated across all 52 cell types x 13 MT- genes (676 gene-cell-type pairs, primary grouping), **595/676 (88%) have positive `contribution_diff`** - i.e. MT- genes almost always push the score *toward* the Dementia end, the same direction found by the completely independent regression-based analysis in Sections 13/18/20. For `InN_PVALB_PDE3A`, the top-10 by this exact method (`MT-CO2, MT-ATP6, MT-CO3, MT-ND4, MT-ND3, MT-CYB` - 6 of 10) matches Section 13.2's regression-based top-5 for the same cell type almost gene-for-gene.

![MT- gene recurrence in top-10 contributors, primary and resilience groupings, all 52 cell types](gene_contribution/mt_recurrence_barplot.png)

Formal cross-check against the regression-based rankings (Jaccard overlap of top-10-by-`|pct_of_gap_explained|` vs. top-10-by-`|t_stat|` among FDR<=0.05 genes, `per_cell` analysis): **median Jaccard 0.333 (primary), 0.176 (resilience)**, with 45/50 (primary) and 41/49 (resilience) cell types sharing at least one gene between the two methods. This is a moderate, genuine overlap - not full agreement, because the two methods measure different things by design (contribution combines reference-vector weight *and* actual expression level; regression's t-statistic measures correlation-consistency independent of overall magnitude), but a real convergence far above what would be expected by chance on gene lists of ~14,000-18,000 candidates.

### 21.5 Results: New Top Contributors the Regression Approach Didn't Flag as Loudly

Because contribution combines weight and expression magnitude rather than correlation consistency, this method surfaces some large single-gene contributors that weren't in the regression top-lists:

- **`Oligo_MOG_OPALIN`**: `PPP2R2B` alone explains ~19-20% of the entire Dementia-vs-No_dementia gap in both groupings (primary and resilience) - by far the single largest individual gene contribution found anywhere in this analysis.
- **`Astro_AQP4_SLC1A2`**: `RORA` is the top contributor (~16-18%), followed by the glutamate transporters `SLC1A2`/`SLC1A3` - thematically consistent with (though not identical to) Section 18.5's finding of inflammatory/metal-ion signatures in nearby astrocyte subtypes.

These are reported as genuinely new leads surfaced by the exact-decomposition lens, not yet cross-validated by an independent method the way the MT- signature is.

![Exact per-gene contribution to the primary diff-score gap, top 10 genes: 3 spotlighted cell types](gene_contribution/spotlight_top_contributors.png)

### 21.6 Conclusion

- **A fully exact, regression-free alternative to Sections 13/20's partial-correlation gene ranking exists and works**: because the diff score reduces to a dot product after L2-normalization, per-gene contribution is closed-form and sums exactly to the observed score gap - verified directly (2.4e-9 residual), not assumed.
- **The recomputed score is strongly, though not perfectly, correlated with the originally stored score** (median rho 0.83) - the gap is attributable to a genuine, now-documented normalization inconsistency in the original pipeline (SEA-AD's `.X` vs. `layers["UMIs"]`), not a bug in this new method.
- **The dominant MT- gene signature from Sections 13/18/20 is independently corroborated by this exact, non-statistical method** in 44-45/52 cell types, with consistent direction (88% push toward the Dementia/Typical end) - strong evidence this finding is robust to methodology, not an artifact of the partial-correlation approach specifically.
- **The two methods agree partially, not fully** (median top-10 Jaccard 0.33 primary / 0.18 resilience) by design, since they weight "importance" differently - and this method surfaces a few large, single-gene contributors (`PPP2R2B` in `Oligo_MOG_OPALIN`, `RORA` in `Astro_AQP4_SLC1A2`) worth follow-up that the regression approach didn't rank as highly.

### 21.7 Output Files

| File | Contents |
|---|---|
| `cogdx_broad_reference_vectors/{cell_type}__AD.pkl`, `__NCI.pkl`, `__genes.pkl` | Cached ROSMAP reference vectors (raw mean-CPM), rebuilt locally |
| `gene_contribution/{cell_weighted,donor_weighted}/{cell_type}.csv` | Primary grouping: gene, weight, mean_xhat_groupA/B, contribution_groupA/B, contribution_diff, pct_of_gap_explained, rank - 52 files each |
| `resilience_gene_contribution/{cell_weighted,donor_weighted}/{cell_type}.csv` | Resilience grouping, same schema - 52 files each |
| `gene_contribution/validation_diff_correlation.csv` | Spearman rho / mean|err| of diff_new vs stored sim__ diff, per cell type |
| `gene_contribution/mt_recurrence_primary.csv`, `resilience_gene_contribution/mt_recurrence_resilience.csv` | # MT- genes in top-10 contributors, per cell type |
| `gene_contribution/overlap_with_regression_primary.csv`, `resilience_gene_contribution/overlap_with_regression_resilience.csv` | Jaccard overlap of top-10 genes vs. Sections 13/20's regression rankings |
| `gene_contribution/validation_rho_barplot.png`, `mt_recurrence_barplot.png`, `spotlight_top_contributors.png` | |

---
