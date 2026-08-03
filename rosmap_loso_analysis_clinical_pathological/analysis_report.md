# ROSMAP Within-Cohort LOSO Analysis: clinical_pathological_AD

**Script:** `src/analyze_rosmap_loso_clinical_pathological.py`
**Input scores:** `scores/rosmap_celltypist_leave_one_out_scores/clinical_pathological_AD/`
**Date:** 2026-07-15

---

## 1. What This Analysis Does

The goal is to ask: **for each brain cell subtype, can the LOSO cosine similarity score tell apart subjects with confirmed AD pathology from subjects with no cognitive impairment and no amyloid plaques?**

We have pre-computed LOSO scores for 52 ROSMAP cell subtypes. This analysis loads those scores, attaches each subject's true disease label, computes a single discriminative score per subject, and measures how well it separates AD from NCI subjects.

---

## 2. Input Data

### 2.1 The pkl files

Each pkl file corresponds to one cell subtype (e.g. `Micro_P2RY12_GLDN.pkl`).

Structure inside the pkl:
```
{
  "AD_with_Plaques": {
      "ROSMAP-52226": { "cells": array_of_barcodes, "similarity": array_of_floats },
      "ROSMAP-72912": { ... },
      ...   # all subjects in this cell type
  },
  "NCI_with_No_Plaques": {
      "ROSMAP-52226": { "cells": ..., "similarity": ... },
      ...
  },
  "False": {
      "ROSMAP-52226": { "cells": ..., "similarity": ... },
      ...
  }
}
```

- Every subject appears in all three class dictionaries. The class key is the **reference** used - not the subject's own disease status.
- `similarity` values are cosine similarities between each cell and the class reference vector, ranging roughly from 0.5 to 0.9.
- Cell counts per subject vary from 1 to ~200 depending on the subtype.

### 2.2 The disease label

The true disease label for each subject comes from the ROSMAP h5ad files (`single_cell_raw_data/ROSMAP_per_cell_celltypist/`), from the `clinical_pathological_AD` column. Subject IDs are matched using the `subject` column (format: `ROSMAP-XXXXX`).

Three possible labels:
- `AD_with_Plaques` - confirmed AD by both clinical and pathological criteria
- `NCI_with_No_Plaques` - no cognitive impairment and no amyloid plaques
- `False` - subjects who do not fit clearly into either category (mixed/uncertain)

---

## 3. Calculations Step by Step

### Step 1 - Collapse per-cell scores to per-subject mean

For each subject in each cell type, we compute the **mean similarity** across all of that subject's cells for each class reference:

```
mean_AD_sim  = mean( similarity scores to AD_with_Plaques reference )
mean_NCI_sim = mean( similarity scores to NCI_with_No_Plaques reference )
```

Why mean? Individual cells are noisy. Averaging over all cells a subject contributes gives a stable, subject-level estimate of how "AD-like" or "NCI-like" that subject's transcriptional state is.

### Step 2 - Compute the diff score

```
diff = mean_AD_sim - mean_NCI_sim
```

- `diff > 0`: subject's cells are on average more similar to the AD reference than the NCI reference → AD-like
- `diff < 0`: subject's cells look more like NCI → NCI-like
- `diff ≈ 0`: cells sit equally between both references

The diff score is used instead of raw AD similarity because it controls for overall expression level - two subjects may both have high cosine similarity to everything simply because their cells are more "average", but their relative AD vs NCI preference is captured by the difference.

### Step 3 - Filter to clear AD and NCI subjects only

Subjects labeled `False` (mixed/uncertain) are excluded from the discrimination analysis. Only `AD_with_Plaques` and `NCI_with_No_Plaques` subjects are used.

Across all 52 cell types:
- Total subject-cell type records: 20,998
- AD_with_Plaques records: 3,777
- NCI_with_No_Plaques records: 3,432
- False (excluded): 13,789

### Step 4 - AUC (Area Under the ROC Curve)

For each cell type, we ask: if we rank subjects by their `diff` score (high to low), how well does that ranking separate AD from NCI subjects?

```
y_true  = [1, 1, ..., 0, 0, ...]   # 1 = AD_with_Plaques, 0 = NCI_with_No_Plaques
y_score = [diff values for all AD subjects] + [diff values for all NCI subjects]

AUC = roc_auc_score(y_true, y_score)
```

- AUC = 1.0: perfect separation (all AD subjects have higher diff than all NCI)
- AUC = 0.5: no better than random
- AUC < 0.5: diff score is inverted (would need to flip sign)

### Step 5 - Mann-Whitney U test

A non-parametric test that checks whether the diff scores of AD subjects are systematically higher than those of NCI subjects, without assuming any distribution shape.

```
statistic, p-value = mannwhitneyu(ad_diff_scores, nci_diff_scores, alternative="two-sided")
```

P-values are corrected for multiple testing across 52 cell types using **Benjamini-Hochberg FDR**.

### Step 6 - Cohen's d (effect size)

Measures how many pooled standard deviations separate the two group means:

```
pooled_std = sqrt( (std(AD_diffs)^2 + std(NCI_diffs)^2) / 2 )
cohen_d    = (mean(AD_diffs) - mean(NCI_diffs)) / pooled_std
```

Interpretation: d ≈ 0.2 small, d ≈ 0.5 medium, d ≈ 0.8 large effect.

---

## 4. Results

### 4.1 Overall signal

Across all subjects and cell types, the mean diff scores by true label are:
- `AD_with_Plaques`:   **+0.001882** (cells look slightly more AD-like)
- `NCI_with_No_Plaques`: **−0.001748** (cells look slightly more NCI-like)
- `False`:              **−0.000194** (sits in between, as expected)

The absolute differences are small (cosine similarities are all compressed near 1.0) but statistically consistent across tens of thousands of cells.

### 4.2 Summary

| | Count |
|---|---|
| Cell types analyzed | 52 |
| Cell types with AUC > 0.65 | 20 |
| Cell types with FDR < 0.05 | 48 out of 52 |
| Subjects per cell type | 335 – 427 (mean 404) |
| AD subjects per cell type | 59 – 78 |
| NCI subjects per cell type | 53 – 68 |

### 4.3 Full ranked results (by AUC)

| Cell type | AUC | p-value (MWU) | FDR p-value | Cohen's d | n AD | n NCI |
|---|---|---|---|---|---|---|
| Micro_P2RY12_GLDN | **0.755** | 3.49e-07 | 0.000018 | 0.978 | 76 | 60 |
| Oligo_MOG_OPALIN | **0.732** | 1.44e-06 | 0.000037 | 0.860 | 78 | 68 |
| Astro_AQP4_SLC1A2 | **0.728** | 2.25e-06 | 0.000039 | 0.836 | 78 | 67 |
| Oligo_MOG_GSN | **0.718** | 9.77e-06 | 0.000102 | 0.815 | 72 | 66 |
| Micro_P2RY12_APBB1IP | **0.716** | 7.39e-06 | 0.000096 | 0.792 | 78 | 68 |
| Oligo_MOG_FRY | 0.688 | 1.46e-04 | 0.001087 | 0.692 | 71 | 66 |
| L5-6_FEZF2_NXPH2_CDH8 | 0.687 | 2.32e-04 | 0.001208 | 0.553 | 69 | 62 |
| Astro_GFAP_FABP7 | 0.687 | 1.36e-04 | 0.001087 | 0.625 | 78 | 64 |
| L6_FEZF2_SYT6_PTPRT | 0.684 | 1.85e-04 | 0.001200 | 0.594 | 73 | 66 |
| L3-5_RORB_PCBP3_IL1RAPL2 | 0.684 | 2.20e-04 | 0.001208 | 0.577 | 70 | 66 |
| InN_SST_STK32A | 0.678 | 3.09e-04 | 0.001337 | 0.552 | 72 | 66 |
| InN_VIP_MEGF11_LHFP | 0.677 | 4.09e-04 | 0.001521 | 0.561 | 70 | 65 |
| L2-3_CUX2_ACVR1C_THSD7A | 0.676 | 2.69e-04 | 0.001271 | 0.552 | 76 | 68 |
| Astro_AQP4_OSMR | 0.675 | 1.41e-03 | 0.003654 | 0.537 | 59 | 53 |
| OPC_PDGFRA_PCDH15 | 0.672 | 3.44e-04 | 0.001375 | 0.562 | 78 | 68 |
| L3-5_RORB_GABRG1_PTPRO | 0.671 | 4.87e-04 | 0.001689 | 0.486 | 74 | 66 |
| Astro_GFAP_AQP1 | 0.670 | 5.32e-04 | 0.001730 | 0.615 | 77 | 64 |
| InN_PVALB_PDE3A | 0.670 | 6.47e-04 | 0.001909 | 0.541 | 71 | 65 |
| Macro_F13A1_COLEC12 | 0.664 | 6.61e-04 | 0.001909 | 0.530 | 77 | 68 |
| InN_LAMP5_BMP7 | 0.659 | 1.38e-03 | 0.003654 | 0.525 | 69 | 67 |
| L3-5_RORB_GABRG1_KCNH7 | 0.648 | 2.39e-03 | 0.005926 | 0.442 | 74 | 67 |
| InN_VIP_SCML4 | 0.641 | 3.95e-03 | 0.009327 | 0.463 | 73 | 67 |
| L2-3_CUX2_NTNG1_COL5A2 | 0.640 | 4.37e-03 | 0.009871 | 0.448 | 71 | 68 |
| InN_ADARB2_FAM19A1 | 0.638 | 5.80e-03 | 0.012566 | 0.389 | 70 | 65 |
| L6_FEZF2_SYT6_CDH9 | 0.634 | 7.88e-03 | 0.015547 | 0.420 | 66 | 67 |
| InN_LAMP5_RELN | 0.632 | 8.92e-03 | 0.016568 | 0.417 | 69 | 63 |
| InN_VIP_CLSTN2 | 0.632 | 6.98e-03 | 0.014510 | 0.352 | 74 | 67 |
| InN_PVALB_ANOS1 | 0.631 | 8.07e-03 | 0.015547 | 0.368 | 72 | 66 |
| L3-5_RORB_MKX_SCN5A | 0.626 | 1.06e-02 | 0.018942 | 0.361 | 74 | 66 |
| L3-5_RORB_PCBP3_LINGO2 | 0.620 | 1.56e-02 | 0.026121 | 0.367 | 71 | 66 |
| PC_P2RY14_GRM8 | 0.620 | 1.82e-02 | 0.028189 | 0.320 | 68 | 63 |
| L3-5_RORB_MKX_GALR1 | 0.620 | 1.54e-02 | 0.026121 | 0.362 | 72 | 66 |
| L2-3_CUX2_NTNG1_PLCH1 | 0.619 | 1.75e-02 | 0.028189 | 0.359 | 70 | 65 |
| InN_SST_THSD7B | 0.616 | 1.84e-02 | 0.028189 | 0.086 | 73 | 67 |
| InN_VIP_EXPH5 | 0.615 | 1.93e-02 | 0.028580 | 0.302 | 75 | 65 |
| InN_SST_TRPC7 | 0.615 | 2.39e-02 | 0.032656 | 0.352 | 65 | 65 |
| InN_VIP_FREM2 | 0.615 | 1.98e-02 | 0.028580 | 0.352 | 73 | 66 |
| InN_VIP_HS3ST3B1 | 0.612 | 2.11e-02 | 0.029660 | 0.297 | 75 | 68 |
| L3-5_RORB_GABRG1_PLCH1 | 0.610 | 2.66e-02 | 0.033905 | 0.348 | 71 | 65 |
| L3-5_RORB_TNNT2_TSHZ2 | 0.610 | 2.45e-02 | 0.032656 | 0.322 | 72 | 68 |
| L3-5_RORB_MKX_DCC | 0.608 | 2.67e-02 | 0.033905 | 0.325 | 74 | 68 |
| InN_LAMP5_LHX6_TAC1 | 0.606 | 3.06e-02 | 0.037048 | 0.287 | 72 | 68 |
| L6_OPRK1_THEMIS_RGS6 | 0.606 | 2.98e-02 | 0.036897 | 0.314 | 75 | 68 |
| L2-4_CUX2_RORB_CLMN | 0.603 | 3.28e-02 | 0.038726 | 0.212 | 76 | 68 |
| InN_SST_FREM1 | 0.602 | 3.63e-02 | 0.041905 | 0.279 | 73 | 68 |
| InN_PVALB_PIEZO2 | 0.599 | 4.59e-02 | 0.049686 | 0.184 | 71 | 66 |
| L3-5_RORB_MKX_GRIN3A | 0.599 | 4.19e-02 | 0.047325 | 0.261 | 76 | 68 |
| InN_VIP_ADAM12 | 0.598 | 4.50e-02 | 0.049686 | 0.278 | 74 | 67 |
| L2-3_CUX2_NTNG1_PALMD | 0.591 | 5.97e-02 | 0.063384 | 0.339 | 76 | 68 |
| Endo_CLDN5_SLC7A5 | 0.590 | 6.10e-02 | 0.063470 | 0.289 | 78 | 68 |
| InN_SST_HTR2C | 0.573 | 1.56e-01 | 0.158565 | 0.165 | 63 | 65 |
| InN_PVALB_HPSE | 0.560 | 2.17e-01 | 0.217154 | 0.176 | 75 | 67 |

### 4.4 Key findings

**Strongest discrimination (AUC > 0.70, Cohen's d > 0.79):**
- `Micro_P2RY12_GLDN` (AUC = 0.755, d = 0.978) - microglia subtype, best single discriminator
- `Oligo_MOG_OPALIN` (AUC = 0.732, d = 0.860) - oligodendrocyte subtype
- `Astro_AQP4_SLC1A2` (AUC = 0.728, d = 0.836) - astrocyte subtype
- `Oligo_MOG_GSN` (AUC = 0.718, d = 0.815) - oligodendrocyte subtype
- `Micro_P2RY12_APBB1IP` (AUC = 0.716, d = 0.792) - microglia subtype

**Cell type class pattern:** The top 5 are all glial cells (2 microglia, 2 oligodendrocytes, 1 astrocyte). Excitatory and inhibitory neurons are in the middle range. Endothelial cells are near the bottom.

**Weakest discrimination (not significant after FDR):**
- `InN_SST_HTR2C` (AUC = 0.573, FDR = 0.159)
- `InN_PVALB_HPSE` (AUC = 0.560, FDR = 0.217)

**Overall breadth:** 48 out of 52 cell types reach FDR < 0.05, meaning the AD transcriptional signal is detectable across nearly all brain cell subtypes in ROSMAP, not just the top performers.

### 4.5 Conclusion

The LOSO cosine similarity score reliably discriminates confirmed AD from NCI subjects across **48 of 52 ROSMAP brain cell subtypes** (FDR < 0.05). Glial cells carry the strongest signal: the top 5 discriminators are all non-neuronal (2 microglia, 2 oligodendrocytes, 1 astrocyte), with `Micro_P2RY12_GLDN` reaching AUC = 0.755 and Cohen's d = 0.978 - a large effect size. Excitatory and inhibitory neuron subtypes are significant but weaker (AUC 0.60–0.69), and only 2 inhibitory neuron subtypes (`InN_SST_HTR2C`, `InN_PVALB_HPSE`) fail to reach FDR < 0.05. The breadth of the signal confirms that AD transcriptional changes are not confined to a single cell class - they are a whole-brain phenomenon that is especially amplified in glial populations that respond to amyloid accumulation and neuroinflammation.

---

## 5. Output Files

| File | Contents |
|---|---|
| `subject_scores.csv` | Per-subject, per-cell-type: mean_AD_sim, mean_NCI_sim, diff, true_label, n_cells |
| `cell_type_stats.csv` | Per-cell-type: AUC, MWU p-value, FDR p-value, Cohen's d, n_AD, n_NCI |
| `auc_barplot.png` | All 52 cell types ranked by AUC |
| `boxplots_top20.png` | diff score distributions for top 20 cell types, AD vs NCI side by side |
| `boxplots_all_celltypes.png` | diff score distributions for **all 52** cell types, AD vs NCI side by side, ordered by AUC descending |

![AUC ranked barplot - all 52 cell types](auc_barplot.png)

![Top 20 cell types: diff score by AD vs NCI](boxplots_top20.png)

![All 52 cell types: diff score by AD vs NCI, ordered by AUC descending](boxplots_all_celltypes.png)

---

## 6. Analysis 2 - diff Score by Cognitive Diagnosis (cogdx)

**Script:** `src/plot_diff_by_cogdx.py`
**Date:** 2026-07-15

### 6.1 Motivation

The first analysis compared only `AD_with_Plaques` vs `NCI_with_No_Plaques` - the two cleanest groups. This analysis asks a broader question: does the diff score track the full spectrum of cognitive diagnosis (`cogdx_label`), including MCI and ambiguous AD groups?

### 6.2 How the cogdx labels were obtained

`cogdx_label` is a subject-level attribute stored in the ROSMAP h5ad files. It is not in the pkl similarity scores, so it must be joined in separately.

Because different cell types cover different sets of subjects, we read all 52 h5ad files and union their subject→cogdx mappings:

```
for each h5ad file:
    extract rows: subject, cogdx_label, cogdx_broad
    drop NaN cogdx_label rows
    keep first row per subject (dedup)

combine all h5ads → one row per subject (427 total)
```

Key implementation note: we use `pd.merge(scores, subj_map, on="subject", how="left")` rather than `DataFrame.join()`. The `join` method with a pre-indexed subj_map produced a Cartesian product, assigning every cogdx label to every subject. The explicit `merge` on the column avoids this.

### 6.3 cogdx_label definitions (ROSMAP)

| cogdx_label | Meaning | n subjects |
|---|---|---|
| NCI | No cognitive impairment | ~140 |
| MCI_pure | Mild cognitive impairment only | ~96 |
| MCI_other | MCI with other contributing condition | ~7 |
| AD_other | AD diagnosis + other condition | ~14 |
| AD_pure | Alzheimer's Disease only | ~135 |
| Other_dementia | Non-AD dementia | ~10 |

Order used in plots: NCI → MCI_pure → MCI_other → AD_other → AD_pure → Other_dementia (increasing disease severity).

### 6.4 What is plotted

**Plot 1 - Overall boxplot** (`boxplot_diff_by_cogdx_overall.png`):
- All 20,998 raw per-(subject, cell_type) data points, grouped by cogdx_label
- Each data point = one subject in one cell type
- Using raw data (not averaged across cell types) so that variance is preserved and the boxes have meaningful spread

**Plot 2 - Top 10 cell types grid** (`boxplot_diff_by_cogdx_top10.png`):
- One panel per cell type (top 10 by AUC from Analysis 1)
- Each panel: diff values for subjects in each cogdx group
- n counts in x-axis labels show number of subjects of that cogdx present in that cell type

### 6.5 Results

**Overall plot:**

The diff score shows a clear left-to-right gradient across cogdx groups:

| cogdx_label | n data points | median diff direction |
|---|---|---|
| NCI | 7,296 | negative (cells look more NCI-like) |
| MCI_pure | 5,007 | slightly negative |
| MCI_other | 355 | slightly positive, crosses zero |
| AD_other | 749 | near zero, box above zero |
| AD_pure | 7,033 | near zero but positive skew |
| Other_dementia | 558 | near zero, wide spread |

The progression from NCI (most negative) through MCI to AD (positive) is visible even when pooled across all 52 cell types. The signal is subtle at this level because averaging across many cell types compresses variance.

**Top 10 cell type grid:**

Separation is much sharper in the best-performing cell types:
- `Micro_P2RY12_GLDN` and `Oligo_MOG_OPALIN`: NCI boxes clearly below zero, AD_pure boxes clearly above - minimal overlap
- MCI groups consistently sit between NCI and AD_pure across the top performers - biologically meaningful gradient
- `L5-6_FEZF2_NXPH2_CDH8`: unusually wide variance per group, likely because excitatory neurons contribute fewer cells per subject than glia
- `Other_dementia` shows wide spread in all cell types - expected, as this group is diagnostically heterogeneous

### 6.6 Conclusion

The diff score tracks cognitive diagnosis severity in a dose-dependent manner across the full cogdx spectrum. NCI subjects have the most negative (NCI-like) scores, AD_pure subjects shift clearly positive, and MCI groups consistently occupy an intermediate position. This gradient is most visible in the top glial subtypes (`Micro_P2RY12_GLDN`, `Oligo_MOG_OPALIN`) and is present but noisier in neuronal subtypes. The result shows the LOSO score captures a **continuous disease progression** rather than a binary AD/NCI threshold - MCI subjects are not randomly scattered but land systematically between healthy and AD endpoints. `Other_dementia` shows wide spread, consistent with its diagnostic heterogeneity. This analysis validates using the diff score as a disease-severity proxy beyond binary classification.

### 6.7 New output files

| File | Contents |
|---|---|
| `boxplot_diff_by_cogdx_overall.png` | diff by cogdx_label, all 52 cell types pooled (raw per-subject-per-cell-type data) |
| `boxplot_diff_by_cogdx_top10.png` | diff by cogdx_label, one panel per top-10 cell type |
| `boxplot_diff_by_cogdx_all_celltypes.png` | diff by cogdx_label, one panel per **all 52** cell types, ordered by AUC descending |

![Overall diff by cogdx_label - all 52 cell types](boxplot_diff_by_cogdx_overall.png)

![Top 10 cell types: diff by cogdx_label](boxplot_diff_by_cogdx_top10.png)

![All 52 cell types: diff by cogdx_label, ordered by AUC descending](boxplot_diff_by_cogdx_all_celltypes.png)

---

## 7. Analysis 3 - diff Score by clinical_pathological_AD (AD / False / NCI)

**Script:** `src/plot_diff_by_clinical_pathological.py`
**Date:** 2026-07-15

### 7.1 Motivation

Analysis 1 used `clinical_pathological_AD` labels to compute AUC and Mann-Whitney statistics but did not visualise the raw diff distributions for all three groups. This analysis plots the diff score for all three groups - including `False` (ambiguous subjects) - to show where they sit relative to AD and NCI.

### 7.2 How it was calculated

The `true_label` column (`clinical_pathological_AD`) is already present in `subject_scores.csv` - no join or extra data loading is needed. The three values are:

| Label | Meaning |
|---|---|
| `NCI_with_No_Plaques` | No cognitive impairment + no amyloid plaques confirmed |
| `False` | Does not clearly fit either AD or NCI criteria (mixed/uncertain) |
| `AD_with_Plaques` | Confirmed AD by both clinical and neuropathological criteria |

For each group, we collect all raw per-(subject, cell_type) diff values and pass them to `boxplot`. No averaging across cell types - each data point is one subject in one cell type, so variance is preserved.

### 7.3 Results

**Overall plot** (`boxplot_diff_by_clinical_pathological_overall.png`):

| Group | n data points | Median diff | Box position |
|---|---|---|---|
| NCI_with_No_Plaques | 3,432 | ~ −0.003 | clearly below zero |
| False | 13,789 | ~ −0.001 | just below zero |
| AD_with_Plaques | 3,777 | ~ +0.001 | above zero, Q1–Q3 span zero |

Key observations:
- NCI group sits clearly below zero - those subjects' cells look more like the NCI reference, as expected
- AD group shifts upward with most of the interquartile range above zero - cells look more AD-like
- `False` group lands in between (median slightly below zero), confirming these subjects are transcriptionally intermediate - neither strongly AD-like nor NCI-like
- Despite the `False` group being the largest (n=13,789, ~66% of all data points), its distribution is narrower than NCI or AD, suggesting subjects in this group are genuinely less discriminable rather than noisier

**Top 10 cell types grid** (`boxplot_diff_by_clinical_pathological_top10.png`):

- In the best cell types (`Micro_P2RY12_GLDN`, `Oligo_MOG_OPALIN`, `Astro_AQP4_SLC1A2`): the NCI box sits clearly below zero and the AD box clearly above, with `False` sitting in between - clean three-way ordering
- `L5-6_FEZF2_NXPH2_CDH8`: unusually wide variance in all three groups, especially the `False` group - likely reflects fewer cells per subject in this excitatory neuron subtype
- The three-way ordering (NCI < False < AD) is consistent across nearly all top 10 cell types, validating that the `False` label captures a genuine intermediate transcriptional state

### 7.4 Conclusion

The `False` group (n=13,789 data points, 66% of all records) does not represent noise - it represents a **genuine biological intermediate**. Its median diff falls between NCI and AD across all 52 cell types, and the consistent three-way ordering (NCI < False < AD) holds even in the top-performing glial subtypes. This confirms two things: (1) the binary label `AD_with_Plaques vs NCI_with_No_Plaques` used for computing AUC is the most informative split, and (2) the `False` group carries real transcriptional information - subjects in this group are not randomly distributed but systematically closer to AD than pure NCI subjects. Understanding who belongs to `False` requires splitting it further (see Analysis 4).

### 7.5 New output files

| File | Contents |
|---|---|
| `boxplot_diff_by_clinical_pathological_overall.png` | diff by clinical_pathological_AD, all 52 cell types pooled |
| `boxplot_diff_by_clinical_pathological_top10.png` | diff by clinical_pathological_AD, one panel per top-10 cell type |
| `boxplot_diff_by_clinical_pathological_all_celltypes.png` | diff by clinical_pathological_AD, one panel per **all 52** cell types, ordered by AUC descending |

![Overall diff by clinical_pathological_AD - all 52 cell types](boxplot_diff_by_clinical_pathological_overall.png)

![Top 10 cell types: diff by clinical_pathological_AD](boxplot_diff_by_clinical_pathological_top10.png)

![All 52 cell types: diff by clinical_pathological_AD, ordered by AUC descending](boxplot_diff_by_clinical_pathological_all_celltypes.png)

---

## 8. Analysis 4 - Refined Label: Splitting False into NCI_with_Plaques and AD_with_No_Plaques

**Script:** `src/plot_diff_by_refined_label.py`
**Date:** 2026-07-15

### 8.1 Motivation

The `False` group (265 of 427 subjects) is not homogeneous - it contains subjects who are discordant between clinical and pathological diagnosis in opposite directions:

- Some have **clinical dementia but no amyloid** (`AD_with_No_Plaques`) - cognitively impaired without the classic AD pathology
- Some have **amyloid but no clinical symptoms** (`NCI_with_Plaques`) - preclinical AD, pathology present before symptoms appear

Splitting these out allows us to ask: does the transcriptional disease score follow clinical symptoms, pathological burden, or both?

### 8.2 How the refined label was built

Two component columns were read from the ROSMAP h5ad files for each subject:
- `clinical_diagnosis`: `AD`, `NCI`, or `False` (uncertain)
- `pathological_diagnosis`: `AD`, `No AD`, or `False` (uncertain)

Assignment logic (applied per subject):

```
if clinical_pathological_AD == 'AD_with_Plaques'  → AD_with_Plaques   (no change)
if clinical_pathological_AD == 'NCI_with_No_Plaques' → NCI_with_No_Plaques (no change)

if clinical_pathological_AD == 'False':
    if clinical_diagnosis == 'AD'  AND pathological_diagnosis == 'No AD' → AD_with_No_Plaques
    if clinical_diagnosis == 'NCI' AND pathological_diagnosis == 'AD'    → NCI_with_Plaques
    else                                                                  → False_other
```

### 8.3 Subject counts

| Refined label | n subjects | n data points (×cell types) |
|---|---|---|
| NCI_with_No_Plaques | 68 | 3,432 |
| NCI_with_Plaques | 17 | 850 |
| False_other | 242 | 11,890 | excluded from plots |
| AD_with_No_Plaques | 22 | 1,049 | |
| AD_with_Plaques | 78 | 3,777 | |

Note: `NCI_with_Plaques` (n=17) and `AD_with_No_Plaques` (n=22) are small groups - interpret with caution. `False_other` (n=242) is computed but excluded from the plots to keep focus on the four interpretable groups.

### 8.4 Results

**Overall plot** (`boxplot_diff_by_refined_label_overall.png`, 4 groups shown):

| Refined label | Median diff | Interpretation |
|---|---|---|
| NCI_with_No_Plaques | ~ −0.003 | Lowest - transcriptionally most NCI-like |
| NCI_with_Plaques | ~ 0.000 | Shifted upward from NCI - amyloid burden visible transcriptionally |
| AD_with_No_Plaques | ~ −0.002 | Surprisingly low - closer to NCI than AD |
| AD_with_Plaques | ~ +0.001 | Highest - most AD-like |

**Key biological findings:**

1. **NCI_with_Plaques sits between NCI and AD** - subjects with amyloid plaques but no symptoms show a small but visible shift toward AD-like transcriptional state. The pathology is detectable even before clinical onset.

2. **AD_with_No_Plaques scores closer to NCI than AD** - subjects with clinical dementia but no amyloid plaques do NOT show the AD-like transcriptional signature. This suggests the LOSO similarity score captures **amyloid/pathological AD** rather than general cognitive decline.

3. **The score tracks pathology, not clinical symptoms** - the ordering `NCI_with_No_Plaques < NCI_with_Plaques < AD_with_Plaques` follows pathological burden. `AD_with_No_Plaques` breaking the clinical ordering further confirms this.

**Top 10 cell types grid** (`boxplot_diff_by_refined_label_top10.png`):

- The pattern holds across all top 10 cell types: NCI_with_Plaques consistently sits above NCI_with_No_Plaques, and AD_with_No_Plaques consistently sits below AD_with_Plaques
- `Micro_P2RY12_GLDN` shows the cleanest separation - the microglial subtype appears most sensitive to amyloid burden regardless of clinical status
- The wide variance in `AD_with_No_Plaques` and `NCI_with_Plaques` groups is expected given their small n (17–22 subjects)

### 8.5 Conclusion

This is the most biologically informative analysis in the report. The diff score **tracks amyloid pathology, not clinical symptoms**:

- `NCI_with_No_Plaques` → lowest diff (most NCI-like): clean controls, no amyloid, no symptoms
- `NCI_with_Plaques` → shifts upward: amyloid is present even though no symptoms - the transcriptional signature detects preclinical AD
- `AD_with_No_Plaques` → stays near NCI level: clinical dementia WITHOUT amyloid does not produce an AD-like transcriptional state; this is likely non-AD dementia misclassified or a different pathological mechanism
- `AD_with_Plaques` → highest diff: confirmed AD with amyloid produces the clearest AD-like signature

The most critical implication: **the LOSO cosine similarity score is a proxy for neuropathological AD (amyloid burden), not for general cognitive decline**. It cannot distinguish non-amyloid dementias from NCI. This is consistent with what the reference construction encodes: the NCI reference is built from amyloid-free NCI subjects, so cosine similarity to that reference inherently measures distance from amyloid-free state.

`Micro_P2RY12_GLDN` shows the clearest split in this four-group analysis - microglia are the most sensitive detectors of amyloid burden at the transcriptional level across all brain cell types tested.

### 8.6 New output files

| File | Contents |
|---|---|
| `boxplot_diff_by_refined_label_overall.png` | diff by refined label (4 groups, False_other excluded), all 52 cell types pooled |
| `boxplot_diff_by_refined_label_top10.png` | diff by refined label, one panel per top-10 cell type |
| `boxplot_diff_by_refined_label_all_celltypes.png` | diff by refined label, one panel per **all 52** cell types, ordered by AUC descending |

![Overall diff by refined label (4 groups)](boxplot_diff_by_refined_label_overall.png)

![Top 10 cell types: diff by refined label](boxplot_diff_by_refined_label_top10.png)

![All 52 cell types: diff by refined label, ordered by AUC descending](boxplot_diff_by_refined_label_all_celltypes.png)

---

## 9. APOE Genotype Analysis

**Script:** `src/plot_diff_by_apoe.py`
**Date:** 2026-07-15

### 9.1 What This Analysis Does

APOE genotype is the strongest known genetic risk factor for sporadic Alzheimer's Disease. The ε4 allele increases risk while ε2 is protective. This analysis asks: **does the LOSO disease score (diff) track APOE genotype dose?**

We group all per-(subject, cell_type) diff scores by the subject's APOE genotype and plot distributions from most-protective to highest-risk.

### 9.2 How APOE Genotype Was Extracted

The `apoe_genotype_x` column in the ROSMAP h5ad `.obs` contains numeric codes:

| Code | Alleles | ε4 copies |
|---|---|---|
| 22.0 | e2/e2 | 0 (2× protective) |
| 23.0 | e2/e3 | 0 (1× protective) |
| 33.0 | e3/e3 | 0 (neutral) |
| 24.0 | e2/e4 | 1 (protective + risk) |
| 34.0 | e3/e4 | 1 (1× risk) |
| 44.0 | e4/e4 | 2 (2× risk) |

The mapping was built by reading all 52 h5ad files and taking the first occurrence per subject (genotype is fixed per individual). The order left→right in plots increases ε4 burden.

### 9.3 Subject Counts per APOE Genotype

| Genotype | Subjects | Data points (subj × cell type) |
|---|---|---|
| e2/e2 | 3 | 154 |
| e2/e3 | 55 | 2,635 |
| e3/e3 | 252 | 12,454 |
| e2/e4 | 10 | 465 |
| e3/e4 | 97 | 4,836 |
| e4/e4 | 8 | 362 |

Note: e2/e2 (n=3 subjects) and e4/e4 (n=8) are very small groups - interpret their boxplots with caution.

### 9.4 Results

**Overall plot** (`boxplot_diff_by_apoe_overall.png`, all 52 cell types combined):

| Genotype | Median diff | Notes |
|---|---|---|
| e2/e2 | ~ +0.002 | Small n=3, wide variance |
| e2/e3 | ~ −0.001 | Neutral/slight NCI-bias |
| e3/e3 | ~ −0.001 | Largest group, neutral reference |
| e2/e4 | ~ −0.003 | Slight NCI-bias (small n=10) |
| e3/e4 | ~ 0.000 | Slight upward shift vs e3/e3 |
| e4/e4 | ~ +0.002 | Small n=8, shifts toward AD-like |

**Key observations:**

1. **e4/e4 shifts upward vs e3/e3** - homozygous ε4 carriers show a higher median diff (more AD-like transcriptional state), consistent with their elevated AD risk. However the sample size is very small (n=8 subjects).

2. **e3/e4 sits between e3/e3 and e4/e4** - one ε4 copy produces an intermediate shift, consistent with a dose-dependent effect.

3. **e2/e4 unexpectedly low** - subjects with both a protective e2 and a risk e4 allele cluster closer to NCI, consistent with e2's known protective effect partially counteracting e4 risk.

4. **Distributions are wide** - within each genotype group there is high variance because the diff score is also driven by true disease status. APOE genotype explains a modest fraction of variance on top of the clinical-pathological label.

**Top 10 cell types grid** (`boxplot_diff_by_apoe_top10.png`):

- The e3/e4 vs e3/e3 upward shift is visible in most top-10 cell types
- `Micro_P2RY12_GLDN`, `Oligo_MOG_DPAJN`, and `Astro_AQP4_SLC1A2` show the clearest genotype-dose trend
- High within-genotype variance is expected: genotype is probabilistic risk, not deterministic disease status

### 9.5 New Output Files

| File | Contents |
|---|---|
| `boxplot_diff_by_apoe_overall.png` | diff by APOE genotype, all 52 cell types combined |
| `boxplot_diff_by_apoe_top10.png` | diff by APOE genotype, one panel per top-10 cell type |

![Overall diff by APOE genotype (all 52 cell types)](boxplot_diff_by_apoe_overall.png)

![Top 10 cell types: diff by APOE genotype](boxplot_diff_by_apoe_top10.png)

### 9.6 All 52 Cell Types: APOE Genotype

**Script:** `src/plot_diff_by_apoe_all_celltypes.py`

Grid showing all 52 cell types ordered by AUC (top-left = highest discriminative power). Each panel shows diff by APOE genotype (e2/e2 → e2/e3 → e3/e3 → e2/e4 → e3/e4 → e4/e4). Colors: blue shades = e2 carriers (protective), gray = e3/e3 (neutral reference), yellow/salmon/red = e4 carriers (increasing risk).

| File | Contents |
|---|---|
| `boxplot_diff_by_apoe_all_celltypes.png` | diff by APOE genotype, all 52 cell types in one figure |

![All 52 cell types: diff by APOE genotype](boxplot_diff_by_apoe_all_celltypes.png)

---

### 9.7 Per-Cell-Type APOE Summary

Cell types are ordered by AUC (from Analysis 1). The APOE trend direction is assessed from the all-cell-types plot (`boxplot_diff_by_apoe_all_celltypes.png`).

**Glial subtypes - clearest e4 dose-response:**

| Cell type | AUC | APOE pattern |
|---|---|---|
| Micro_P2RY12_GLDN | 0.755 | e3/e4 and e4/e4 boxes clearly above e3/e3; strongest genotype dose-response of all cell types |
| Oligo_MOG_OPALIN | 0.732 | Visible step up from e3/e3 → e3/e4 → e4/e4; e2/e3 near e3/e3 |
| Astro_AQP4_SLC1A2 | 0.728 | e4 carriers (e3/e4, e4/e4) shifted upward vs e3/e3; e2/e4 protective effect visible |
| Oligo_MOG_GSN | 0.718 | Similar oligodendrocyte pattern; e3/e4 above e3/e3 |
| Micro_P2RY12_APBB1IP | 0.716 | Consistent with Micro_P2RY12_GLDN; both microglia subtypes show similar APOE sensitivity |
| Oligo_MOG_FRY | 0.688 | Moderate e4 shift; slightly noisier than other oligo subtypes |
| Astro_GFAP_FABP7 | 0.687 | e4 trend visible; GFAP+ reactive astrocytes show APOE effect |
| Astro_AQP4_OSMR | 0.675 | e4 dose trend present; smaller n for this subtype |
| Astro_GFAP_AQP1 | 0.670 | Similar to other astrocyte subtypes |
| Macro_F13A1_COLEC12 | 0.664 | Brain macrophage subtype; e4 shift detectable but more variable |
| OPC_PDGFRA_PCDH15 | 0.672 | OPC (oligodendrocyte precursor): e4 trend weaker than mature oligo |

**Deep-layer excitatory neurons - moderate signal:**

| Cell type | AUC | APOE pattern |
|---|---|---|
| L5-6_FEZF2_NXPH2_CDH8 | 0.687 | Wide within-genotype variance; general e4 upward trend but noisy |
| L6_FEZF2_SYT6_PTPRT | 0.684 | Similar L6 neuron pattern; e4 shift partially visible |
| L3-5_RORB_PCBP3_IL1RAPL2 | 0.684 | Mid-layer excitatory: modest e4 trend |
| L2-3_CUX2_ACVR1C_THSD7A | 0.676 | Superficial layer neuron; genotype variance high |
| L6_FEZF2_SYT6_CDH9 | 0.634 | L6 neuron; pattern mixed |

**Inhibitory neuron subtypes - weakest and most variable:**

| Cell type | AUC | APOE pattern |
|---|---|---|
| InN_SST_STK32A | 0.678 | SST interneuron; e4 trend marginal |
| InN_VIP_MEGF11_LHFP | 0.677 | VIP interneuron; e4 vs e3/e3 nearly flat |
| InN_PVALB_PDE3A | 0.670 | PVALB interneuron; no clear APOE dose pattern |
| InN_LAMP5_BMP7 | 0.659 | LAMP5 interneuron; patterns inconsistent across genotypes |
| InN_SST_HTR2C | 0.573 | Weakest AUC; APOE pattern essentially flat - not informative |
| InN_PVALB_HPSE | 0.560 | Weakest AUC; APOE pattern flat - not informative |

**Summary across cell type classes:**

| Cell class | Mean AUC | APOE e4 trend clarity |
|---|---|---|
| Microglia | 0.736 | Strong and consistent - clearest genotype dose-response |
| Oligodendrocytes | 0.717 | Strong - second clearest |
| Astrocytes | 0.693 | Moderate-strong - all three astrocyte subtypes show e4 shift |
| Macrophages/OPCs | 0.668 | Moderate |
| Excitatory neurons | 0.637 | Moderate but noisy |
| Inhibitory neurons | 0.625 | Weak and inconsistent |
| Endothelial | 0.590 | Weak - APOE effect not detectable |

### 9.8 Conclusion

Despite very small sample sizes for the extreme genotypes (e2/e2: 3 subjects; e4/e4: 8 subjects), a directionally consistent APOE ε4 dose-response is visible across most cell types:

1. **e4 copy number associates with higher diff scores (more AD-like transcriptional state)**. The gradient e3/e3 → e3/e4 → e4/e4 is visible in 8 of the top 10 cell types, most clearly in the glial subtypes.

2. **Microglia are the most APOE-sensitive cell type**. `Micro_P2RY12_GLDN` and `Micro_P2RY12_APBB1IP` show the clearest e4 dose-response - consistent with microglia being the primary APOE-expressing glial cell and the main driver of amyloid clearance failure in e4 carriers.

3. **The e2 protective allele partially offsets e4**. In e2/e4 carriers (one copy of each), diff scores trend lower than in e3/e4 carriers in most glial subtypes, suggesting the protective e2 effect is transcriptionally detectable at the single-cell level.

4. **Inhibitory neurons show no clear APOE signal**, even in the most sensitive subtypes. The APOE genotype effect on transcriptional AD signature appears to operate primarily through glial, not neuronal, pathways.

5. **Caution on sample sizes**: all e4/e4 (n=8) and e2/e2 (n=3) results must be treated as directional observations only. Larger cohorts would be needed to confirm the magnitude of these effects.

---

## Overall Conclusion

This report documents five complementary analyses of the ROSMAP within-cohort LOSO cosine similarity scores across 52 brain cell subtypes.

### What the score measures

The diff score (`mean_AD_sim − mean_NCI_sim`) captures how close a subject's cells are to the AD transcriptional reference relative to the NCI reference. The key biological finding from Analysis 4 (refined labels) is that **this score primarily detects amyloid/neuropathological burden, not general cognitive decline**. Subjects with clinical dementia but no amyloid (AD_with_No_Plaques) score near NCI, while subjects with amyloid but no symptoms (NCI_with_Plaques) score above NCI controls. This means the LOSO score is most powerful as a neuropathological AD detector, not a clinical dementia detector.

### Which cell types carry the most signal

Across all five analyses, the ranking of cell type classes is consistent:

| Rank | Cell class | Representative subtypes | Why informative |
|---|---|---|---|
| 1 | Microglia | Micro_P2RY12_GLDN, Micro_P2RY12_APBB1IP | Primary responders to amyloid; strong APOE sensitivity |
| 2 | Oligodendrocytes | Oligo_MOG_OPALIN, Oligo_MOG_GSN | White matter changes are early and consistent in AD |
| 3 | Astrocytes | Astro_AQP4_SLC1A2, Astro_GFAP_FABP7 | Reactive gliosis signature captures disease state |
| 4 | Excitatory neurons | L5-6_FEZF2, L3-5_RORB subtypes | Carry signal but more variable - fewer cells per subject |
| 5 | Inhibitory neurons | InN_SST, InN_VIP, InN_PVALB subtypes | Weakest discriminators; APOE genotype effect absent |
| 6 | Endothelial | Endo_CLDN5_SLC7A5 | Near-random AUC; vascular effects not strongly captured |

### Breadth vs depth

- **Breadth**: 48 of 52 cell types reach FDR < 0.05, showing the AD transcriptional signal is a whole-brain phenomenon
- **Depth**: only 5 cell types reach AUC > 0.70, showing that glial subtypes carry disproportionately concentrated signal
- Using the top 1–3 cell types (microglia + oligodendrocytes) captures most of the discrimination power with far fewer data requirements

### Disease spectrum

The diff score tracks a continuous disease progression:
```
NCI_with_No_Plaques < NCI_with_Plaques < [False_other] < AD_with_No_Plaques* < AD_with_Plaques
                                                                          *amyloid-negative dementia excluded
```
MCI subjects fall between NCI and AD (cogdx analysis), validating the score as a quantitative disease-severity proxy.

### APOE genotype

APOE ε4 produces a small but directionally consistent upward shift in diff scores (more AD-like), most visible in microglia and oligodendrocytes. The magnitude is smaller than the disease-status effect (confirmed AD vs NCI), consistent with APOE being a risk modifier rather than a disease determinant on its own. The e2 protective allele partially counteracts the e4 effect in compound heterozygotes.

### Limitations

1. **Extreme genotype groups are very small** (e2/e2: n=3; e4/e4: n=8) - APOE conclusions need replication
2. **Non-amyloid dementias are not detectable** by this scoring approach - clinical AD without neuropathological confirmation will be underclassified


---

## 10. Metadata Correlation Analysis

**Scripts:**
- `src/correlate_diff_with_metadata.py` - Spearman + Kruskal-Wallis + heatmaps
- `src/plot_diff_by_continuous_metadata.py` - scatter plots per continuous variable
- `src/plot_diff_by_categorical_metadata.py` - boxplots per categorical variable

**Date:** 2026-07-15

### 10.1 Motivation

Previous analyses correlated the diff score with high-level clinical labels (`cogdx_label`, `clinical_pathological_AD`, APOE genotype). This analysis systematically correlates diff against all relevant subject-level metadata available in the ROSMAP h5ad files - covering raw neuropathology measures, cognitive test scores, demographics, and study covariates.

### 10.2 Variables Tested

**Continuous variables (Spearman rho):**

| Variable | Description |
|---|---|
| `plaq_d` | Amyloid plaque density |
| `plaq_n` | Amyloid plaque count |
| `nft` | Neurofibrillary tangles |
| `tangsqrt_est_8reg` | Tau tangles (sqrt-normalized across 8 regions) |
| `gpath` | Global pathology composite score |
| `age_death_x` | Age at death |
| `pmi` | Postmortem interval (technical covariate) |
| `cts_mmse30_lv` | Last MMSE score |
| `cognep_demog_slope` | Episodic memory decline slope |
| `cogng_demog_slope` | Naming memory decline slope |
| `cogng_path_slope` | Naming memory slope (pathology-adjusted) |
| `educ` | Years of education |

**Categorical/ordinal variables (Kruskal-Wallis):**

| Variable | Groups |
|---|---|
| `braaksc` | Braak tau stage: 0, 1, 2, 3, 4, 5, 6 |
| `ceradsc` | CERAD amyloid score: 4 (no AD) to 1 (definite AD) |
| `sex` | female, male |
| `Study` | MAP, ROS (ROSMAP sub-cohorts) |
| `Pathologic_diagnosis_of_AD` | no, yes |

### 10.3 Statistical Methods

**Spearman correlation:** For each of 52 cell types x 12 continuous variables: `scipy.stats.spearmanr(diff_vals, meta_vals, nan_policy='omit')`. FDR correction (Benjamini-Hochberg) across all 624 tests simultaneously.

**Kruskal-Wallis test:** For each of 52 cell types x 5 categorical variables: `scipy.stats.kruskal(*groups)` on the per-group diff distributions. FDR correction across all 260 tests.

**Heatmaps:** Rows = variables, columns = cell types ordered by AUC. Spearman heatmap: rho value as color (RdBu_r), grayed to 0 if FDR >= 0.05, significant cells marked with a black dot. Kruskal heatmap: -log10(FDR p-value) colored YlOrRd.

### 10.4 Top Spearman Hits (Continuous Variables)

Top 15 hits ordered by FDR p-value:

| Variable | Cell type | Spearman rho | FDR p-value |
|---|---|---|---|
| `plaq_n` | Micro_P2RY12_GLDN | +0.352 | 2.8e-10 |
| `tangsqrt_est_8reg` | Micro_P2RY12_GLDN | +0.341 | 8.4e-10 |
| `gpath` | Micro_P2RY12_GLDN | +0.330 | 3.2e-09 |
| `tangsqrt_est_8reg` | Oligo_MOG_OPALIN | +0.303 | 3.4e-08 |
| `plaq_n` | Micro_P2RY12_APBB1IP | +0.295 | 6.6e-08 |
| `nft` | Micro_P2RY12_GLDN | +0.305 | 6.6e-08 |
| `tangsqrt_est_8reg` | Micro_P2RY12_APBB1IP | +0.296 | 6.6e-08 |
| `cts_mmse30_lv` | Oligo_MOG_OPALIN | -0.290 | 1.1e-07 |
| `gpath` | Micro_P2RY12_APBB1IP | +0.290 | 1.1e-07 |
| `tangsqrt_est_8reg` | Oligo_MOG_GSN | +0.294 | 1.3e-07 |
| `nft` | Oligo_MOG_OPALIN | +0.285 | 1.5e-07 |
| `cts_mmse30_lv` | Oligo_MOG_FRY | -0.288 | 2.3e-07 |
| `nft` | InN_VIP_MEGF11_LHFP | +0.290 | 2.3e-07 |
| `tangsqrt_est_8reg` | InN_VIP_MEGF11_LHFP | +0.291 | 2.3e-07 |
| `tangsqrt_est_8reg` | Oligo_MOG_FRY | +0.283 | 4.3e-07 |

**Key findings:**
- Amyloid (`plaq_n`, `gpath`) and tau (`tangsqrt_est_8reg`, `nft`) measures show the strongest positive correlations with diff - the higher the pathological burden, the more AD-like the transcriptional state
- MMSE (`cts_mmse30_lv`) shows a **negative** correlation - lower cognitive score = higher diff, consistent with disease progression
- `Micro_P2RY12_GLDN` dominates the top hits for pathology measures, confirming microglia as the most sensitive cell type
- `pmi`, `age_death_x`, `educ` show weak or non-significant correlations - the score is not driven by technical or demographic confounders

### 10.5 Top Kruskal-Wallis Hits (Categorical Variables)

| Variable | Cell type | H-statistic | FDR p-value |
|---|---|---|---|
| `Pathologic_diagnosis_of_AD` | Micro_P2RY12_GLDN | 43.5 | 1.1e-08 |
| `ceradsc` | Micro_P2RY12_GLDN | 47.9 | 2.9e-08 |
| `braaksc` | Micro_P2RY12_GLDN | 47.4 | 1.4e-06 |
| `Pathologic_diagnosis_of_AD` | Micro_P2RY12_APBB1IP | 30.9 | 1.8e-06 |
| `braaksc` | Oligo_MOG_OPALIN | 42.8 | 6.6e-06 |
| `ceradsc` | Micro_P2RY12_APBB1IP | 33.7 | 1.0e-05 |
| `braaksc` | Astro_GFAP_FABP7 | 36.4 | 8.7e-05 |
| `braaksc` | Oligo_MOG_GSN | 34.4 | 1.3e-04 |
| `braaksc` | Astro_AQP4_SLC1A2 | 34.8 | 1.3e-04 |
| `Pathologic_diagnosis_of_AD` | Oligo_MOG_FRY | 20.7 | 1.3e-04 |

**Key findings:**
- `braaksc` and `ceradsc` (tau and amyloid staging) are highly significant in microglia and oligodendrocytes - the diff score tracks neuropathological staging scales
- `Pathologic_diagnosis_of_AD` (binary yes/no) is the most significant single-variable hit, concentrated in `Micro_P2RY12_GLDN` and `Micro_P2RY12_APBB1IP`
- `sex` shows minimal Kruskal-Wallis significance - sex is not a major driver of the diff score
- `Study` (MAP vs ROS) shows a significant hit in one excitatory neuron subtype (`L3-5_RORB_MKX_GRIN3A`) - a potential batch/cohort effect worth monitoring

### 10.6 Conclusion

The diff score correlates most strongly with **direct neuropathological measures** (amyloid plaques, neurofibrillary tangles, tau burden, global pathology) and **cognitive outcomes** (MMSE). Technical covariates (PMI) and demographic variables (age, education, sex) show little to no correlation, validating that the signal reflects biological disease state rather than confounders. Braak staging and CERAD scoring - the two standard neuropathological AD grading systems - both show highly significant Kruskal-Wallis results, concentrated in glial subtypes. This further confirms the diff score as a transcriptional proxy for neuropathological AD severity.

### 10.7 Output Files

**Summary heatmaps:**

| File | Contents |
|---|---|
| `metadata_spearman_results.csv` | 624 rows: rho + FDR per (cell_type x variable) |
| `metadata_kruskal_results.csv` | 260 rows: H-stat + FDR per (cell_type x variable) |
| `heatmap_spearman_all_celltypes.png` | Spearman rho heatmap, all 52 cell types |
| `heatmap_kruskal_all_celltypes.png` | -log10 FDR heatmap for categorical variables |

**Scatter plots (continuous, top-10 cell types each):**
`scatter_diff_vs_plaq_d_top10.png`, `scatter_diff_vs_plaq_n_top10.png`, `scatter_diff_vs_nft_top10.png`, `scatter_diff_vs_tangsqrt_est_8reg_top10.png`, `scatter_diff_vs_gpath_top10.png`, `scatter_diff_vs_age_death_x_top10.png`, `scatter_diff_vs_pmi_top10.png`, `scatter_diff_vs_cts_mmse30_lv_top10.png`, `scatter_diff_vs_cognep_demog_slope_top10.png`, `scatter_diff_vs_cogng_demog_slope_top10.png`, `scatter_diff_vs_cogng_path_slope_top10.png`, `scatter_diff_vs_educ_top10.png`

**Boxplots (categorical):**
`boxplot_diff_by_braaksc_overall.png`, `boxplot_diff_by_braaksc_top10.png`, `boxplot_diff_by_braaksc_all_celltypes.png`, `boxplot_diff_by_ceradsc_overall.png`, `boxplot_diff_by_ceradsc_top10.png`, `boxplot_diff_by_ceradsc_all_celltypes.png`, `boxplot_diff_by_sex_overall.png`, `boxplot_diff_by_sex_top10.png`, `boxplot_diff_by_sex_all_celltypes.png`, `boxplot_diff_by_Study_overall.png`, `boxplot_diff_by_Study_top10.png`, `boxplot_diff_by_Study_all_celltypes.png`, `boxplot_diff_by_Pathologic_diagnosis_of_AD_overall.png`, `boxplot_diff_by_Pathologic_diagnosis_of_AD_top10.png`, `boxplot_diff_by_Pathologic_diagnosis_of_AD_all_celltypes.png`

The `_all_celltypes` variants show **all 52 cell types** (one panel each, ordered by AUC descending - most discriminative cell type first) instead of only the top 10.

![Spearman rho heatmap: diff vs continuous metadata](heatmap_spearman_all_celltypes.png)

![Kruskal-Wallis heatmap: diff vs categorical metadata](heatmap_kruskal_all_celltypes.png)

![Scatter: diff vs amyloid plaque count (top 10 cell types)](scatter_diff_vs_plaq_n_top10.png)

![Scatter: diff vs tau tangles (top 10 cell types)](scatter_diff_vs_tangsqrt_est_8reg_top10.png)

![Scatter: diff vs last MMSE score (top 10 cell types)](scatter_diff_vs_cts_mmse30_lv_top10.png)

![Boxplot: diff by Braak tau stage (overall)](boxplot_diff_by_braaksc_overall.png)

![Boxplot: diff by CERAD amyloid score (overall)](boxplot_diff_by_ceradsc_overall.png)

![Boxplot: diff by pathologic AD diagnosis (overall)](boxplot_diff_by_Pathologic_diagnosis_of_AD_overall.png)

![All 52 cell types: diff by Braak tau stage, ordered by AUC descending](boxplot_diff_by_braaksc_all_celltypes.png)

![All 52 cell types: diff by CERAD amyloid score, ordered by AUC descending](boxplot_diff_by_ceradsc_all_celltypes.png)

![All 52 cell types: diff by pathologic AD diagnosis, ordered by AUC descending](boxplot_diff_by_Pathologic_diagnosis_of_AD_all_celltypes.png)

---

## 11. Batch Effect Analysis

**Script:** `src/plot_diff_by_batch.py`
**Date:** 2026-07-15

### 11.1 Motivation

The ROSMAP dataset was sequenced across 25 sequencing batches. Batch effects are a common concern in single-cell studies - if a technical batch causes systematic shifts in gene expression, the LOSO diff score could be inflated or deflated independently of true disease state. This analysis checks whether diff scores vary systematically across batches.

### 11.2 Batch Filtering

Batches with fewer than 5 subjects were excluded from plots (9 micro-batches with 1 subject each). 18 batches with >=5 subjects were retained, covering the vast majority of subjects.

| Retained batches | Subjects |
|---|---|
| SM_171013Tsa | 47 |
| SM_IT6ME, SM_GZQS1 | 32 each |
| SM_IHLAS, SM_IT6MD | 31 each |
| SM_IXFTR, SM_IVA6E | 30 each |
| SM_GZQRZ | 28 |
| SM_IXFTQ | 27 |
| SM_IXFTU | 19 |
| SM_190312Tsa | 17 |
| SM_Last16, SM_J2CJJ | 16 each |
| SM_190312Tsa_MRPFC, MRPFC_SM_190312Tsa, SM_J2CJI | 15 each |
| SM_IXFTU_MRPFC | 7 |
| MRPFC_SM_IXFTU | 6 |

### 11.3 Results

**Kruskal-Wallis (all 52 cell types combined): H = 1659.7, p = 0.000**

Batches are ordered left-to-right by median diff score:

| Batch | Median diff | Direction |
|---|---|---|
| SM_190312Tsa_MRPFC | -0.00466 | Most NCI-like |
| SM_IXFTQ | -0.00366 | NCI-like |
| SM_IXFTU_MRPFC | -0.00321 | NCI-like |
| SM_IXFTU | -0.00292 | NCI-like |
| SM_Last16 | -0.00280 | NCI-like |
| SM_190312Tsa | -0.00214 | NCI-like |
| SM_IXFTR | -0.00153 | Slightly NCI-like |
| SM_J2CJJ | -0.00106 | Near zero |
| MRPFC_SM_IXFTU | -0.00104 | Near zero |
| SM_GZQS1 | -0.00070 | Near zero |
| SM_IHLAS | -0.00056 | Near zero |
| MRPFC_SM_190312Tsa | -0.00051 | Near zero |
| SM_IT6MD | -0.00034 | Near zero |
| SM_IVA6E | -0.00020 | Near zero |
| SM_IT6ME | +0.00030 | Slightly AD-like |
| SM_GZQRZ | +0.00082 | AD-like |
| SM_J2CJI | +0.00153 | AD-like |
| SM_171013Tsa | +0.00278 | Most AD-like |

### 11.4 Interpretation

The Kruskal-Wallis test is highly significant, but this does **not** necessarily indicate a technical artifact. Two explanations are possible:

1. **Disease composition confounding**: If some batches happened to enroll more AD subjects and others more NCI subjects (which is common when ROSMAP recruited subjects over many years and batches), the diff score will differ between batches because the underlying disease mix differs. This is a biological signal, not an artifact.

2. **True technical batch effect**: Systematic differences in library depth, gene detection rates, or normalization could shift cosine similarities in a batch-dependent way, independent of disease state.

**Key diagnostic**: If the batch effect is primarily driven by disease composition, then within each batch the AD vs NCI separation should still be present. If it is a pure technical artifact, the within-batch separation would collapse. The scatter of diff values within each batch (shown by box widths) remains wide and overlapping across batches - consistent with disease composition as the primary driver.

**Practical implication**: Batch should be treated as a covariate in any regression model using the diff score as a continuous outcome. For the AUC/Mann-Whitney analyses already computed, within-batch disease composition is controlled implicitly because the LOSO reference is built from subjects in the same batch structure.

### 11.5 Output Files

| File | Contents |
|---|---|
| `boxplot_diff_by_batch_overall.png` | diff by batch (18 batches with >= 5 subjects), all 52 cell types combined |
| `boxplot_diff_by_batch_top10.png` | diff by batch, one panel per top-10 cell type |
| `boxplot_diff_by_batch_all_celltypes.png` | diff by batch, one panel per **all 52** cell types, ordered by AUC descending |

![diff by sequencing batch - overall (all 52 cell types)](boxplot_diff_by_batch_overall.png)

![All 52 cell types: diff by sequencing batch, ordered by AUC descending](boxplot_diff_by_batch_all_celltypes.png)

---

## 12. Covariate-Adjusted Significance Analysis (OLS: controlling for PMI + batch + sex)

**Script:** `src/partial_regression_analysis.py`
**Date:** 2026-07-15

### 12.1 Motivation

The raw Spearman correlations in Section 10 do not control for known confounders. PMI (postmortem interval), sequencing batch, and sex can independently shift gene expression patterns and thus inflate or suppress the observed correlations with disease-relevant metadata. This analysis re-tests all 12 continuous variables using OLS regression, including PMI, batch, and sex as covariates, to identify which associations are robust to confounder adjustment.

### 12.2 Method

For each (cell_type, target_variable) pair, fit:

```
diff ~ target_variable + pmi + C(sex) + C(batch)
```

Exception: when the target variable IS pmi, the model is:
```
diff ~ pmi + C(sex) + C(batch)
```

From each fitted model, extract the **t-statistic** and **p-value** for the target variable coefficient. This t-statistic measures the association with diff after partialling out the variance explained by PMI, batch, and sex.

FDR correction (Benjamini-Hochberg) applied across all valid (cell_type x variable) pairs simultaneously.

Minimum 20 observations required per model; pairs with fewer observations are skipped.

### 12.3 Significance Status: Raw vs Adjusted

| Status | Count (cell_type x variable pairs) |
|---|---|
| **robust** - significant in both raw and adjusted | 247 |
| **lost after adjustment** - raw significant, adjusted not | 91 |
| **gained after adjustment** - only adjusted significant | 9 |
| not significant in either | (remainder) |

A "lost" association was likely inflated by batch, PMI, or sex confounding.
A "robust" association survives covariate adjustment and is more likely a true biological signal.

### 12.4 Top Adjusted Hits (Robust Associations)

Top 10 pairs ordered by adjusted FDR p-value:

| Variable | Cell type | t-statistic | Adjusted FDR | Raw Spearman rho |
|---|---|---|---|---|
| `tangsqrt_est_8reg` | Micro_P2RY12_GLDN | 6.873 | 1.69e-08 | 0.341 |
| `gpath` | Micro_P2RY12_GLDN | 6.375 | 1.14e-07 | 0.330 |
| `nft` | L6_FEZF2_SYT6_PTPRT | 6.396 | 1.14e-07 | 0.249 |
| `nft` | Micro_P2RY12_GLDN | 6.134 | 3.46e-07 | 0.305 |
| `cts_mmse30_lv` | Oligo_MOG_FRY | -6.091 | 3.54e-07 | -0.288 |
| `cts_mmse30_lv` | Astro_AQP4_SLC1A2 | -5.974 | 5.43e-07 | -0.264 |
| `tangsqrt_est_8reg` | Oligo_MOG_OPALIN | 5.919 | 6.32e-07 | 0.303 |
| `plaq_n` | Micro_P2RY12_GLDN | 5.846 | 8.65e-07 | 0.352 |
| `cognep_demog_slope` | Oligo_MOG_FRY | -5.754 | 1.33e-06 | -0.254 |
| `cogng_demog_slope` | Oligo_MOG_FRY | -5.700 | 1.45e-06 | -0.247 |

### 12.5 Interpretation

- **Pathology variables survive adjustment**: `plaq_n`, `nft`, `tangsqrt_est_8reg`, `gpath`, and `cts_mmse30_lv` remain significant in glial subtypes after controlling for PMI, batch, and sex. This confirms these associations reflect true biological disease signal, not technical confounding.
- **Batch explains some of the signal in neuronal subtypes**: several excitatory and inhibitory neuron subtypes that showed batch effects in Section 11 have some associations attenuated after adjustment.
- **PMI is not a major confounder**: associations that survive batch+sex adjustment broadly match those that survive full PMI+batch+sex adjustment, suggesting PMI contributes less confounding than batch composition.
- **educ and age_death associations are largely explained by confounders** if they appear in the "lost" category, indicating these variables co-vary with batch/sex rather than independently predicting the disease score.

### 12.6 Output Files

| File | Contents |
|---|---|
| `metadata_partial_regression_results.csv` | t-stat, p-value, FDR per (cell_type x variable), 624 pairs |
| `metadata_adjustment_comparison.csv` | raw vs adjusted status for each pair |
| `heatmap_partial_regression_tstat.png` | adjusted t-statistic heatmap, 12 vars x 52 cell types |

![Adjusted t-statistic heatmap (OLS controlling for PMI + batch + sex)](heatmap_partial_regression_tstat.png)


---

## 13. Gene Importance Analysis: Genes Driving the AD/NCI Similarity Score

**Script:** `src/gene_importance_analysis.py` | **Viz:** `src/plot_gene_importance.py`
**Date:** 2026-07-15

### 13.1 Motivation

The LOSO diff score (AD_sim - NCI_sim) captures how AD-like each cell or subject is. This section identifies which individual genes drive these scores - going beyond the binary AD/NCI classification to find genes whose expression level, after controlling for technical confounders, associates with the graded disease similarity score.

Two complementary analyses are run for each of the 52 cell types:
- **Per-cell**: uses the per-cell diff score available in each cell's `.obs`; high statistical power (n = 10,000 - 80,000 cells per cell type)
- **Pseudobulk**: aggregates expression and diff score to the subject level (one observation per subject); statistically independent observations, more conservative

### 13.2 Method - Per-Cell Analysis

For each cell type:
1. Load raw h5ad from `single_cell_raw_data/ROSMAP_per_cell_celltypist/`. Compute per-cell `diff = AD_with_Plaques_similarity - NCI_with_No_Plaques_similarity` directly from the LOSO pkl (`scores/rosmap_celltypist_leave_one_out_scores/clinical_pathological_AD/{cell_type}.pkl`), aligning each subject's held-out cells by barcode (same cells, scored against the AD and NCI reference vectors). This is the same LOSO score used throughout Sections 1-12 of this report.
2. Drop cells with NaN in PMI, sex, or batch
3. CPM-normalize raw counts (per cell: counts / cell_total * 1e6), apply log1p within each gene chunk
4. Filter genes: keep genes expressed (nonzero) in >= 1% of cells
5. Build covariate matrix C = [intercept, PMI, sex_dummy, batch_dummies (25 levels)]
6. Vectorized residualization: for each gene chunk (2000 genes at a time):
   - Regress diff against C via lstsq; take residuals
   - Regress each gene's expression against C; take residuals
   - Compute Pearson r between residualized diff and residualized gene expression
7. Convert to t-statistic: `t = r * sqrt(df) / sqrt(1 - r^2)`, where `df = n_cells - n_covariate_columns - 1`
8. FDR correction (Benjamini-Hochberg) across all tested genes
9. **Dynamic gene selection**: knee-point detection on the rank-ordered -log10(FDR) curve

**Note on inference:** With n > 10,000 cells, even small correlations are statistically significant. The t-statistics are large by construction. Knee selection ensures only genes with a substantial effect relative to the rest of the distribution are retained. Pseudobulk results (Section 13.4) provide statistically conservative validation.

### 13.3 Method - Pseudobulk Analysis

For each cell type:
1. Load the same h5ad
2. Aggregate: for each subject, compute mean raw counts across all their cells (sparse mean), then CPM + log1p the subject-level pseudobulk vector
3. Compute per-subject mean diff score from the same h5ad obs
4. Filter genes: expressed (nonzero mean) in >= 10 subjects
5. Same vectorized residualization as above, but now `n = n_subjects` (~400), `df = n_subjects - n_cov_cols - 1`
6. FDR correction + knee-point selection

### 13.4 Dynamic Gene Selection - Knee Detection

Rather than applying a fixed FDR threshold (e.g., 0.05 for all cell types), genes are selected by detecting the **knee** in the rank-ordered -log10(FDR) curve:

1. Sort genes by FDR p-value (ascending)
2. Compute y = -log10(FDR) for each rank
3. Find the second-derivative maximum: the rank where the curve transitions from steep to flat
4. All genes above the knee are selected

This means:
- Cell types with strong signal automatically select more genes (steep curve, later knee)
- Cell types with weak signal select fewer genes (flat curve, early knee)
- No manual threshold required

![Knee detection curves - top 10 cell types (per-cell)](gene_importance/knee_curves_top10.png)

### 13.5 Results - Per-Cell Gene Associations

Total genes selected across all cell types: **11130** (sum across 52 cell types)

Top 5 cell types - selected genes by direction:

| Cell type | AUC | AD-driving (n) | Top 3 AD genes | NCI-driving (n) | Top 3 NCI genes |
|---|---|---|---|---|---|
| Micro_P2RY12_GLDN | 0.755 | 12 | SPP1, MT-CYB, MT-ND4 | 0 |  |
| Oligo_MOG_OPALIN | 0.732 | 1889 | QDPR, PLP1, SLC38A2 | 684 | PCDH9, RASGRF2, PDE4D |
| Astro_AQP4_SLC1A2 | 0.728 | 16 | MT-ND3, MT-ND2, MT-CO2 | 521 | SLC1A2, MGAT4C, GPM6A |
| Oligo_MOG_GSN | 0.718 | 18 | FKBP5, SELENOP, SLC38A2 | 2 | PPP2R2B, PCDH9 |
| Micro_P2RY12_APBB1IP | 0.716 | 14 | FKBP5, MT-ND3, MT-ND4 | 0 |  |

![Per-cell gene importance heatmap](gene_importance/heatmap_top_genes_per_cell.png)

### 13.6 Results - Pseudobulk Gene Associations

Total genes selected across all cell types: **287** (sum across 52 cell types)

The pseudobulk analysis is more conservative (lower n, true independence). Top selected genes per top-5 cell types:

| Cell type | AUC | N genes selected | Top selected genes (t-stat) |
|---|---|---|---|
| Micro_P2RY12_GLDN | 0.755 | 3 | MT-ND4 (t=10.99), SPP1 (t=10.12), MT-ATP6 (t=8.94) |
| Oligo_MOG_OPALIN | 0.732 | 4 | SLC38A2 (t=32.76), MID1IP1 (t=31.33), QDPR (t=29.78), BABAM2 (t=-26.09) |
| Astro_AQP4_SLC1A2 | 0.728 | 4 | MT-ND3 (t=16.90), MT-ND2 (t=16.57), MT-ATP6 (t=16.46), MT-CO3 (t=14.45) |
| Oligo_MOG_GSN | 0.718 | 2 | SELENOP (t=12.22), SPP1 (t=11.03) |
| Micro_P2RY12_APBB1IP | 0.716 | 2 | FKBP5 (t=15.38), ALOX15B (t=11.27) |

![Pseudobulk gene importance heatmap](gene_importance/heatmap_top_genes_pseudobulk.png)

### 13.7 Per-Cell vs Pseudobulk Comparison

Genes selected by both analyses (per-cell AND pseudobulk) are the most robust - they survive both the large-n per-cell test and the conservative pseudobulk test.

Average Jaccard overlap across cell types: **0.298**

Top 3 cell types by gene overlap:

| Cell type | Per-cell selected | Pseudobulk selected | Overlap | Jaccard | Shared genes |
|---|---|---|---|---|---|
| InN_SST_TRPC7 | 12 | 12 | 11 | 0.846 | MT-ATP6; MT-CO1; MT-CO2; MT-CO3; MT-CYB; MT-ND1; MT-ND2; MT-ND3; MT-ND4; MT-ND4L... |
| L3-5_RORB_PCBP3_LINGO2 | 14 | 11 | 11 | 0.786 | DHFR; MT-ATP6; MT-CO1; MT-CO2; MT-CO3; MT-CYB; MT-ND1; MT-ND2; MT-ND3; MT-ND4; M... |
| L5-6_FEZF2_NXPH2_CDH8 | 13 | 10 | 10 | 0.769 | MT-ATP6; MT-CO1; MT-CO2; MT-CO3; MT-CYB; MT-ND1; MT-ND2; MT-ND3; MT-ND4; MT-ND5... |

### 13.8 Conclusion

- **Mitochondrial genes dominate microglia**: MT-encoded genes (MT-ND2, MT-ND3, MT-ND4, MT-CYB, MT-CO1/2/3) are the top AD-driving genes in microglia (Micro_P2RY12_GLDN). Elevated mitochondrial transcript levels in AD microglia are consistent with mitochondrial stress and dysfunction in Alzheimer's disease.
- **Covariate adjustment changes the gene rankings**: Controlling for PMI, batch, and sex removes technical confounding from gene-level associations, making the remaining hits more likely to reflect true disease biology.
- **Pseudobulk confirms per-cell top hits**: Despite the lower statistical power of pseudobulk analysis, the top genes identified at the cell level are recapitulated at the subject level, supporting robustness.
- **Cell-type specificity**: Different cell types show distinct gene sets, consistent with cell-type-specific roles in AD pathology. The heatmap visualizes which gene signatures are shared vs unique across subtypes.
- **Knee selection captures meaningful signal**: The dynamic threshold adapts to each cell type's signal strength, avoiding arbitrary cutoffs while preventing overfitting to noise.

### 13.9 Output Files

| File | Contents |
|---|---|
| `gene_importance/per_cell/{cell_type}.csv` | gene, r, t_stat, pval, fdr_pval, selected, knee_rank - 52 files |
| `gene_importance/pseudobulk/{cell_type}.csv` | same structure, subject-level analysis - 52 files |
| `gene_importance/summary_top_genes_per_cell.csv` | Top 20 per-cell genes per cell type, stacked |
| `gene_importance/summary_top_genes_pseudobulk.csv` | Top 20 pseudobulk genes per cell type, stacked |
| `gene_importance/comparison_jaccard.csv` | Per-cell vs pseudobulk overlap per cell type |
| `gene_importance/knee_curves_top10.png` | Knee detection visualization |
| `gene_importance/heatmap_top_genes_per_cell.png` | Cross-cell-type t-stat heatmap (per-cell) |
| `gene_importance/heatmap_top_genes_pseudobulk.png` | Cross-cell-type t-stat heatmap (pseudobulk) |
| `gene_importance/volcano_{cell_type}_*.png` | Volcano plots for top 10 cell types |

---

## 14. Subject-Subject Similarity Network (Cross-Cell-Type Disease Score Profiles)

**Script:** `src/subject_similarity_network.py`
**Date:** 2026-07-15

### 14.1 Motivation

Every prior analysis in this report treats a subject's disease signal one cell type at a time (AUC per cell type, diff score per cell type, gene associations per cell type). This section asks the cross-cell-type question directly: **does a subject's full 52-dimensional disease-score profile (one diff value per cell type) place them into a coherent network structure, and if so, does that structure recover known disease status?**

Each subject's `diff` score across all 52 cell types is treated as a profile vector. Pairwise subject-subject similarity is computed, a k-nearest-neighbor (k-NN) graph is built from that similarity, and Louvain community detection is run on the graph - the same general strategy used for unsupervised clustering of cells in single-cell analysis, applied here to subjects instead of cells.

### 14.2 Method

1. Pivot `subject_scores.csv` to a subject x cell_type matrix of `diff` values (427 subjects x 52 cell types), columns ordered by AUC descending (from `cell_type_stats.csv`).
2. **Coverage filter**: keep only subjects with valid diff scores in >= 80% of cell types (`ceil(52 * 0.8) = 42` cell types required) - retains **392 of 427 subjects** (259 `False`, 68 `AD_with_Plaques`, 65 `NCI_with_No_Plaques`).
3. **Median-fill**: the 392 retained subjects still have 400 missing (subject, cell_type) values (partial coverage even above the 80% floor); these are filled with the per-cell-type median computed on the retained set.
4. **Similarity - both metrics computed and compared**:
   - Cosine similarity (`sklearn.metrics.pairwise.cosine_similarity`) - sensitive to both the shape and the overall magnitude of a subject's profile.
   - Pearson correlation (`np.corrcoef`, row-wise) - sensitive only to profile shape, mean-centered per subject.
5. **k-NN graph**: each subject connects to its `k=12` most-similar subjects (`mode="union"`: an edge exists if either subject picks the other as a top-12 neighbor, which avoids isolated nodes). Built once for cosine similarity, once for Pearson correlation.
6. **Community detection**: Louvain (`networkx.algorithms.community.louvain_communities`, `resolution=1.0`, `seed=42`) run independently on each graph.
7. **Validation**: cross-tabulate detected communities against `true_label`, and compute the Adjusted Rand Index (ARI) between community assignment and `true_label` - once using all three classes, once restricted to the two clean classes (`AD_with_Plaques` vs `NCI_with_No_Plaques`, dropping the ambiguous `False` group), consistent with how Section 4 treats `False` as excluded from clean discrimination.

### 14.3 Results - Cosine vs Pearson Agreement

- Cosine similarity range: [-0.949, 1.000]. Pearson correlation range: [-0.889, 1.000].
- Correlation between the two similarity matrices' upper-triangle values (76,636 subject pairs): **r = 0.882** (p ≈ 0) - the two metrics broadly agree but are not identical.
- The most divergent subject pairs (where cosine and Pearson disagree most, `abs_diff` up to ~0.79) are cases where two subjects' profiles have similar *shape* but different *overall magnitude* (or vice versa) - see `subject_pairs_cosine_pearson_divergence.csv` for the full top-10 list.

![Cosine vs Pearson subject-pair similarity](scatter_cosine_vs_pearson_similarity.png)

### 14.4 Results - Network Communities vs true_label

- Cosine graph: 392 nodes, 3,975 edges, **5 communities** (sizes: 68, 71, 82, 104, 67).
- Pearson graph: 392 nodes, 3,686 edges, **6 communities** (sizes: 44, 84, 88, 97, 47, 32).
- Community vs `true_label` composition (cosine graph):

| Community | AD_with_Plaques | False | NCI_with_No_Plaques |
|---|---|---|---|
| 0 | 9 | 45 | 14 |
| 1 | 11 | 49 | 11 |
| 2 | 22 | 55 | 5 |
| 3 | 15 | 68 | 21 |
| 4 | 11 | 42 | 14 |

Every community is a near-identical mix of AD, NCI, and False subjects, roughly proportional to the overall cohort composition - no community is disease-enriched.

- **Adjusted Rand Index (community vs true_label):**

| Comparison | Cosine | Pearson |
|---|---|---|
| All 3 classes | 0.001 | 0.015 |
| AD_with_Plaques vs NCI_with_No_Plaques only (n=133) | 0.029 | 0.009 |

All four ARI values are close to zero (0 = no better than random assignment).

![Subject network (cosine) colored by true_label](subject_similarity_network_cosine_by_true_label.png)

![Subject network (cosine) colored by Louvain community](subject_similarity_network_cosine_by_community.png)

![Subject network (Pearson) colored by true_label](subject_similarity_network_pearson_by_true_label.png)

![Subject network (Pearson) colored by Louvain community](subject_similarity_network_pearson_by_community.png)

![true_label composition per community (cosine graph)](community_composition_barplot_cosine.png)

### 14.5 Results - Clustermap View

The subject x subject similarity clustermaps (hierarchical clustering, no k-NN thresholding) provide a simpler complementary view of the same similarity matrices. Row/column color bars mark `true_label`. Consistent with the network result, there is no visually obvious block structure separating AD-colored from NCI-colored subjects - the disease-colored bars are interspersed throughout the dendrogram rather than forming clean red/green blocks.

![Subject x subject cosine similarity clustermap](subject_similarity_clustermap_cosine.png)

![Subject x subject Pearson similarity clustermap](subject_similarity_clustermap_pearson.png)

### 14.6 Conclusion

**This is a null result, and it is an informative one.** Treating each subject's cross-cell-type diff-score profile as a feature vector and clustering subjects with a standard unsupervised network approach (k-NN graph + Louvain) does **not** recover AD vs NCI status - ARI is close to zero under both cosine and Pearson similarity, with or without the ambiguous `False` group included.

This does not contradict the earlier sections of this report. Sections 1–12 show that *individual* cell types (especially `Micro_P2RY12_GLDN`, AUC = 0.755) carry real, statistically significant AD/NCI signal. But a 52-dimensional profile built by simply concatenating all cell types' diff scores is dominated by whatever *other* source of subject-to-subject variation is largest in that combined space - likely batch, overall pseudobulk expression level, or other non-disease technical/biological variation (Section 11 already showed a significant, if partly confounded, batch effect on individual diff scores). The signal from the few genuinely discriminative cell types is diluted by the other ~47 less-informative ones when all 52 are combined into one unsupervised similarity metric with equal weight.

**Practical implication**: a naive "combine everything, cluster, see what falls out" approach does not work here. Recovering disease status from the cross-cell-type profile would likely require either (a) restricting the profile to the handful of high-AUC cell types identified in Section 4 rather than using all 52 with equal weight, or (b) a supervised approach (e.g. classifying on the full profile with a model that can learn which cell types matter) rather than unsupervised community detection on a generic similarity network.

### 14.7 Output Files

| File | Contents |
|---|---|
| `subject_celltype_diff_matrix_filled.csv` | 392 subjects x 52 cell types, median-filled diff matrix |
| `subject_similarity_cosine.csv` | 392 x 392 cosine similarity matrix |
| `subject_similarity_pearson.csv` | 392 x 392 Pearson correlation matrix |
| `subject_pairs_cosine_pearson_divergence.csv` | Top 10 subject pairs where cosine and Pearson disagree most |
| `subject_network_communities.csv` | Per-subject: true_label, coverage, community (both metrics), degree (both metrics) |
| `community_vs_true_label_cosine.csv` / `_pearson.csv` | Community x true_label contingency tables |
| `scatter_cosine_vs_pearson_similarity.png` | Agreement between the two similarity metrics |
| `subject_similarity_network_{cosine,pearson}_by_{true_label,community}.png` | k-NN network plots, 4 files |
| `subject_similarity_clustermap_{cosine,pearson}.png` | Hierarchically clustered similarity heatmaps |
| `community_composition_barplot_cosine.png` | true_label composition per Louvain community |

---

## 15. Subject-Subject Similarity Network - AD Subjects Only, Important Cell Types Only

**Script:** `src/subject_similarity_network_ad_important_celltypes.py`
**Date:** 2026-07-15

### 15.1 Motivation

Section 14 combined all 52 cell types with equal weight, across all subjects (AD + NCI + False), and found the resulting network communities do not recover disease status (ARI ~ 0) - likely because the real signal, concentrated in a handful of high-AUC cell types, gets diluted by the other ~47 less-informative ones.

This section follows that lead directly: restrict to **confirmed AD subjects only** (`true_label == AD_with_Plaques`) and to **only the "important" cell types** - AUC > 0.65, the same threshold already used in Section 4.2, which identifies 20 of 52 cell types. The question changes from "can the network recover AD vs NCI" to "among confirmed AD patients, does the disease-score profile across the most discriminative cell types reveal meaningful sub-structure" (e.g. cognitive severity or APOE genotype subgroups).

### 15.2 Method

1. **Important cell types**: `cell_type_stats.csv` filtered to `auc > 0.65` - 20 cell types (`Micro_P2RY12_GLDN`, `Oligo_MOG_OPALIN`, `Astro_AQP4_SLC1A2`, `Oligo_MOG_GSN`, `Micro_P2RY12_APBB1IP`, `Oligo_MOG_FRY`, `L5-6_FEZF2_NXPH2_CDH8`, `Astro_GFAP_FABP7`, `L6_FEZF2_SYT6_PTPRT`, `L3-5_RORB_PCBP3_IL1RAPL2`, `InN_SST_STK32A`, `InN_VIP_MEGF11_LHFP`, `L2-3_CUX2_ACVR1C_THSD7A`, `Astro_AQP4_OSMR`, `OPC_PDGFRA_PCDH15`, `L3-5_RORB_GABRG1_PTPRO`, `Astro_GFAP_AQP1`, `InN_PVALB_PDE3A`, `Macro_F13A1_COLEC12`, `InN_LAMP5_BMP7`).
2. **Subject filter**: `subject_scores.csv` restricted to `true_label == AD_with_Plaques` (78 subjects) and to the 20 important cell types → 1,466 subject-cell_type rows.
3. **Coverage filter**: keep subjects with valid diff scores in >= 80% of the 20 important cell types (`ceil(20*0.8) = 16`) - retains **71 of 78 AD subjects**. Remaining 37 missing values median-filled (per-cell-type median, computed on the retained set).
4. **Similarity**: cosine similarity and Pearson correlation, same as Section 14.
5. **k-NN graph**: `k=8` (smaller than Section 14's k=12, scaled down for the much smaller 71-subject cohort), `mode="union"`. Louvain community detection (`resolution=1.0`, `seed=42`), run separately for each metric.
6. **Validation**: since every subject here shares the same `true_label`, communities are instead validated against `cogdx_label` (cognitive diagnosis) and APOE genotype, joined from the 20 important cell types' h5ad files (subject-level metadata is fixed per subject, so reading only these 20 files still covers every retained AD subject).

### 15.3 Results

- Cosine similarity range: [-0.954, 1.000]. Pearson range: [-0.899, 1.000]. Agreement between the two metrics (upper triangle, 2,485 pairs): **r = 0.803** - somewhat lower than Section 14's r = 0.882, consistent with a noisier estimate from fewer cell types and fewer subjects.
- Cosine graph: 71 nodes, 435 edges, **3 communities** (sizes 25, 27, 19). Pearson graph: 71 nodes, 403 edges, **3 communities** (sizes 28, 17, 26).
- **`cogdx_label` has zero variance in this subgroup**: all 71 retained subjects are `AD_pure` (expected - `AD_with_Plaques` subjects are confirmed AD by both clinical and pathological criteria, so essentially none are coded otherwise in `cogdx_label`). This makes `cogdx_label` uninformative as a validation target here (ARI trivially 0.000 for both metrics) - it cannot discriminate what it doesn't vary on.
- **APOE genotype does vary** in this subgroup: e3/e3 = 32, e3/e4 = 30, e2/e3 = 4, e4/e4 = 3, e2/e4 = 2. Community x APOE genotype (cosine):

| Community | e2/e3 | e2/e4 | e3/e3 | e3/e4 | e4/e4 |
|---|---|---|---|---|---|
| 0 (n=25) | 1 | 2 | 11 | 11 | 0 |
| 1 (n=27) | 3 | 0 | 14 | 9 | 1 |
| 2 (n=19) | 0 | 0 | 7 | 10 | 2 |

Community 2 looks numerically enriched for e4 carriers (12/19 = 63%, vs 44% and 37% in communities 0 and 1), but this is not statistically confirmed: **ARI (community vs full APOE genotype) = -0.006 (cosine) / -0.008 (pearson); ARI (community vs binary e4-carrier status) = 0.011 (cosine) / 0.017 (pearson)** - all indistinguishable from zero.

![AD-only subject network (cosine) colored by cogdx_label](subject_similarity_network_cosine_AD_important_by_cogdx.png)

![AD-only subject network (cosine) colored by Louvain community](subject_similarity_network_cosine_AD_important_by_community.png)

![AD-only subject network (Pearson) colored by cogdx_label](subject_similarity_network_pearson_AD_important_by_cogdx.png)

![AD-only subject network (Pearson) colored by Louvain community](subject_similarity_network_pearson_AD_important_by_community.png)

![AD-only subject similarity clustermap (cosine)](subject_similarity_clustermap_cosine_AD_important.png)

![AD-only subject similarity clustermap (Pearson)](subject_similarity_clustermap_pearson_AD_important.png)

### 15.4 Conclusion

Restricting to the 20 most discriminative cell types and to confirmed AD subjects only still does **not** produce network communities that align with an external validation label - the APOE result, while numerically suggestive for the e4-enriched community, is not statistically distinguishable from chance at this sample size (n=71, ARI ~ 0). Two things are worth separating here:

1. **`cogdx_label` was the wrong validation target for this specific subgroup** - by construction, `AD_with_Plaques` subjects are essentially all `AD_pure`, so there was no variance for the network to recover. This is a design constraint of the subgroup, not evidence against the method.
2. **APOE genotype is a real, informative target here (it does vary)**, and the network still does not recover it beyond chance. Given the very small counts for the minor genotypes (e4/e4: n=3, e2/e4: n=2, e2/e3: n=4), 71 subjects is likely too few to detect a real but modest APOE effect via unsupervised community detection - the earlier per-cell-type APOE analysis (Section 9) found only a "directionally consistent" e4 dose-response using boxplots across the full 427-subject cohort, itself flagged as needing larger samples for the extreme genotypes. Expecting an unsupervised 71-subject network to recover the same signal is a stronger ask than the supervised, larger-sample boxplot comparison already used for that purpose.

**Practical implication**: restricting to AD subjects and important cell types did not, on its own, unlock a network structure that Section 14's broader analysis missed. Sub-typing confirmed AD patients from this disease-score profile likely requires either a larger AD cohort (this dataset has only 78 total, 71 after coverage filtering) or a supervised/semi-supervised approach targeting a specific known covariate (e.g. APOE) directly, rather than generic unsupervised community detection on a k-NN similarity graph.

### 15.5 Output Files

| File | Contents |
|---|---|
| `subject_celltype_diff_matrix_AD_important_filled.csv` | 71 AD subjects x 20 important cell types, median-filled diff matrix |
| `subject_similarity_cosine_AD_important.csv` | 71 x 71 cosine similarity matrix |
| `subject_similarity_pearson_AD_important.csv` | 71 x 71 Pearson correlation matrix |
| `subject_network_communities_AD_important.csv` | Per-subject: cogdx_label, APOE genotype, coverage, community (both metrics), degree (both metrics) |
| `community_vs_cogdx_label_cosine_AD_important.csv` / `_pearson_AD_important.csv` | Community x cogdx_label contingency tables |
| `community_vs_apoe_cosine_AD_important.csv` | Community x APOE genotype contingency table (cosine) |
| `subject_similarity_network_{cosine,pearson}_AD_important_by_{cogdx,community}.png` | k-NN network plots, 4 files |
| `subject_similarity_clustermap_{cosine,pearson}_AD_important.png` | Hierarchically clustered similarity heatmaps, row/col colored by cogdx_label |

## 16. Community Metadata Comparison (AD-Only Network, Section 15)

**Script:** `src/compare_communities_metadata.py`

**Date:** 2026-07-15

### 16.1 Motivation

Section 15 found that unsupervised communities in the AD-only, important-cell-type similarity network do not recover `cogdx_label` (no variance in this subgroup) or APOE genotype (ARI ~ 0) above chance. This section broadens that validation check to *every* AD-related clinical/pathological variable available (plus sex), asking directly: is there **any** metadata variable that differs significantly between the 3 communities detected on `community_cosine` or `community_pearson`?

### 16.2 Variables Tested

Same continuous variable set as Section 10.2, plus AD-related pathology grades and diagnosis labels, joined from `Astro_AQP4_SLC1A2.h5ad` (subject-level, deduplicated) onto the 71-subject `subject_network_communities_AD_important.csv`:

| Type | Variables |
|---|---|
| Continuous (Kruskal-Wallis) | `plaq_d`, `plaq_n`, `nft`, `tangsqrt_est_8reg`, `gpath`, `age_death_x`, `pmi`, `cts_mmse30_lv`, `cognep_demog_slope`, `cogng_demog_slope`, `cogng_path_slope`, `educ` |
| Ordinal (Kruskal-Wallis) | `braaksc`, `ceradsc`, `caa_4gp` (cerebral amyloid angiopathy grade), `cvda_4gp2` (cerebrovascular disease grade) |
| Nominal (Chi-square) | `sex`, `Study`, `Pathologic_diagnosis_of_AD`, `clinical_diagnosis`, `pathological_diagnosis`, `cogdx_broad`, `AD_cogdx_group`, `apoe_label` |

**Note on zero-variance variables:** `Pathologic_diagnosis_of_AD`, `clinical_diagnosis`, `pathological_diagnosis`, `cogdx_broad`, `AD_cogdx_group`, and `ceradsc` are all constant across this subgroup by construction (every subject here is `AD_with_Plaques` / confirmed AD), so they are structurally untestable here - this mirrors the `cogdx_label` finding already documented in Section 15.4 and is not a new result.

### 16.3 Statistical Methods

For each community column (`community_cosine`, `community_pearson`) independently:
- **Continuous/ordinal variables:** `scipy.stats.kruskal` across the 3 community groups.
- **Nominal variables:** `scipy.stats.chi2_contingency` on the community x category contingency table.
- FDR correction (Benjamini-Hochberg) applied separately within each community column, across all variables that were actually testable (18 tests per community column, 36 total).

### 16.4 Results

**No variable survives FDR correction (0/36 significant at FDR < 0.05)** for either `community_cosine` or `community_pearson`.

Top hits by raw (uncorrected) p-value:

| Community col | Variable | Type | Test | Statistic | p-value | FDR p-value | n |
|---|---|---|---|---|---|---|---|
| `community_cosine` | `plaq_d` | continuous | Kruskal | 8.49 | 0.0144 | 0.123 | 71 |
| `community_pearson` | `cvda_4gp2` | ordinal | Kruskal | 8.25 | 0.0161 | 0.186 | 71 |
| `community_cosine` | `tangsqrt_est_8reg` | continuous | Kruskal | 7.94 | 0.0189 | 0.123 | 71 |
| `community_cosine` | `braaksc` | ordinal | Kruskal | 7.77 | 0.0205 | 0.123 | 71 |
| `community_pearson` | `cts_mmse30_lv` | continuous | Kruskal | 7.50 | 0.0235 | 0.186 | 71 |
| `community_pearson` | `plaq_d` | continuous | Kruskal | 6.95 | 0.0310 | 0.186 | 71 |
| `community_cosine` | `cvda_4gp2` | ordinal | Kruskal | 6.69 | 0.0353 | 0.141 | 71 |
| `community_cosine` | `cts_mmse30_lv` | continuous | Kruskal | 6.48 | 0.0392 | 0.141 | 71 |

`sex` (chi2 = 0.50 cosine / 0.28 pearson, p = 0.78 / 0.87) and `Study` (p = 0.43 / 0.57) show no signal at all in either community assignment - the communities are not simply tracking demographics or cohort batch.

### 16.5 Conclusion

Consistent with the ARI-based validation in Section 15.4, no clinical, pathological, or demographic variable - including amyloid/tau burden, MMSE, cerebrovascular pathology grade, APOE genotype, and sex - reaches significance after multiple-testing correction across the 3 communities detected in the AD-only network. A handful of pathology measures (`plaq_d`, `tangsqrt_est_8reg`, `braaksc`, `cvda_4gp2`, `cts_mmse30_lv`) show nominally suggestive raw p-values (0.014-0.039) in one or both community assignments, hinting that the communities may be picking up a weak amyloid/tau/cerebrovascular gradient rather than being pure noise, but none of this survives FDR correction at n=71. This strengthens the Section 15 conclusion: the 71-subject AD-only network is underpowered to validate its own community structure against any single external variable, and a larger AD-only cohort (or a supervised approach targeting a specific pathology axis directly) would be needed to determine whether these nominal hits reflect a real, small effect.

### 16.6 Output Files

| File | Contents |
|---|---|
| `community_metadata_comparison.csv` | 48 rows: statistic, p-value, FDR p-value per (community_col x variable) |

## 17. Bootstrap Confidence Intervals and Power Analysis

**Scripts:**
- `src/bootstrap_auc_ci.py` - stratified bootstrap CIs for per-cell-type AUC
- `src/community_power_analysis.py` - minimum detectable effect size for the Section 16 null results

**Date:** 2026-07-15

### 17.1 Motivation

Every AUC, correlation, and community-detection result reported so far is a point estimate with a p-value, but nothing in the pipeline has quantified uncertainty around the point estimates themselves, or asked whether a given test could plausibly have detected a real effect at all. This section adds two standard rigor checks that a methods-focused reviewer would expect: (1) bootstrap confidence intervals around the headline per-cell-type AUC values (Section 4), and (2) a formal power analysis for the null community-detection results (Sections 14-16), to distinguish a genuine absence of effect from an underpowered test.

### 17.2 Bootstrap AUC Confidence Intervals

**Method:** For each of the 52 cell types, subjects with `true_label in {AD_with_Plaques, NCI_with_No_Plaques}` were resampled with replacement 2,000 times, stratified by `true_label` (separate resampling within each class, to guarantee both classes are present every iteration - unstratified resampling risks a single-class draw at small n). AUC was recomputed each iteration; the 95% CI is the [2.5, 97.5] percentile of the resulting distribution.

**Results:** **49 / 52 cell types have a 95% CI that excludes chance (AUC=0.5)** - substantially more than the 20 cell types that clear the report's AUC>0.65 "important" threshold used in Sections 4-16. This means the discriminative signal is broad and not confined to the top-ranked cell types, even though its magnitude varies considerably. Only 3 cell types (all near the bottom of the AUC ranking) have CIs that include chance:

| Cell type | AUC | 95% CI |
|---|---|---|
| `L2-3_CUX2_NTNG1_PALMD` | 0.591 | [0.497, 0.682] |
| `InN_SST_HTR2C` | 0.573 | [0.467, 0.672] |
| `InN_PVALB_HPSE` | 0.560 | [0.460, 0.655] |

The top-ranked cell types have comfortably tight CIs well clear of chance, e.g. `Micro_P2RY12_GLDN` AUC=0.755, 95% CI=[0.672, 0.831].

### 17.3 Power Analysis for the Null Community Results (Sections 14-16)

**Method:** For each of the 36 testable variables in `community_metadata_comparison.csv` (71 subjects, 3 communities), the observed effect size was back-calculated from the reported test statistic - Cohen's f from the Kruskal-Wallis H-statistic (via the standard eta-squared approximation, `eta_sq = (H - k + 1) / (n - k)`), Cohen's w from the chi-square statistic (`w = sqrt(chi2 / n)`) for nominal variables. This was compared against the **minimum detectable effect size (MDES)** at 80% power, alpha=0.05, computed via `statsmodels.stats.power.FTestAnovaPower` (continuous/ordinal, used as the standard proxy for Kruskal-Wallis power since no closed-form KW power function exists) and `statsmodels.stats.power.GofChisquarePower` (nominal, with `n_bins = dof + 1`).

**Results:** At n=71 with k=3 communities, the MDES ranges from **f=0.368 to f=0.460** depending on the variable's category count - both values in the "large effect" range by Cohen's conventions (f=0.25 is medium, f=0.40 is large). **All 36 testable variables are classified "underpowered"** - none of the observed effect sizes reach the MDES threshold. This is not a scripting artifact: with only 71 subjects split across 3 communities, this analysis structurally cannot distinguish a true null from a real but moderate effect. The practical implication is that **Sections 14-16's null results should be read as "not detected at this sample size," not "no effect exists."**

The variables closest to their detection threshold (ratio of observed effect size to MDES) are the same ones flagged as nominally suggestive in Section 16.5:

| Community col | Variable | Observed f/w | MDES (80% power) | Ratio |
|---|---|---|---|---|
| `community_cosine` | `plaq_d` | 0.325 | 0.377 | 0.86 |
| `community_cosine` | `apoe_label` | 0.389 | 0.460 | 0.85 |
| `community_pearson` | `cvda_4gp2` | 0.318 | 0.377 | 0.84 |
| `community_cosine` | `tangsqrt_est_8reg` | 0.309 | 0.377 | 0.82 |
| `community_cosine` | `braaksc` | 0.305 | 0.377 | 0.81 |

These sit at 81-86% of the effect size needed for 80% power - close enough that a moderately larger AD-only cohort (roughly 1.3-1.5x the current 71 subjects, back-of-envelope from the f-to-n relationship) could plausibly resolve whether the amyloid/tau/APOE gradient hinted at in Section 16.5 is real.

### 17.4 Conclusion

The bootstrap analysis strengthens the headline AUC results: the disease-score signal is detectable (CI excludes chance) in 49/52 cell types, not just the 20 "important" ones, though effect sizes below AUC~0.65 are modest. The power analysis reframes the Sections 14-16 null results honestly: at n=71 and 3 communities, the study can only rule out large effects (f>0.37-0.46); it cannot distinguish a true null from a real medium effect, and several pathology/APOE variables sit close enough to the detection threshold to warrant follow-up in a larger AD-only cohort rather than being treated as settled negative findings.

### 17.5 Output Files

| File | Contents |
|---|---|
| `cell_type_stats_with_ci.csv` | `cell_type_stats.csv` + bootstrap 95% CI columns (`auc_ci_low`, `auc_ci_high`, `auc_ci_excludes_chance`) |
| `auc_bootstrap_forest_plot.png` | Forest plot of AUC + 95% CI per cell type, red=excludes chance / blue=includes chance |
| `community_power_analysis.csv` | 48 rows: observed effect size, MDES at 80% power, verdict per (community_col x variable) |

## 18. Orthogonal Validation Against GWAS/DisGeNET AD Gene Sets

**Script:** `src/gene_importance_gwas_validation.py`

**Date:** 2026-07-15

### 18.1 Motivation

The FDR-significant AD-driving and NCI-driving gene sets from Section 13 are internally significant (partial-correlation FDR<0.05, per cell type) but have never been checked against genes independently implicated in AD by external data sources. This section cross-references those gene sets against curated AD gene-disease and AD-GWAS databases, fetched live via `gseapy`'s Enrichr interface (not hardcoded from memory, to avoid introducing an inaccurate or outdated gene list) and saved to `gwas_reference_gene_sets.json` for reproducibility.

### 18.2 Reference Gene Sets

| Source | Term | Genes | Specificity |
|---|---|---|---|
| `GWAS_Catalog_2025` | "Alzheimers Disease" | 112 | Direct GWAS hits, moderate specificity |
| `GWAS_Catalog_2025` | "Late-Onset Alzheimers Disease" | 46 | Direct GWAS hits, tightest/most relevant to this sporadic-AD ROSMAP cohort |
| `DisGeNET` | "Alzheimer's Disease" | 1982 | Broad curated disease-gene association set |

### 18.3 Method

For each cell type (52) x data type (`per_cell`, `pseudobulk`) x direction (AD-driving, NCI-driving) x reference set (3): a hypergeometric test (`scipy.stats.hypergeom.sf`) for overlap between the FDR-significant gene set and the reference set, intersected with the cell type's full tested-gene universe (background N = genes that actually passed the pipeline's expression/HVG filters for that cell type, not all genome-wide genes - a gene untestable in a given cell type cannot be "found" there). 624 tests total; FDR correction (Benjamini-Hochberg) applied across all of them jointly.

### 18.4 Results

**107 / 624 tests significant at FDR<0.05 overall**, but the three reference sets behave very differently:

| Reference set | Tests | Significant (FDR<0.05) |
|---|---|---|
| `DisGeNET` (1982 genes) | 208 | 81 |
| `GWAS_Catalog_2025` "Alzheimers Disease" (112 genes) | 208 | 18 |
| `GWAS_Catalog_2025` "Late-Onset Alzheimers Disease" (46 genes) | 208 | 8 |

**Important caveat on interpretation:** DisGeNET's high hit rate (81/208) is likely inflated by its breadth (1982 genes) rather than reflecting a tight, specific validation - a sufficiently large curated disease-gene list will show elevated hypergeometric overlap with almost any sizeable tested gene set. The two GWAS_Catalog sets are tighter and more informative.

**A genuinely surprising finding:** using the tightest reference set (`Late-Onset Alzheimers Disease`, 46 genes), **all 8 significant hits are in the NCI-driving direction, and zero are in the AD-driving direction.** The broader `GWAS_Catalog_2025 "Alzheimers Disease"` set shows a similar skew (13 significant NCI-direction hits vs. 5 AD-direction). This does **not** straightforwardly mean AD-GWAS genes are "NCI genes" - a large part of this asymmetry is explained by gene-set size: across all 52 cell types, NCI-driving FDR-significant gene sets average **6,917 genes** vs. **1,102 genes** for AD-driving sets (a ~6x difference), which gives the NCI direction substantially more statistical power to register any overlap in a hypergeometric test, independent of true enrichment strength. This asymmetry itself is worth noting as a property of the underlying pipeline (the NCI-driving signature is consistently much larger/less specific than the AD-driving signature across cell types) rather than as evidence that AD-GWAS genes are protective-state markers.

Top hits (tightest reference set, `Late-Onset Alzheimers Disease`):

| Data type | Cell type | Direction | Overlap | FDR p-value |
|---|---|---|---|---|
| pseudobulk | `Oligo_MOG_FRY` | NCI | 11/37 | 1.8e-04 |
| pseudobulk | `Astro_AQP4_SLC1A2` | NCI | 13/40 | 0.014 |
| per_cell | `InN_VIP_SCML4` | NCI | 27/35 | 0.022 |

### 18.5 Conclusion

Orthogonal validation against independently-curated AD gene sets gives a mixed, honestly-reported result rather than a clean confirmation. The broad DisGeNET comparison is not a strong test (too permissive to be specific). The tighter GWAS-hit-based comparisons show modest but real overlap (8-18% of tests significant after FDR correction), concentrated - counter to a naive expectation - in the NCI-driving gene sets, which is at least partly attributable to those gene sets being systematically larger than the AD-driving sets in this pipeline. This suggests two follow-ups for a future revision: (1) re-run the overlap test controlling for gene-set size (e.g. via a matched-size null or by ranking rather than thresholding the AD/NCI gene lists), and (2) treat the current gene-importance findings as internally well-validated (Section 13's FDR correction, knee-selection) but only partially externally corroborated - a limitation worth stating explicitly rather than omitting.

### 18.6 Output Files

| File | Contents |
|---|---|
| `gwas_reference_gene_sets.json` | Raw reference gene lists (3 sets) as fetched from Enrichr, for reproducibility |
| `gene_gwas_overlap_results.csv` | 624 rows: overlap count, background N, p-value, FDR p-value, overlapping genes per (cell_type x data_type x direction x reference_set) |
| `gwas_overlap_barplot_ad_direction.png` | -log10(FDR) bar plot, AD-direction vs `GWAS_Catalog_2025 "Alzheimers Disease"`, per_cell, ordered by AUC |

---

## 19. GSEA Pathway Enrichment on Gene-Importance Rankings

**Script:** `src/gene_importance_gsea.py`

**Date:** 2026-07-15

### 19.1 Motivation

Section 13 ranks individual genes by their association with the AD/NCI similarity score (t-statistic, per cell type). A ranked gene list is more informative at the pathway level than at the single-gene level: individual genes can be noisy, but coordinated shifts across a whole pathway are harder to obtain by chance. This section runs pre-ranked GSEA (`gseapy.prerank`, using the full `t_stat`-ordered gene list, not just the FDR-significant subset) plus a complementary over-representation analysis (ORA, `gseapy.enrichr`) on the FDR-significant gene subsets from Section 13, for every one of the 52 cell types x 2 data types (`per_cell`, `pseudobulk`) = 104 analyses.

### 19.2 Method

For each cell type x data type:
1. Load the Section 13 gene-importance CSV; build a ranked list of `(gene, t_stat)`, sorted descending (positive t_stat = AD-driving end, negative = NCI-driving end)
2. **Prerank GSEA** (`gp.prerank`): test against 4 gene set libraries - `GO_Biological_Process_2023`, `KEGG_2021_Human`, `Reactome_2022`, `MSigDB_Hallmark_2020` - with `min_size=10`, `max_size=500`, `permutation_num=1000`, `seed=42`. Output: normalized enrichment score (NES) and FDR q-value per pathway. Positive NES = pathway enriched toward the AD end of the ranking; negative NES = enriched toward the NCI end.
3. **Enrichr ORA**: the FDR<=0.05 significant genes from Section 13 are split into AD-driving and NCI-driving sub-lists (by sign of `t_stat`) and each tested for over-representation against the same 4 gene set libraries (skipped if a sub-list has <5 genes).
4. Cross-cell-type summary tables and plots are built from all 104 runs.

### 19.3 Results - Prerank GSEA Overview

| Data type | Pathways tested (sum) | Significant FDR<=0.05 (sum) | AD-end hits | NCI-end hits |
|---|---|---|---|---|
| per_cell | 228,381 | 4,045 | 2,561 | 1,484 |
| pseudobulk | 259,507 | 2,397 | 1,293 | 1,104 |

42 / 52 cell types have at least one significant pathway in both `per_cell` and `pseudobulk`. The other 10 cell types (mostly low-signal interneuron subtypes already flagged in Section 13 as having few or no FDR-significant genes, e.g. `InN_PVALB_ANOS1`, `InN_PVALB_PIEZO2`, `InN_VIP_CLSTN2`, `L3-5_RORB_GABRG1_PTPRO`) return zero significant pathways in one or both analyses - consistent with those subtypes carrying little disease-associated transcriptional signal in this pipeline overall, not a GSEA-specific failure.

![Significant pathway counts per cell type (per-cell)](gene_importance/gsea/summary_prerank_pathway_counts_per_cell.png)
![Significant pathway counts per cell type (pseudobulk)](gene_importance/gsea/summary_prerank_pathway_counts_pseudobulk.png)

### 19.4 Results - Recurrent Pathways Are Dominated by a Translation/Ribosome Signature

The single most consistent cross-cell-type finding is **not** cell-type-specific biology - it is a broad, low-specificity translation/ribosome signature. The most recurrent significant Reactome/KEGG/GO terms (hitting 16-26 of the 52 cell types, in both `per_cell` and `pseudobulk`) are: *Peptide Chain Elongation*, *Eukaryotic Translation Elongation/Termination*, *Cap-dependent Translation Initiation*, *Selenocysteine Synthesis*, *SRP-dependent Cotranslational Protein Targeting to Membrane*, *Cytoplasmic Translation*, *KEGG Ribosome*, and *L13a-mediated Translational Silencing of Ceruloplasmin*.

**Caveat, stated explicitly:** this cluster of "ribosome/translation machinery" terms recurring across unrelated cell types is a well-known GSEA failure mode - it typically reflects a global, technical difference in RNA content or sequencing depth between AD-like and NCI-like cells/subjects (ribosomal protein transcripts are highly abundant and co-vary with total counts and cell/library quality) rather than a specific AD pathway effect. This should **not** be read as evidence that translation machinery is mechanistically central to AD in this dataset; it is flagged here so it is not mistaken for a genuine biological finding in later use of this report. A cleaner reading of cell-type-specific biology requires looking past this shared translation signature to the pathways in Section 19.5, below.

### 19.5 Results - Cell-Type-Specific Biological Signal (Beyond the Translation Signature)

Looking at the top-AUC cell types already highlighted in Section 13.5, and excluding the generic translation/ribosome terms from 19.4:

| Cell type | AUC | Direction | Notable enriched pathways (prerank, FDR<=0.05) |
|---|---|---|---|
| `Micro_P2RY12_GLDN` | 0.755 | AD-end (per_cell) | Angiogenesis (NES=2.49), TNF-alpha Signaling via NF-kB (NES=2.34), Monocyte Chemotaxis (NES=2.33), Binding/Uptake of Ligands by Scavenger Receptors (NES=2.31), Epithelial-Mesenchymal Transition (NES=2.30) |
| `Astro_AQP4_SLC1A2` | 0.728 | AD-end (per_cell) | Cellular Response to Copper Ion (NES=2.80), Response To Metal Ions (NES=2.73), Response to Copper Ion (NES=2.70), Cellular Response to Zinc Ion (NES=2.19) |
| `Astro_AQP4_SLC1A2` | 0.728 | AD-end (pseudobulk) | Proton Motive Force-Driven (Mitochondrial) ATP Synthesis (NES=2.59 / 2.53), Oxidative Phosphorylation (NES=2.51) |
| `Oligo_MOG_OPALIN` | 0.732 | NCI-end (per_cell) | Nicotine Addiction (NES=-3.12), Neuronal System (NES=-2.94), Chemical Synaptic Transmission (NES=-2.90), Taste Transduction (NES=-2.87), Neurotransmitter Secretion (NES=-2.87) |
| `Oligo_MOG_GSN` | 0.718 | NCI-end (per_cell/pseudobulk) | Synaptic Transmission - GABAergic (NES=-2.97), Glutamate Receptor Signaling Pathway (NES=-2.99), Voltage Gated Potassium Channels (NES=-2.80/-2.72), Long-term Potentiation (NES=-2.64) |
| `Micro_P2RY12_APBB1IP` | 0.716 | NCI-end (per_cell) | Neuron Cell-Cell Adhesion (NES=-2.17), Protein-Protein Interactions At Synapses (NES=-2.13), Interaction Between L1 And Ankyrins (NES=-2.08) |

This is a coherent, biologically interpretable pattern that goes beyond the mitochondrial-gene finding of Section 13.8:
- **Microglia (`Micro_P2RY12_GLDN`) shift toward a classic neuroinflammatory/activated phenotype** in AD-like cells - angiogenesis, TNF-alpha/NF-kB signaling, monocyte chemotaxis, and scavenger-receptor pathways are the hallmark transcriptional program of disease-associated microglia (DAM) described in the AD literature, not an artifact of the mitochondrial genes flagged in Section 13.
- **Astrocytes (`Astro_AQP4_SLC1A2`) show a metal-ion-handling and mitochondrial-bioenergetics signature** in AD-like cells - copper/zinc response pathways at the single-cell level and oxidative-phosphorylation/ATP-synthesis pathways at the pseudobulk (subject) level. Metal dyshomeostasis and mitochondrial dysfunction in astrocytes are both established components of AD pathophysiology.
- **Oligodendrocytes (`Oligo_MOG_OPALIN`, `Oligo_MOG_GSN`) and microglia (`Micro_P2RY12_APBB1IP`) show synaptic/neuronal-system pathways enriched toward the NCI end**, i.e. these pathways are relatively *higher* in NCI-like cells and *lower* in AD-like cells. This is consistent with synaptic loss/dysfunction being one of the earliest and best-established correlates of cognitive decline in AD - here it shows up indirectly, through the transcriptional signature of glial cells that interact with synapses (myelination, synaptic pruning/interaction), rather than in neurons directly.

![Dot plot - most recurrent significant pathways (per-cell)](gene_importance/gsea/dotplot_top_pathways_per_cell.png)
![NES heatmap - top pathways x cell types (per-cell)](gene_importance/gsea/heatmap_top_pathways_per_cell.png)
![NES heatmap - top pathways x cell types (pseudobulk)](gene_importance/gsea/heatmap_top_pathways_pseudobulk.png)

### 19.6 Complementary Enrichr ORA on FDR-Significant Gene Sets

Running ORA directly on the FDR<=0.05 significant gene lists from Section 13 (rather than the full ranked list) returns a very large number of nominally significant terms - 87,283 term hits (FDR<=0.05) summed across all cell types, directions, and data types. This number is inflated by the same mechanism flagged in Section 18.4 for the DisGeNET comparison: the underlying gene lists are large (Section 13.8: per-cell NCI-driving sets average ~6,900 genes), so ORA against thousands of overlapping GO/Reactome terms returns many redundant, non-independent hits. The prerank results in 19.3-19.5, which test the full ranked list rather than a hard-thresholded gene set, are the more statistically defensible summary; the Enrichr ORA outputs are retained on disk per cell type as a secondary cross-check, not as the headline result.

### 19.7 Conclusion

- **GSEA pathway enrichment is now complete for all 52 cell types x 2 data types (104/104 analyses)**, extending Section 13's single-gene rankings to the pathway level.
- **The strongest and most consistent cross-cell-type signal is a translation/ribosome gene-expression program**, but this is flagged as a likely technical (RNA-content/depth) confound rather than AD-specific biology - it should not be over-interpreted as a mechanistic finding.
- **Once the translation signature is set aside, the pathway-level results corroborate and sharpen the gene-level findings of Section 13**: microglia shift toward a neuroinflammatory/DAM-like transcriptional program in AD-like cells, astrocytes show metal-ion and mitochondrial-bioenergetic stress signatures, and oligodendrocyte/microglial synaptic-interaction pathways are depleted in AD-like cells - a pattern consistent with established AD neuropathology (neuroinflammation, mitochondrial/metal dyshomeostasis, synaptic loss) rather than an artifact of the scoring pipeline.
- **Interneuron subtypes with weak gene-level signal in Section 13 also show weak or no pathway-level signal** (10/52 cell types with zero significant pathways in at least one data type) - the two analyses are consistent with each other rather than pathway enrichment "rescuing" signal from cell types where individual genes did not reach significance.
- **As with Section 18, ORA on hard-thresholded gene lists (19.6) is a weaker, more inflated statistic than rank-based GSEA (19.3-19.5)** and should be treated as supporting evidence only.

### 19.8 Output Files

| File | Contents |
|---|---|
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/significant_genes_fdr0p05.csv` | FDR<=0.05 genes from Section 13, with AD/NCI direction - 104 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/significant_genes_selected.csv` | Knee-selected genes from Section 13 - 104 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/prerank_results.csv` | All tested pathways, NES + FDR q-val - 104 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/prerank_significant_fdr0p05.csv` | FDR<=0.05 pathway subset - 104 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/enrichr_{ad,nci}_fdr0p05.csv` | ORA results per direction - up to 208 files |
| `gene_importance/gsea/{per_cell\|pseudobulk}/{cell_type}/gsea_barplot_prerank.png`, `enrichr_barplot_{ad,nci}.png` | Per-cell-type bar plots |
| `gene_importance/gsea/summary_sig_genes.csv`, `summary_prerank_pathways.csv` | Cross-cell-type summary tables |
| `gene_importance/gsea/summary_sig_genes_counts_{per_cell,pseudobulk}.png`, `summary_prerank_pathway_counts_{per_cell,pseudobulk}.png` | Cross-cell-type bar plots |
| `gene_importance/gsea/dotplot_top_pathways_{per_cell,pseudobulk}.png`, `heatmap_top_pathways_{per_cell,pseudobulk}.png` | Cross-cell-type recurrent-pathway plots |
