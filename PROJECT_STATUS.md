# Project status and next steps

*Last updated: 8 December 2026 · Presentations: **15 / 17 December 2026***

RQ2 and the PAM50 add-on explained: [`RQ2_OVERVIEW.md`](RQ2_OVERVIEW.md). How to work with the repository is in [`GITHUB_GUIDE.md`](GITHUB_GUIDE.md). The detailed plan is in [`PROJECT_PLAN.md`](PROJECT_PLAN.md). This page shows **what our research questions are, where we are, and what is left**.

---

## 1. Our project in one minute

**Data:** TCGA breast cancer RNA-seq, 1,218 samples × 16,383 genes → after cleaning **821 primary tumours × 16,172 genes** with a PAM50 subtype label (LumA 421, LumB 192, Basal 141, Her2 67). The labels are TCGA's PAM50 subtype calls (Parker et al., 2009): a classifier that assigns a tumour to the nearest of five subtype profiles, using 50 genes.

**Main metric:** macro-F1 (classes are unbalanced; always predicting LumA gives 51 % accuracy but only 0.17 macro-F1).

### Research questions (updated 7 December)

| | Question | Hypothesis | Decided in |
|---|---|---|---|
| **RQ1 Predict** | Can supervised machine learning predict the PAM50 subtype of a breast tumour from its gene expression? | **H1:** the regularised logistic regression reaches macro-F1 **≥ 0.80** on the 165 held-out test tumours and is clearly better than chance (permutation test) | Stage 6 |
| **RQ2 Select** | Which genes do our classifiers need? Does **ANOVA-based feature selection** improve their predictive performance? | **H2:** for each model, ANOVA selection gives a higher macro-F1 than using all genes | Model notebooks (CV) + Stage 6 (test, paired bootstrap) |
| ↳ *RQ2 add-on* | What happens **without** the 44 PAM50 genes, and with **only** them? How many PAM50 genes does ANOVA pick by itself? | none: **exploratory**, to show the circularity of the labels | separate add-on notebook (CV only) |
| **RQ3 Structure** | Do the subtypes appear as natural clusters when the labels are hidden? | **H3:** k-means clusters agree with the subtypes better than chance (**ARI > 0**, permutation test) | RQ3 notebook |

**Side aspect of RQ1 (descriptive):** eager learners (logistic regression, SVM, random forest) vs. a lazy learner (kNN): fit and prediction times.

### Why RQ2 changed

RQ2 used to be *"Is the information also present outside the 50 PAM50 genes?"*, tested by removing the 44 PAM50 genes in our data. We realised this experiment **cannot be interpreted clearly**: many genes are strongly correlated with the PAM50 genes, so after removing them a model can use the same signal from correlated genes. An unchanged score therefore does not show that the model found new biology. We also cannot check how exactly TCGA computed the labels from the data.

So RQ2 now asks whether a **data-driven** gene selection (ANOVA filter, week 6) helps. The PAM50 removal stays as an **add-on** that contrasts this with an **expert-defined** gene set (the published PAM50 list), and illustrates the circularity: the labels are computed from gene expression, so predicting them from gene expression is partly circular. This is also named as a limitation in the presentation.

---

## 2. Where we are

```
Stage 1 ✅ → Stage 2 ✅ → Stage 3 ✅ → Stage 4  ✅ Logistic regression
                                    → Stage 4b ✅ SVM
                                    → Stage 5  ✅ Random forest
                                    → Stage 6  ✅ final test of LR, RF, SVM (run 7 Dec) → LR/RF/SVM are now FROZEN
                                    → Stage 5b ✅ kNN (lazy learner; CV only, frozen 8 Dec) → Stage 6c ✅ one test evaluation of kNN
                                    → RQ2 add-on ✅ PAM50 notebook (CV; variants saved for an optional exploratory Stage 6 extra)
RQ3 ✅ clustering (all 821 tumours, unsupervised)
Stage 7 ✅ interpretation (marker genes, LumA vs. LumB, proliferation)
Stage 6b ✅ statistical tests on the test results (permutation, McNemar, ROC/PR)
```

| Stage | Notebook | Result | Status |
|---|---|---|---|
| 1 Cleaning | `Stage1_Data_Inspection_Cleaning` | 821 × 16,172; 211 all-zero genes removed; 3 impossible values (> 30) set to missing; Normal-like and non-primary samples removed | ✅ |
| 2 EDA | `BRCA_RNAseq_Stage2_EDA_Updated` | Distributions, missingness, marker genes, statistics | ✅ |
| 3 Split | `BRCA_RNAseq_Stage3_ML_Preprocessing_Confirmed` | Stratified 80/20, seed 42 → **656 train / 165 test**; saved in `notebooks/stage3_output/rq1_split_membership.csv` (on GitHub) | ✅ |
| 4 Logistic regression | `BRCA_RNAseq_Stage4_Logistic_Regression` | Chosen: C = 0.01, balanced, ANOVA top 1100 | ✅ |
| 4b SVM | `BRCA_RNAseq_Stage4b_SVM_No_PAM50` (official: saves both versions for Stage 6) | Chosen: **linear** kernel, C = 0.0001, balanced, all genes; ANOVA version k = 2000. The older `BRCA_RNAseq_Stage4b_SVM` (with the PAM50 section) is superseded | ✅ |
| 5 Random forest | `BRCA_RNAseq_Stage5_Random_Forest_RQ1_RQ2` | Chosen: 300 trees, balanced, ANOVA top 2000 | ✅ |
| 6 Final test | `BRCA_RNAseq_Stage6_Final_Compatible_RQ1_RQ2` | LR, RF, SVM, each with and without ANOVA, on the 165 test tumours; paired bootstrap for RQ2 | ✅ (7 Dec) |
| 5b kNN | `BRCA_RNAseq_Stage5b_kNN` | all genes: CV 0.716 (curse of dimensionality); chosen: **ANOVA top 500, Manhattan, uniform, K = 5, CV 0.884**; PCA 20: 0.814 (extra); oversampling did not help; kNN fits ~50–800× faster than the eager learners but predicts ~11× slower than it fits | ✅ (8 Dec, frozen before testing) |
| 6c kNN test | `BRCA_RNAseq_Stage6c_kNN_Test` | one test evaluation of the frozen kNN: macro-F1 **0.810** (25 errors), not significantly worse than LR/RF/SVM (McNemar p ≥ 0.053); ANOVA vs. all genes **+0.102, 95 % CI [+0.026, +0.187]** | ✅ (8 Dec) |
| RQ2 add-on (PAM50) | `BRCA_RNAseq_RQ2_AddOn_PAM50` | ANOVA picks 35 of 44 PAM50 genes; without PAM50: LR −0.003, SVM −0.001, RF −0.021; only PAM50 (44 genes): 0.93–0.94; strong redundancy (see `RQ2_OVERVIEW.md`); six variants saved for Stage 6 | ✅ (7 Dec) |
| RQ3 Clustering | `BRCA_RNAseq_RQ3_Clustering` | k-means (k = 4) vs. subtypes: ARI 0.391, permutation p = 0.001 → H3 supported; pure Basal cluster; LumA/LumB mixed | ✅ (8 Dec) |
| 7 Interpretation | `BRCA_RNAseq_Stage7_Interpretation` | marker genes as expected; LumA vs. LumB = proliferation gradient (score AUC 0.92), misclassified tumours lie in the overlap; unlabelled tumours predicted (exploratory) | ✅ (8 Dec) |
| 6b Statistical tests | `BRCA_RNAseq_Stage6b_Statistical_Tests` | reproduces Stage 6 exactly; H1 permutation p = 0.005; McNemar: no significant differences between models or with/without ANOVA; ROC/PR per subtype | ✅ (8 Dec) |

Helper: `src/project_utils.py` + `src/verify_setup.py` ✅ (shared loading, CV folds, colours; checked against Stages 1–4b).

### Final test results (Stage 6, 165 held-out tumours)

**RQ1** (configurations chosen by CV beforehand):

| Model | Test macro-F1 | Test accuracy | Errors |
|---|---|---|---|
| **Logistic regression** (ANOVA top 1100) | **0.906** | 90.9 % | 15 of 165 |
| Random forest (ANOVA top 2000) | 0.871 | 89.1 % | 18 |
| Linear SVM (all genes) | 0.866 | 88.5 % | 19 |
| kNN (ANOVA top 500), added later, Stage 6c | 0.810 | 84.8 % | 25 |

H1 (LR ≥ 0.80): **0.906 ≥ 0.80** and far above chance (**permutation test p = 0.005**; with shuffled labels at most 0.36) → **H1 supported**. Basal was classified perfectly by all models; LumB and Her2 are the hard classes. **McNemar** (Bonferroni α = 0.017): no pair of models differs significantly (all p ≥ 0.34), so there is no clear winner. ROC-AUC per subtype 0.94–1.00; Her2 average precision 0.948 vs. chance 0.079 (Stage 6b).

**kNN (lazy learner, Stage 5b/6c):** the weakest model on the test set (0.810). It misses Her2 (7 of 13 found; LR: 13 of 13) and calls 13 of 39 LumB tumours LumA. McNemar vs. LR p = 0.053, vs. RF 0.14, vs. SVM 0.26: not significant at the Bonferroni level. kNN was added after the other models had been tested; its settings were frozen and pushed (branch `stage5b-knn`, commit "Stage 5b …") before its single test evaluation.

**RQ2** (with − without ANOVA, test set):

| Model | Without ANOVA | With ANOVA | Difference | 95 % bootstrap interval |
|---|---|---|---|---|
| Logistic regression | 0.915 | 0.906 | −0.010 | −0.061 to +0.036 |
| Random forest | 0.853 | 0.871 | +0.018 | −0.013 to +0.055 |
| SVM | 0.866 | 0.873 | +0.007 | −0.028 to +0.048 |
| kNN (Stage 6c) | 0.708 | 0.810 | **+0.102** | **+0.026 to +0.187** |

For LR, RF and SVM all intervals include 0, and McNemar finds no significant change in errors (all p = 1.00): **ANOVA selection did not reliably improve these three models**, and for LR and SVM the direction differs from CV. **For kNN it did** (interval excludes 0; better in all 5 CV folds; McNemar on the error counts 14 vs. 6, p = 0.12). Interpretation: LR (L2 penalty), RF (random feature subsets) and SVM (margin) can down-weight irrelevant genes themselves; kNN weights every gene equally in the distance, so it needs the filter. **H2 is supported only for kNN.** Full explanation for the team: [`RQ2_OVERVIEW.md`](RQ2_OVERVIEW.md).

### RQ3 result (all 821 tumours, labels used only after clustering)

| | Result |
|---|---|
| Setup | variance top 2,000 genes (no labels) → standardise → PCA (20 PCs, 48.6 % variance) → k-means |
| k = 4 vs. subtypes | **ARI 0.391**, NMI 0.526, purity 0.733 (pilot: 0.39) |
| H3 (ARI > 0) | **supported**: permutation test p = 0.001 (shuffled ARI never above 0.015) |
| What separates | **Basal**: a pure cluster (138 of 138); **Her2**: 66 of 67 in one cluster, mixed with LumB; **LumA/LumB**: blend into each other |
| Which k do the data prefer? | k = 2 (silhouette 0.30): Basal vs. the rest |
| Robustness | random starts: ARI between runs ≥ 0.997; other gene/PC numbers: ARI 0.39–0.44 |
| DBSCAN | at the k-distance knee only one cluster; with a smaller ε: luminal vs. Basal + 22 % noise (Her2 mostly noise) |

Same picture as RQ1: Basal is clearly distinct, LumA vs. LumB is the hard boundary.

### Stage 7: what the results mean (training tumours)

| | Result |
|---|---|
| Marker genes | all behave as expected: ESR1/PGR/FOXA1 high in luminal, ERBB2/GRB7 high in Her2, basal keratins and FOXC1 high in Basal, proliferation genes low in LumA |
| Logistic regression genes | Her2 driven by the chromosome-17 HER2 amplicon (GRB7, ERBB2, STARD3, PGAP3); otherwise weight spread over many correlated genes, so single coefficients are unreliable (multicollinearity) |
| LumA vs. LumB | 3,275 genes differ (Bonferroni); LumB higher in proliferation genes (MYBL2, BIRC5, UBE2C, …); a proliferation score separates them with AUC 0.92 but overlaps → continuum |
| Misclassified LumA/LumB | lie in the overlap of the proliferation score |
| Unlabelled tumours (exploratory) | predicted LumA 62 %, LumB 11 %, Basal 21 %, Her2 6 % |

**One story across RQ1, RQ3 and Stage 7:** Basal differs in many strong signals and is easy to separate; LumA and LumB share the hormone-receptor programme and differ mainly in one gradual signal, proliferation.

### Cross-validation results (656 training tumours, used to choose the settings)

**RQ1: all models are far above the baseline**

| Model | Chosen configuration | CV macro-F1 |
|---|---|---|
| Majority baseline (always LumA) | – | 0.169 |
| Logistic regression | ANOVA top 1100 | **0.928** |
| Random forest | ANOVA top 2000 | 0.918 |
| Linear SVM | all genes | 0.900 |
| RBF SVM (not chosen) | all genes | 0.849 |
| kNN (Stage 5b) | ANOVA top 500, Manhattan, K = 5 | 0.884 |

**RQ2: does ANOVA selection help? It depends on the model**

| Model | All genes | Best with ANOVA | Difference |
|---|---|---|---|
| Logistic regression | 0.891 | 0.928 (k = 1100) | **+0.037** |
| Random forest | 0.900 | 0.918 (k = 2000) | **+0.018** |
| Linear SVM | 0.900 | 0.889 (k = 2000) | **−0.011** |
| kNN | 0.716 | 0.884 (k = 500) | **+0.168** |

**What we learned so far**
- All models predict the subtypes far better than chance.
- A **linear** boundary is enough for the SVM: the RBF kernel is worse in all 5 folds.
- ANOVA selection helps logistic regression and the random forest, but not the SVM (which regularises through its margin and uses many small signals). The method is the same for all models; whether to use it is decided per model by CV.
- kNN shows the curse of dimensionality: 0.716 with all genes, 0.884 with 500 ANOVA genes; PCA (unsupervised) helps less (≤ 0.814).
- The hardest distinction is **LumA vs. LumB** (78 % of the SVM's errors); Basal is almost perfect.

⚠️ These CV scores were used to choose settings, so they are optimistic; compare them with the test results above.

---

## 3. What's next

| Package | Content | Priority |
|---|---|---|
| Slides | figures ready in `results/figures/` (svm, pam50_addon, rq3, stage6b, stage7, knn); outline in `PROJECT_PLAN.md` | must |
| RQ2 add-on in Stage 6 (optional) | load the six saved variants (`rq2_pam50_addon_output/`) and report their test scores as **exploratory** | could |

⚠️ **No more tuning of LR, RF or SVM.** Their test results are known now; any change would be influenced by the test set. The random-forest improvements suggested earlier (larger k grid, `max_features`) are therefore dropped and can be named as a limitation.

---

## 4. Open decisions (group)

| # | Decision | Notes |
|---|---|---|
| 1 | ~~kNN: still include?~~ **Done (8 Dec):** included. Tuned with CV only (Stage 5b), frozen and pushed, then evaluated once (Stage 6c). On the slides, say that it was added after the other models' test results. | |
| 2 | **Which SVM notebook stays?** | `..._SVM_No_PAM50` feeds Stage 6 → keep it; delete the older `BRCA_RNAseq_Stage4b_SVM.ipynb` to avoid two versions |
| 3 | **Inform the course team about the RQ2 change** | short email to the course address / TA |
| 4 | **Uploads directly to `main`** | works, but branches + pull requests (see `GITHUB_GUIDE.md`) avoid overwriting each other |
