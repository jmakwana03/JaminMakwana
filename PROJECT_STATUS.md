# Project status and next steps

*Last updated: 7 December 2026 · Presentations: **15 / 17 December 2026***

How to work with the repository is in [`GITHUB_GUIDE.md`](GITHUB_GUIDE.md). The detailed plan is in [`PROJECT_PLAN.md`](PROJECT_PLAN.md). This page shows **what our research questions are, where we are, and what is left**.

---

## 1. Our project in one minute

**Data:** TCGA breast cancer RNA-seq, 1,218 samples × 16,383 genes → after cleaning **821 primary tumours × 16,172 genes** with a PAM50 subtype label (LumA 421, LumB 192, Basal 141, Her2 67). The labels are TCGA's PAM50 subtype calls (Parker et al., 2009): a classifier that assigns a tumour to the nearest of five subtype profiles, using 50 genes.

**Main metric:** macro-F1 (classes are unbalanced; always predicting LumA gives 51 % accuracy but only 0.17 macro-F1).

### Research questions (updated 7 December)

| | Question | Hypothesis | Decided in |
|---|---|---|---|
| **RQ1 Predict** | Can supervised machine learning predict the PAM50 subtype of a breast tumour from its gene expression? | **H1:** the regularised logistic regression reaches macro-F1 **≥ 0.80** on the 165 held-out test tumours and is clearly better than chance (permutation test) | Stage 6 |
| **RQ2 Select** | Which genes do our classifiers need? Does **ANOVA-based feature selection** improve their predictive performance? | **H2:** for each model, ANOVA selection gives a higher macro-F1 than using all genes *(exact criterion still to be fixed, see section 4)* | Model notebooks (CV), optionally Stage 6 |
| ↳ *RQ2 add-on* | What happens **without** the 44 PAM50 genes, and with **only** them? How many PAM50 genes does ANOVA pick by itself? | none: **exploratory**, to show the circularity of the labels | Stage 5d (CV only) |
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
                                    → Stage 5  ✅ Random forest (improvements open, see section 3)
                                    → Stage 5b ⬜ kNN
                                    → Stage 5d ⬜ comparison of all models + RQ2 add-on → MODEL FREEZE
                                                         ↓
                                      Stage 6 ⬜ final test evaluation (once)
RQ3 ⬜ clustering (independent, can run in parallel)
```

| Stage | Notebook | Result | Status |
|---|---|---|---|
| 1 Cleaning | `Stage1_Data_Inspection_Cleaning` | 821 × 16,172; 211 all-zero genes removed; 3 impossible values (> 30) set to missing; Normal-like and non-primary samples removed | ✅ |
| 2 EDA | `BRCA_RNAseq_Stage2_EDA_Updated` | Distributions, missingness, marker genes, statistics | ✅ |
| 3 Split | `BRCA_RNAseq_Stage3_ML_Preprocessing_Confirmed` | Stratified 80/20, seed 42 → **656 train / 165 test**; saved in `notebooks/stage3_output/rq1_split_membership.csv` (on GitHub) | ✅ |
| 4 Logistic regression | `BRCA_RNAseq_Stage4_Logistic_Regression` | Chosen: C = 0.01, balanced, ANOVA top 1100 | ✅ |
| 4b SVM | `BRCA_RNAseq_Stage4b_SVM` | Chosen: **linear** kernel, C = 0.0001, balanced, all genes (PAM50 section removed 7 Dec, moved to Stage 5d) | ✅ |
| 5 Random forest | `BRCA_RNAseq_Stage5_Random_Forest_RQ1_RQ2` | Chosen: 300 trees, balanced, ANOVA top 2000 | ✅ (improvements open) |
| 5b kNN | – | – | ⬜ next |
| 5d Comparison + add-on | – | – | ⬜ after 5b |
| 6 Final test | – | – | ⬜ after the freeze |
| RQ3 Clustering | – | (pilot in the briefing: ARI 0.39) | ⬜ no notebook yet |

Helper: `src/project_utils.py` + `src/verify_setup.py` ✅ (shared loading, CV folds, colours; checked against Stages 1–4b).

### Results so far (5-fold CV on the 656 training tumours, **not** test results)

**RQ1: all models are far above the baseline**

| Model | Chosen configuration | CV macro-F1 |
|---|---|---|
| Majority baseline (always LumA) | – | 0.169 |
| Logistic regression | ANOVA top 1100 | **0.928** |
| Random forest | ANOVA top 2000 | 0.918 |
| Linear SVM | all genes | 0.900 |
| RBF SVM (not chosen) | all genes | 0.849 |
| kNN | – | to do |

**RQ2: does ANOVA selection help? It depends on the model**

| Model | All genes | Best with ANOVA | Difference |
|---|---|---|---|
| Logistic regression | 0.891 | 0.928 (k = 1100) | **+0.037** |
| Random forest | 0.900 | 0.918 (k = 2000) | **+0.018** |
| Linear SVM | 0.900 | 0.889 (k = 2000) | **−0.011** |
| kNN | – | – | to do |

**What we learned so far**
- All models predict the subtypes far better than chance.
- A **linear** boundary is enough for the SVM: the RBF kernel is worse in all 5 folds.
- ANOVA selection helps logistic regression and the random forest, but not the SVM (which regularises through its margin and uses many small signals). The method is the same for all models; whether to use it is decided per model by CV.
- The hardest distinction is **LumA vs. LumB** (78 % of the SVM's errors); Basal is almost perfect.

⚠️ These CV scores were used to choose settings, so they are slightly optimistic. **Which model is best is decided only in Stage 6.**

---

## 3. What's next

Details for each package are in [`PROJECT_PLAN.md`](PROJECT_PLAN.md).

| Package | Content | Priority |
|---|---|---|
| Stage 5 improvements | random forest: extend the k grid beyond 2000 (best k is at the edge), tune `max_features`, fold-by-fold comparison with vs. without ANOVA, OOB score (optional) | should |
| Stage 5b | kNN (lazy): scaling, ANOVA (same k grid as the others) and PCA, K plot | must |
| Stage 5c | Lasso logistic regression: how many genes are needed? | could |
| Stage 5d | All final models on identical folds: CV macro-F1, fit/predict times (eager vs. lazy), RQ2 summary, **PAM50 add-on** → **model freeze** | must |
| RQ3 | PCA, k-means, DBSCAN, silhouette, Davies-Bouldin, ARI, NMI, permutation test | must |
| Stage 6 | Final test: H1, permutation test, ROC/PR curves, McNemar + Bonferroni, RQ2 on the test set (if decided) | must |
| Stage 7 | Odds ratios, top genes, LumA vs. LumB, unlabelled tumours | should |
| Slides | main slides + backup slides | must |

---

## 4. Open decisions (group)

| # | Decision | Proposal |
|---|---|---|
| 1 | **Exact H2 criterion** (fix before Stage 6) | Per model, compare the best configuration with ANOVA and the best without **fold by fold** (same folds); "improves" = better on average **and** in at least 4 of 5 folds |
| 2 | **Same k grid for all models** (right now LR, SVM and RF tested different values) | all genes, 500, 1000, 2000, 3000, 5000; ideally re-tune the main setting (C, forest settings) at each k, as the RF notebook does |
| 3 | **RQ2 on the test set too?** | Only if every model saves **both** versions (with and without ANOVA) before Stage 6; otherwise report RQ2 from CV |
| 4 | **New model-freeze date** (was Mon 7 Dec; kNN and Stage 5d are not done yet) | e.g. Wed 9 Dec evening |
| 5 | **Inform the course team about the RQ2 change** | short email to the course address / TA |
