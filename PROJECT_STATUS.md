# Project status and next steps

*Last updated: 4 December 2026 · Presentations: **15 / 17 December 2026***

How to work with the repository is in [`GITHUB_GUIDE.md`](GITHUB_GUIDE.md). This page shows **where we are** and **what is left**.

---

## 1. Our project in one minute

**Data:** TCGA breast cancer RNA-seq, 1,218 samples × 16,383 genes → after cleaning **821 primary tumours × 16,172 genes** with a PAM50 label (LumA 421, LumB 192, Basal 141, Her2 67).

| | Question | Hypothesis (fixed before the final test) |
|---|---|---|
| **RQ1** Predict | Can ML predict the PAM50 subtype from gene expression? | **H1:** regularised logistic regression reaches macro-F1 **≥ 0.80** on the held-out test set, clearly above chance (permutation test) |
| **RQ2** Remove | Is the information also outside the 50 PAM50 genes? | **H2:** without the PAM50 genes, macro-F1 drops by **at most 0.05** (bootstrap 95 % CI of the difference above −0.05) |
| **RQ3** Structure | Do the subtypes appear as clusters when labels are hidden? | **H3:** k-means clusters agree with the subtypes better than chance (**ARI > 0**, permutation test) |

**Main metric:** macro-F1 (classes are unbalanced; always predicting LumA gives 51 % accuracy but only 0.17 macro-F1).

---

## 2. Where we are

```
Stage 1 ✅ → Stage 2 ✅ → Stage 3 ✅ → Stage 4 ✅ LogReg
                                    → Stage 4b ✅ SVM
                                    → Stage 5  ⬜ Random forest
                                    → Stage 5b ⬜ kNN
                                                 ↓ (all models frozen)
                                     Stage 6 ⬜ final test evaluation (once)
RQ3 ⬜ clustering (independent of the stages above, can run in parallel)
```

| Stage | Notebook | Result | Status |
|---|---|---|---|
| 1 Cleaning | `Stage1_Data_Inspection_Cleaning` | 821 × 16,172; 211 all-zero genes removed; 3 impossible values (> 30) set to missing; Normal-like and non-primary samples removed | ✅ |
| 2 EDA | `BRCA_RNAseq_Stage2_EDA_Updated` | Distributions, missingness, marker genes, statistics | ✅ |
| 3 Split | `BRCA_RNAseq_Stage3_ML_Preprocessing_Confirmed` | Stratified 80/20, seed 42 → **656 train / 165 test**; saved in `notebooks/stage3_output/rq1_split_membership.csv` (on GitHub) | ✅ |
| 4 Logistic regression | `BRCA_RNAseq_Stage4_Logistic_Regression` | Chosen: C = 0.01, balanced, top-1100 ANOVA genes | ✅ |
| 4b SVM | `BRCA_RNAseq_Stage4b_SVM` | Chosen: **linear** kernel, C = 0.0001, balanced, all genes | ✅ |
| 5 Random forest | – | – | ⬜ next |
| 5b kNN | – | – | ⬜ next |
| 6 Final test | – | – | ⬜ after 5 and 5b |
| RQ3 Clustering | – | (pilot in the briefing: ARI 0.39) | ⬜ no notebook yet |

### Results so far (5-fold CV on the 656 training tumours, **not** test results)

| Model | Genes | CV macro-F1 |
|---|---|---|
| Majority baseline | – | 0.169 |
| Logistic regression | all | 0.891 |
| Logistic regression | **top 1100 (ANOVA)** | **0.928** ← chosen |
| Linear SVM | **all** | **0.900** ← chosen |
| Linear SVM | top 2000 (ANOVA) | 0.889 |
| RBF SVM | all | 0.849 |
| Linear SVM, **without PAM50 genes** (RQ2 check) | all − 44 | 0.899 |

**What we learned so far**
- Both linear models are far above the baseline.
- A **linear** boundary is enough: the RBF SVM is worse in all 5 folds.
- Feature selection is **model-specific**: it helps logistic regression and hurts the SVM. Every model must test it itself.
- Removing the PAM50 genes costs almost nothing in CV (0.900 → 0.899), which supports H2 (final test in Stage 6).
- The main difficulty is **LumA vs. LumB** (78 % of the SVM's errors). Basal is almost perfect.

⚠️ These CV scores were used to choose settings, so they are slightly optimistic. **Which model is best is decided only in Stage 6.**

---

## 3. What's next

The detailed plan, with every notebook, figure, statistical test, the slide outline and the timeline, is in **[`PROJECT_PLAN.md`](PROJECT_PLAN.md)**. In short:

| Package | Content | Priority |
|---|---|---|
| WP0 | Shared helper module `src/project_utils.py` (same loading, CV, colours for everyone) | ✅ done, checked against Stages 1–4b (`python src/verify_setup.py --full`) |
| Stage 5 | Decision tree + random forest (eager), OOB error, feature importances | must |
| Stage 5b | kNN (lazy), dimensionality reduction, K plot | must |
| Stage 5c | Lasso logistic regression: how many genes are needed? | should |
| Stage 5d | CV comparison of all models incl. fit/predict times → **model freeze (Mon 7 Dec)** | must |
| RQ3 | PCA, k-means, DBSCAN, silhouette, Davies-Bouldin, ARI, NMI, permutation test | must |
| Stage 6 | Final test: H1, permutation test, ROC/PR curves, McNemar + Bonferroni, bootstrap CI for H2 | must |
| Stage 7 | Odds ratios, top genes, LumA vs. LumB, unlabelled tumours | should |
| Slides | 17 main slides + backup slides | must |

The checklist every new model notebook must pass is also in the plan.
