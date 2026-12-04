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

### Stage 5 – Random forest (eager learner, ensemble)

**Why:** non-linear tree model. Tests whether interactions between genes add anything beyond the linear models. Also gives feature importances for interpretation.

**Do:**
- Copy the structure of `BRCA_RNAseq_Stage4b_SVM.ipynb`: load the split file, same `CV = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)`, `scoring='f1_macro'`, only `X_train`.
- Pipeline: imputer → variance filter → (optional `SelectKBest`) → `RandomForestClassifier`. **No scaling needed** for trees (but harmless).
- Tune e.g. `n_estimators` (300–500), `max_depth` (None, 10, 20), `max_features` ('sqrt', 0.05), `min_samples_leaf` (1, 3), `class_weight` (None, 'balanced', 'balanced_subsample').
- Then, with the best settings fixed, compare all genes vs. top 500 / 1000 / 2000 (ANOVA) inside the pipeline.
- RQ2 check in CV: same model without the PAM50 genes.
- Save to `stage5_output/`: fitted pipeline (`.joblib`), feature importances, protocol `.json`.
- `random_state=42` everywhere.

### Stage 5b – k-nearest neighbours (lazy learner)

**Why:** we want to contrast **eager** and **lazy** learning (Week 6/7):

| | Eager learner (LogReg, SVM, RF) | Lazy learner (kNN) |
|---|---|---|
| Training | builds a model (coefficients, hyperplane, trees) | only **stores** the training data |
| Prediction | applies the model → fast | compares each new tumour with **all** stored tumours → slower |
| Model | compact | the data *is* the model |

**Do:**
- Same structure, split, CV and metric as above.
- Pipeline: imputer → variance filter → **scaler (mandatory: kNN is distance-based)** → dimensionality reduction → `KNeighborsClassifier`.
- **Curse of dimensionality (Week 6):** in 16,155 dimensions all distances become similar, so kNN on all genes will probably be poor. Compare inside the pipeline: all genes vs. `SelectKBest` (500 / 1000 / 2000) vs. `PCA` (e.g. 20 / 50 / 100 components).
- Tune `n_neighbors` (e.g. 3, 5, 7, 11, 15, 21), `weights` ('uniform', 'distance'), `metric` ('euclidean', 'manhattan').
- kNN has **no `class_weight`**, so Her2 (8 %) may suffer. Check per-class F1 and mention it.
- RQ2 check in CV, save to `stage5b_output/`.

**Show the eager/lazy difference with numbers:** `cross_validate(...)` returns `fit_time` and `score_time` per fold. Put them in one table for all four models:

| Model | Mean fit time | Mean predict time | CV macro-F1 |
|---|---|---|---|
| LogReg | … | … | … |
| Linear SVM | … | … | … |
| Random forest | … | … | … |
| kNN | ≈ 0 (just stores) | … | … |

Expectation: kNN has almost no fit time but the longest predict time. That's a nice slide.

### Stage 6 – Final evaluation on the test set (only when Stages 4–5b are frozen)

- Load each saved pipeline and predict the **165 test tumours, once**.
- Per model: macro-F1, accuracy, per-class F1, confusion matrix.
- **H1:** is logistic regression ≥ 0.80? **Permutation test** (shuffle labels, retrain, e.g. 100–1000 times) for "better than chance".
- **Model comparison:** McNemar test on paired predictions (e.g. LogReg vs. SVM vs. RF vs. kNN).
- **H2:** bootstrap 95 % CI of macro-F1(without PAM50) − macro-F1(with PAM50); supported if the whole interval is above −0.05.
- Optional: classify the 253 unlabelled primary tumours and check whether the predicted subtype mix is plausible.

### RQ3 – Clustering (can start now, in parallel)

- Use all 821 labelled tumours, labels hidden; standardise → PCA → k-means (k = 4); justify k with elbow/silhouette.
- Also DBSCAN (Week 11) as a comparison.
- Compare clusters with the subtypes: **ARI**, cluster × subtype table; permutation test for ARI > 0.
- Pilot result to compare with: ARI 0.39 (Basal forms its own cluster; LumA splits; Her2 mixes with LumB).

### Interpretation and slides

- Top genes (LogReg coefficients, RF importances): do ESR1, ERBB2, MKI67 & co. appear? Which genes separate LumA from LumB?
- Limitations: one cohort; labels come from a gene formula (circularity → RQ2); small Her2 class; CV scores optimistic.
- Slide structure: question & data → cleaning & split → models (CV) → eager vs. lazy → final test (H1) → RQ2 → RQ3 → limitations → conclusion.

---

## 4. Checklist for every new model notebook

- [ ] Loads `notebooks/stage3_output/rq1_split_membership.csv`, never calls `train_test_split`
- [ ] Uses only `X_train` / `y_train` (656 tumours)
- [ ] `CV = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)`
- [ ] All preprocessing (imputation, scaling, selection, PCA) **inside** the `Pipeline`
- [ ] `scoring='f1_macro'`; also report per-class F1
- [ ] Majority baseline shown for comparison
- [ ] RQ2 check: same configuration without the PAM50 genes
- [ ] Final fit on all 656, saved as `.joblib` in `stage<N>_output/`, plus a protocol `.json`
- [ ] **No test-set predictions** (that's Stage 6)
- [ ] Run All before committing; work on your own branch; merge via pull request

---

## 5. Timeline and who does what

| Dates | Task | Who |
|---|---|---|
| Fri 4 – Sun 6 Dec | Stage 5 random forest | … |
| Fri 4 – Sun 6 Dec | Stage 5b kNN | … |
| Fri 4 – Mon 7 Dec | RQ3 clustering | … |
| **Mon 7 Dec, evening** | **Model freeze:** no more tuning after this | everyone |
| Tue 8 – Wed 9 Dec | Stage 6 final test, statistics, top genes | … |
| Thu 10 – Sat 12 Dec | Slides | everyone |
| Sun 13 – Mon 14 Dec | Rehearsal, final fixes, README | everyone |
| **Tue 15 / Thu 17 Dec** | **Presentation** | everyone |

*Fill in the names in the "Who" column (edit this file on GitHub with the pencil icon, or in a branch).*
