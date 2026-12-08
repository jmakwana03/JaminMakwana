# Full project plan (until the presentation)

*Created 4 December 2026, updated 7 December (new RQ2) · Presentations: **15 / 17 December 2026***

> **8 Dec, evening:** Stage 5b kNN done (CV only, frozen) and evaluated once on the test set in Stage 6c (results in `PROJECT_STATUS.md`).
>
> **8 Dec:** RQ2 add-on (PAM50), RQ3 clustering and Stage 7 interpretation done (results in `PROJECT_STATUS.md`). Stage 6b (permutation test, McNemar, ROC/PR) done too. Remaining: slides and rehearsal.
>
> **7 Dec, later:** Stage 6 has been run (test results in `PROJECT_STATUS.md`). LR, RF and SVM are frozen; the sections below for those models are history. Still open: Stage 6 additions (permutation test, McNemar), the PAM50 add-on (CV only), kNN (group decision), RQ3, Stage 7, slides.
>
> **7 Dec update:** RQ2 is now *"Does ANOVA-based feature selection improve the classifiers?"* The PAM50 removal is an exploratory **add-on** of RQ2, run centrally in Stage 5d (not in every model notebook). Reasons and open decisions: [`PROJECT_STATUS.md`](PROJECT_STATUS.md).

This is the detailed plan for everything that is still to do: every notebook with its content, figures and the questions it must answer, then the slides. Current results are in [`PROJECT_STATUS.md`](PROJECT_STATUS.md); how to use Git is in [`GITHUB_GUIDE.md`](GITHUB_GUIDE.md).

**Goal:** a project that covers the whole course (Weeks 2–11) with a clean, leakage-free workflow and every result linked to a lecture.

---

## 0. Overview

```
 DONE                         TO DO (models, tuned on 656 training tumours, CV only)
 Stage 1  cleaning            Stage 5   decision tree + random forest   (eager)
 Stage 2  EDA                 Stage 5b  kNN                             (lazy)
 Stage 3  split               Stage 5c  lasso (L1) logistic regression  (embedded selection)
 Stage 4  logistic regression Stage 5d  CV comparison of all models  ──►  MODEL FREEZE
 Stage 4b SVM                                                               │
                                                                            ▼
 RQ3 clustering (independent, can run any time)            Stage 6  final test (165 tumours, ONCE)
                                                                            ▼
                                                           Stage 7  interpretation + extensions
                                                                            ▼
                                                                         Slides
```

| Package | What | Lecture | Priority |
|---|---|---|---|
| WP0 | Shared helper module `src/project_utils.py` | W4 (reproducibility) | must |
| Stage 5 | Decision tree + random forest | W7, W8 | must |
| Stage 5b | kNN, eager vs. lazy | W6, W8 | must |
| Stage 5c | Lasso logistic regression | W5, W6 | should |
| Stage 5d | CV comparison of all models, model freeze | W4, W6 | must |
| RQ3 | PCA, k-means, DBSCAN, cluster evaluation | W10, W11 | must |
| Stage 6 | Final test, statistics | W3, W9, W10 | must |
| Stage 7 | Interpretation, extensions | W3, W7 | should |
| Slides | Presentation + backup slides | all | must |

---

## WP0 · Shared helper module (`src/project_utils.py`)

**Why:** right now every notebook copies the same loading code, CV object, pipeline steps and PAM50 list. One typo (e.g. a different seed) would make the models silently incomparable. One shared module removes that risk.

**Contents:**

| Function / constant | Does |
|---|---|
| `SEED = 42`, `CLASSES`, `PAM50` (list of the 44 genes present) | one definition for everyone |
| `load_train()` | loads `cleaned_output/` + `stage3_output/rq1_split_membership.csv`, returns `X_train, y_train` (656), with the same checks as Stage 4 |
| `load_test()` | the same for the 165 test tumours. **Only to be called in Stage 6.** |
| `get_cv()` | `StratifiedKFold(n_splits=5, shuffle=True, random_state=42)` |
| `base_steps(scale=True)` | imputer → variance filter → (scaler) |
| `save_stage(name, pipeline, summary)` | saves `.joblib` + protocol `.json` into `stage<N>_output/` |
| `SUBTYPE_COLORS` | one colour per subtype for **all** figures (LumA blue, LumB light blue, Basal red, Her2 orange, as in Stage 4b) |

Usage in a notebook: `import sys; sys.path.append('..'); from src.project_utils import *`

**Done when:** Stage 4 and 4b give the same numbers when loading through the helper (quick check, no need to rewrite them).

**Status: ✅ done.** `python src/verify_setup.py --full` reproduces Stage 3 (656 tumours, class counts), the Stage 4 baseline (0.1694), Stage 4 logistic regression (0.8911 all genes, 0.9276 top-1100) and the Stage 4b linear-SVM fold scores exactly.

---

## Stage 5 · Decision tree + random forest (eager learners)

**Notebook:** `BRCA_RNAseq_Stage5_Random_Forest_RQ1_RQ2.ipynb` · **Output:** `stage5_rf_output/`

**Status (7 Dec): ✅ random forest done** (300 trees, balanced, ANOVA top 2000; CV macro-F1 0.918 vs. 0.900 with all genes). **Open improvements:** extend the k grid beyond 2000 (best k is at the edge of the grid), tune `max_features`, fold-by-fold comparison with vs. without ANOVA, OOB score; decision tree (sections 2–4 below) not done yet (optional).

**Questions it must answer**
1. How well does a single tree do, and why is it unstable? (W7: high variance)
2. Does averaging many trees (random forest) fix that? (W8)
3. Does a non-linear model beat the linear ones (LogReg 0.928, SVM 0.900)?
4. Does ANOVA preselection help the forest?
5. Which genes does the forest use most?

**Sections**

| # | Content | Details |
|---|---|---|
| 1 | Load (helper), baseline | as in Stage 4b |
| 2 | **Decision tree** | pipeline: imputer → variance → `DecisionTreeClassifier(random_state=42)`; tune `max_depth` (2, 3, 4, 6, 8, None), `min_samples_leaf` (1, 5, 10), `class_weight` (None, balanced) |
| 3 | Tree instability | train the best tree on 5 bootstrap samples of the training set; show how much the root gene and the CV score change → motivates the forest |
| 4 | **Tree figure** | `plot_tree` of a depth-3 tree (readable rules, e.g. "ESR1 ≤ x → …"); interpretable slide |
| 5 | **Random forest** | `RandomForestClassifier(random_state=42, n_jobs=-1, oob_score=True)`; tune `n_estimators` (300, 500), `max_features` ('sqrt', 0.02, 0.05), `max_depth` (None, 20), `min_samples_leaf` (1, 3), `class_weight` (None, 'balanced', 'balanced_subsample'). No scaling needed (W8). |
| 6 | **OOB error vs. CV** | report OOB accuracy / OOB-based macro-F1 of the final forest next to the CV score (W8: OOB as built-in validation) |
| 7 | **RQ2:** ANOVA vs. all genes | all genes vs. ANOVA top-k inside the pipeline, with the **shared k grid** (see checklist); forest settings re-tuned per k; fold-by-fold comparison |
| 8 | *(PAM50 add-on)* | not here: run centrally in Stage 5d |
| 9 | OOF diagnostics | per-class precision, recall, **specificity**, F1; confusion matrix |
| 10 | **Feature importances** | top 20 genes (impurity importance) of the final forest; mark PAM50 genes in the plot. Note: importance ≠ causality, correlated genes share importance. |
| 11 | Fit on all 656, save | `.joblib`, importances `.csv`, protocol `.json` |

**Figures for the slides:** depth-3 tree · tree vs. forest CV scores · top-20 importances

---

## Stage 5b · k-nearest neighbours (lazy learner)

**Notebook:** `BRCA_RNAseq_Stage5b_kNN.ipynb` · **Output:** `stage5b_output/`

**Questions**
1. How does a lazy learner perform on 16,155 genes? (expected: badly → curse of dimensionality, W6)
2. How much does dimensionality reduction help?
3. Which K is best, and how do bias and variance change with K? (W8)
4. How does kNN differ from the eager learners in fit and predict time?

**Sections**

| # | Content | Details |
|---|---|---|
| 1 | Load, baseline | |
| 2 | kNN on all genes | imputer → variance → **scaler (mandatory)** → `KNeighborsClassifier`; expect a weak score; this is the curse-of-dimensionality demonstration |
| 3 | Dimensionality reduction | compare inside the pipeline: ANOVA top 100 / 500 / 1000 / 2000 **vs.** PCA 10 / 20 / 50 / 100 components (PCA = dimensionality reduction, not selection) |
| 4 | Tuning | `n_neighbors` 1, 3, 5, 7, 11, 15, 21, 25, 31 (start value √N: √525 ≈ 23); `weights` uniform / distance; `metric` euclidean / manhattan (W8) |
| 5 | **K plot** | CV macro-F1 (validation) and training macro-F1 vs. K → small K overfits (low bias, high variance), large K underfits (W8) |
| 6 | Her2 check | kNN has no `class_weight`; look at Her2 recall. If clearly worse: try random oversampling **inside the folds** (W9 imbalance) as an extra variant, otherwise just report it |
| 7 | **RQ2:** ANOVA vs. all genes (shared k grid, fold by fold), OOF diagnostics | as above; the PCA variants are an extra comparison, not part of RQ2 |
| 8 | Fit on all 656, save | |

**Figures:** K plot · reduction comparison (bar chart) · per-class F1

---

## Stage 5c · Lasso (L1) logistic regression (embedded selection)

**Notebook:** `BRCA_RNAseq_Stage5c_Lasso.ipynb` · **Output:** `stage5c_output/`

**Questions**
1. How many genes does a model really need? (briefing extension: minimum genes for macro-F1 ≥ 0.85)
2. Which genes does lasso pick by itself, and how many of them are PAM50 genes?
3. Are the chosen genes stable across folds?

**Sections**

| # | Content | Details |
|---|---|---|
| 1 | Load, baseline | |
| 2 | Pipeline | imputer → variance → scaler → ANOVA top 2000 (prefilter, for runtime) → `LogisticRegression(penalty='l1', solver='saga', class_weight='balanced', max_iter=5000)` |
| 3 | **Regularisation path** | C on a log grid (e.g. 0.005 … 1); per C: CV macro-F1 and number of genes with a non-zero coefficient (in any class) |
| 4 | **Genes vs. performance curve** | x = number of genes, y = CV macro-F1; mark 0.85 and the 50-gene PAM50 size |
| 5 | Overlap with PAM50 | how many of the selected genes are PAM50 genes; which non-PAM50 genes appear |
| 6 | Selection stability | genes selected in each of the 5 folds; how many appear in all 5? |
| 7 | Comparison model "PAM50 genes only" | LogReg on only the 44 PAM50 genes (briefing pilot: best variant → circularity) |
| 8 | Save | |

**Figures:** genes-vs-macro-F1 curve · PAM50 overlap (bar or Venn) · stability

---

## Stage 5d · CV comparison of all models → MODEL FREEZE

**Notebook:** `BRCA_RNAseq_Stage5d_Model_Comparison.ipynb` · **Output:** `stage5d_output/`

Loads the **final configuration** of every model (from the protocol files) and runs them **once more on identical folds**, so that everything is truly comparable.

| # | Content |
|---|---|
| 1 | `cross_validate` for each model: macro-F1 per fold, **`fit_time`, `score_time`** |
| 2 | Table: model · genes · CV macro-F1 (mean ± SD) · fit time · predict time |
| 3 | Fold plot: all models, 5 folds (paired) |
| 4 | **Eager vs. lazy** figure: fit time vs. predict time per model (kNN: ≈ 0 fit, slowest predict) |
| 5 | **RQ2 summary:** per model, best with ANOVA vs. best with all genes, fold by fold → H2 decision (criterion in `PROJECT_STATUS.md`, section 4) |
| 5a | **RQ2 add-on (exploratory):** every final model with (i) its genes, (ii) the same **without** the 44 PAM50 genes (removed *before* selection), (iii) **only** the 44 PAM50 genes; plus: how many of the 44 PAM50 genes does ANOVA pick by itself per model? → one table, one figure. Interpretation: correlated genes carry the same signal, so this illustrates circularity; it is not a hypothesis test. |
| 6 | **Freeze:** write `final_models.json` listing exactly which saved pipelines go to Stage 6. After this: no more tuning. |

---

## RQ3 · Clustering (unsupervised)

**Notebook:** `BRCA_RNAseq_RQ3_Clustering.ipynb` · **Output:** `rq3_output/`

Uses all **821** labelled tumours (no test-set issue: labels are hidden during clustering and only used afterwards for comparison). Use an **unsupervised** gene filter (variance top 2000, as in the pilot), because a supervised filter would leak the labels into the "label-free" clustering.

| # | Content | Lecture |
|---|---|---|
| 1 | Scale → variance top 2000 → PCA; **scree plot** (explained variance per component), choose the number of PCs (e.g. 20) | W10 |
| 2 | PCA plot PC1 vs. PC2 coloured by subtype | W10 |
| 3 | k-means for k = 2 … 8 (`n_init=20`): **SSE elbow**, **mean silhouette**, **Davies-Bouldin** | W10, W11 |
| 4 | Silhouette plot for k = 4 | W11 |
| 5 | k-means k = 4 vs. subtypes: contingency table, **ARI**, **NMI**, **purity** | W11 |
| 6 | **Permutation test** for ARI: shuffle the labels 1000×, ARI each time → p-value for H3 | briefing |
| 7 | Stability: k-means with 10 different seeds; ARI between the runs | W10 (initialisation) |
| 8 | **DBSCAN**: choose ε with a k-distance plot (MinPts ≈ 2 × dimensions as a starting point); report clusters, noise share, ARI | W11 |
| 9 | Interpretation: which subtypes form their own cluster (Basal), which mix (LumA/LumB, Her2) → connect to the supervised confusion matrices | link RQ1 ↔ RQ3 |

**Figures:** scree plot · PCA by subtype · elbow + silhouette + DB (3 panels) · contingency heatmap · DBSCAN k-distance

---

## Stage 6 · Final test evaluation (165 tumours, ONCE)

**Notebook:** `BRCA_RNAseq_Stage6_Final_Test.ipynb` · **Output:** `stage6_output/`
**Only after the freeze.** Never change a model after seeing these results.

| # | Content | Lecture |
|---|---|---|
| 1 | Load the frozen pipelines + `load_test()` | |
| 2 | Per model: macro-F1, accuracy, per-class precision, recall, **specificity**, F1; confusion matrices | W9 |
| 3 | **H1:** LogReg macro-F1 ≥ 0.80? | briefing |
| 4 | **Permutation test** (H1, chance level): shuffle training labels, refit the LogReg pipeline, score on the test set; 200–1000 repetitions depending on runtime; p = (count ≥ observed + 1) / (repetitions + 1) | briefing |
| 5 | **One-vs-rest ROC curves + AUC** per subtype (LogReg, RF, kNN via `predict_proba`; SVM via `decision_function` scores, as ROC only needs a ranking) | W9 |
| 6 | **Precision-recall curves** per subtype, especially Her2 (8 % prevalence) | W10 |
| 7 | **McNemar tests** for pairs of models; with 4–5 models, correct for multiple testing with **Bonferroni** (e.g. 6 pairs → α = 0.05 / 6 = 0.0083) | W3 |
| 8 | **RQ2 on the test set (only if decided):** for each model, both saved versions (with / without ANOVA) on the same 165 tumours; bootstrap the test set 2000× → 95 % CI of macro-F1(ANOVA) − macro-F1(all genes) | W4 |
| 9 | CV vs. test score per model (how optimistic was CV?) | W4 |
| 10 | Save all predictions and tables | |

**Figures:** results table · confusion matrix of the main model · ROC + PR curves · bootstrap CI plot (RQ2, if done) · permutation histogram (H1)

---

## Stage 7 · Interpretation and extensions

**Notebook:** `BRCA_RNAseq_Stage7_Interpretation.ipynb`

| # | Content | Lecture |
|---|---|---|
| 1 | Top LogReg genes per subtype with **odds ratios** (standardised genes: OR = e^β per 1 SD) | W7 |
| 2 | Overlap: top LogReg genes vs. top RF importances vs. lasso genes vs. PAM50 | W6 |
| 3 | **LumA vs. LumB:** which genes separate them? Expectation: proliferation genes (MKI67 etc.); boxplots + Mann-Whitney / Kruskal-Wallis with Bonferroni | W3 |
| 4 | Misclassified tumours: where do they lie in the PCA plot? | W10 |
| 5 | Extension: classify the 253 unlabelled primary tumours; is the predicted subtype mix plausible? | briefing |

---

## Checklist for every model notebook (Stages 5–5c)

- [ ] Loads `notebooks/stage3_output/rq1_split_membership.csv` (via `load_train()`), never calls `train_test_split`
- [ ] Uses only `X_train` / `y_train` (656 tumours)
- [ ] `CV = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)`
- [ ] All preprocessing (imputation, scaling, selection, PCA, oversampling) **inside** the `Pipeline`
- [ ] **RQ2:** same feature-selection grid as the other models: all genes, ANOVA top 500 / 1000 / 2000 / 3000 / 5000 (proposal, see open decisions); compare fold by fold
- [ ] `scoring='f1_macro'`; also per-class precision, recall, specificity, F1
- [ ] Majority baseline shown for comparison
- [ ] If RQ2 is tested on the test set: save the best version **with** and **without** ANOVA
- [ ] No PAM50 experiments in the model notebooks (the add-on runs in Stage 5d)
- [ ] Training vs. validation score reported (overfitting check)
- [ ] Final fit on all 656, saved as `.joblib` in `stage<N>_output/`, plus a protocol `.json`
- [ ] **No test-set predictions** (that's Stage 6)
- [ ] Markdown cells explain *why*, with the lecture week
- [ ] Run All before committing; own branch; merge via pull request

---

## Reproducibility (before the presentation)

- [ ] Pin the scikit-learn version in `environment.yml` (Stage 4 ran 1.9.0, Stage 4b 1.9.1)
- [ ] One person makes a **fresh clone**, puts the CSVs in `data/raw/` and runs all notebooks in order; numbers must match
- [ ] Every notebook: Run All, no errors, outputs saved
- [ ] All slide figures in `results/figures/`, same subtype colours everywhere
- [ ] README up to date (stage table, how to reproduce)

---

## Slides

*Check the exact presentation length on Moodle and cut the main part to fit. Everything else goes to backup slides for the questions.*

### Main part

| # | Slide | Content | Figure / source | Key message |
|---|---|---|---|---|
| 1 | Title | project, group, date | – | – |
| 2 | Motivation | breast cancer subtypes guide therapy; PAM50 = 50-gene test | simple schematic | why subtypes matter |
| 3 | Research questions | RQ1 Predict, RQ2 Select (+ PAM50 add-on), RQ3 Structure + H1–H3 | table | what we test, fixed in advance |
| 4 | Data | 1,218 samples × 16,383 genes → 821 × 16,172; class distribution | bar chart (Stage 2) | p ≫ n, unbalanced classes |
| 5 | Cleaning & EDA | primary tumours only, Normal-like removed, zero genes, impossible values; marker genes differ between subtypes | 1 EDA figure (e.g. ESR1/ERBB2 boxplots) | data quality, biology visible |
| 6 | Workflow & leakage prevention | split first (656/165) → pipeline inside CV → test once | flow diagram | why our numbers are honest |
| 7 | Models | LogReg, SVM, tree, RF, kNN, lasso: eager vs. lazy, linear vs. non-linear | table | covering the course |
| 8 | Feature selection | filter (ANOVA) vs. embedded (lasso); effect differs per model | lasso genes-vs-F1 curve | how many genes are needed |
| 9 | CV comparison | all models, macro-F1 per fold | Stage 5d fold plot | which models we froze |
| 10 | Eager vs. lazy | fit vs. predict time | Stage 5d timing figure | kNN: no training, slow predictions |
| 11 | **RQ1 result** | test macro-F1 of all models, H1 decision, permutation p | Stage 6 table + permutation histogram | H1 supported / rejected |
| 12 | Errors | confusion matrix + PR curve for Her2 | Stage 6 | LumA ↔ LumB is the hard part |
| 13 | **RQ2 result** | per model: all genes vs. ANOVA (fold by fold; test CI if done) | Stage 5d / Stage 6 | ANOVA helps LR and RF, not the SVM: depends on the model |
| 13b | **RQ2 add-on** | without / only the 44 PAM50 genes; PAM50 genes among ANOVA's picks | Stage 5d table | labels are computed from these genes → circularity; signal is redundant across correlated genes |
| 14 | **RQ3 result** | PCA by subtype, silhouette/elbow, ARI, contingency table | RQ3 figures | Basal separates; luminal subtypes blend |
| 15 | Interpretation | top genes, LumA vs. LumB proliferation genes | Stage 7 | biology matches |
| 16 | Limitations & ethics | one cohort; labels from a gene formula (circularity); small Her2 class; CV optimistic; not a clinical tool; data consent and representativeness | text | critical thinking |
| 17 | Conclusion | one sentence per RQ | – | take-home message |

### Backup slides (for questions)

Prepared from the "likely TA questions" in the briefing:

| Backup | Answers the question |
|---|---|
| Why macro-F1 and not accuracy? | baseline 51 % accuracy but 0.17 macro-F1 |
| Why was Normal-like removed? | 95 of 119 labels belong to healthy tissue |
| How did you prevent leakage? | split first, pipeline, one test evaluation |
| Isn't this circular? | RQ2 add-on: PAM50-only model and removal; why it can't prove new biology (correlated genes) |
| Why did RQ2 change? | the removal experiment can't be interpreted (correlated genes), so it became an exploratory add-on |
| Why ANOVA? | week 6 filter method: fast and model-independent for 16,155 genes; wrappers infeasible; limitation: univariate, ignores interactions and redundancy |
| Linear vs. RBF SVM | linear wins in all 5 folds; p ≫ n |
| Why the threshold 0.80? | fixed in advance; clinically sensible minimum, realistic according to the pilot |
| Hyperparameter tables | best settings per model |
| Decision tree figure | interpretable rules |
| kNN K plot | bias-variance trade-off |
| DBSCAN result | k-distance plot, noise share |

**Slide rules:** one message per slide · large fonts in figures · the same subtype colours everywhere · every number on a slide must be reproducible from a notebook · say "CV" or "test" next to every score.

---

## Timeline

> **7 Dec:** behind the original schedule (kNN and Stage 5d not done yet). The freeze date has to be re-agreed (proposal: Wed 9 Dec evening); the dates below are the original plan.

| Date | Work | Done when |
|---|---|---|
| Fri 4 Dec | WP0 helper module · Stage 5 (tree + RF) | notebook runs, pushed |
| Sat 5 Dec | Stage 5b kNN | " |
| Sun 6 Dec | Stage 5c lasso | " |
| Mon 7 Dec | Stage 5d comparison → **MODEL FREEZE** (evening) | `final_models.json` pushed |
| Tue 8 Dec | RQ3 clustering | " |
| Wed 9 Dec | Stage 6 final test + statistics | all test results in one table |
| Thu 10 Dec | Stage 7 interpretation + extensions · fresh-clone reproducibility check | numbers match |
| Fri 11 Dec | Slides draft (main part) | all slides have a figure/number |
| Sat 12 Dec | Polish figures, backup slides, speaker notes | |
| Sun 13 Dec | Full rehearsal with timing | within the time limit |
| Mon 14 Dec | Final rehearsal, questions drill | |
| **Tue 15 / Thu 17 Dec** | **Presentation** | |

RQ3 does not depend on the freeze; whoever does it can start immediately.

### Who does what

*To be decided by the group. One owner per row; the owner merges via pull request.*

| Package | Owner |
|---|---|
| WP0 helper module | … |
| Stage 5 tree + RF | … |
| Stage 5b kNN | … |
| Stage 5c lasso | … |
| Stage 5d comparison + freeze | … |
| RQ3 clustering | … |
| Stage 6 final test | … |
| Stage 7 interpretation | … |
| Slides (assemble) | … |
| Reproducibility check (fresh clone) | … |
