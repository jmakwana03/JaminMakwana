# RQ2 and the PAM50 add-on — overview

*7 December 2026 (add-on results added in the evening). What RQ2 asks, what we found (CV and test), what the PAM50 add-on is for, and how to say it correctly in the presentation.*

---

## 1. RQ2 in one sentence

> **Does ANOVA-based feature selection improve the predictive performance of our classifiers?**

### What ANOVA feature selection does

For **each gene on its own**, ANOVA (F-test, `f_classif`) asks: *do the four subtypes have clearly different mean expression of this gene?* It gives every gene a score, ranks all 16,155 genes, and `SelectKBest` keeps the top k (e.g. 1100 or 2000).

| ANOVA **does** | ANOVA **does not** |
|---|---|
| rank genes by how strongly they *individually* differ between subtypes | find the best **combination** (subset) of genes |
| run fast on 16,155 genes (week 6: filter method) | notice that two genes carry the **same** information (it keeps redundant, correlated genes) |
| run **inside the pipeline**, refitted on the training part of every CV fold | know anything about the PAM50 list |

So the correct wording is "ANOVA keeps the k genes that individually separate the subtypes best", not "the best subset of genes".

---

## 2. How we tested RQ2

For each model (LR, RF, SVM) we built **two versions** on the 656 training tumours:

| Version | Genes |
|---|---|
| **Without ANOVA** | all 16,155 non-constant genes |
| **With ANOVA** | top k by ANOVA (LR: 1100, RF: 2000, SVM: 2000), chosen by 5-fold CV |

1. **Cross-validation** (training data only) to choose the settings.
2. **Stage 6:** both versions of every model predicted the **165 test tumours once**, plus a paired bootstrap (1000 resamples of the test set) for the difference.

---

## 3. Results

### Test set (Stage 6, the honest result)

| Model | Without ANOVA | With ANOVA | Difference | 95 % bootstrap interval of the difference |
|---|---|---|---|---|
| Logistic regression | **0.9153** | 0.9058 | **−0.0095** | −0.061 to +0.036 |
| Random forest | 0.8528 | **0.8705** | **+0.0177** | −0.013 to +0.055 |
| SVM | 0.8658 | **0.8725** | **+0.0067** | −0.028 to +0.048 |

**All three intervals contain 0.** So for no model is there reliable evidence that ANOVA selection helps or hurts.

### Cross-validation vs. test: the direction even flips

| Model | CV difference (with − without ANOVA) | Test difference |
|---|---|---|
| Logistic regression | +0.037 (0.928 − 0.891) | **−0.0095** |
| Random forest | +0.018 (0.918 − 0.900) | +0.0177 |
| SVM | −0.011 (0.889 − 0.900) | **+0.0067** |

For LR and SVM the sign changes between CV and test. Two reasons:
- **The CV scores are optimistic:** k and the other settings were chosen on the same folds that produced the score.
- **The test set is small:** the Her2 class has only 13 test tumours. One more or one fewer correct Her2 prediction changes Her2 recall by 1 / 13 = 0.077, and that can move macro-F1 (the mean over 4 classes) by up to about 0.077 / 4 ≈ 0.02. That's larger than most differences in the table, so they are within the noise of single tumours.

### Answer to RQ2

> **ANOVA feature selection did not reliably improve prediction.** The effect differed between models and even changed direction between cross-validation and the test set, and all test-set bootstrap intervals include zero. With 16,155 genes, the regularised models (LR with L2, SVM with its margin) and the random forest cope with the full gene set about as well as with a pre-filtered one.

That is a perfectly good answer: "it does not reliably help" is a result, not a failure.

---

## 4. The PAM50 add-on

### Why we look at PAM50 at all

Our labels are **PAM50 subtypes**: TCGA assigned them with the PAM50 method, which compares a tumour's expression of 50 genes with five subtype profiles and picks the nearest one. So the label is **computed from gene expression**, and our models predict it **from gene expression**. That's partly circular, and the add-on makes this visible.

### Finding 1: ANOVA rediscovers the PAM50 genes (already computed)

ANOVA doesn't know the PAM50 list. On the 656 training tumours, this is where the 44 PAM50 genes in our data end up:

| ANOVA top k | PAM50 genes selected | Expected by pure chance |
|---|---|---|
| 100 | 13 of 44 | 100 / 16,155 × 44 = 0.3 |
| 500 | 29 of 44 | 1.4 |
| **1100** (LR) | **35 of 44** | **3.0** |
| **2000** (RF, SVM) | **38 of 44** | **5.4** |

- 4 of ANOVA's top 10 genes are PAM50 genes (FOXA1, ESR1, MLPH, FOXC1).
- It's stable across the 5 CV folds (top 1100: 34–37; top 2000: 37–39).

**But read it in both directions:**

| | LR (top 1100) | RF / SVM (top 2000) |
|---|---|---|
| Share of the PAM50 genes that ANOVA selects | 35 / 44 = **80 %** | 38 / 44 = **86 %** |
| Share of the selected genes that are PAM50 genes | 35 / 1100 = **3.2 %** | 38 / 2000 = **1.9 %** |

Most PAM50 genes are among ANOVA's picks, but almost all of ANOVA's picks (97–98 %) are **not** PAM50 genes.

### Finding 2: do the models *need* the PAM50 genes? (done, notebook `BRCA_RNAseq_RQ2_AddOn_PAM50.ipynb`)

Every final model with three gene sets, same 5 folds, training data only:

| Variant | Genes |
|---|---|
| reference | as in the final model (LR: ANOVA top 1100 · RF: ANOVA top 2000 · SVM: all genes) |
| **without PAM50** | remove the 44 PAM50 genes **first**, then the same selection on the rest |
| **only PAM50** | just the 44 PAM50 genes |

**Why remove them *before* ANOVA, not from ANOVA's picks?**

| Remove from ANOVA's picks ❌ | Remove before ANOVA ✅ |
|---|---|
| 1100 − 35 = **1065** genes left: two things change at once (fewer genes **and** no PAM50) | still **1100** genes (ANOVA picks 35 replacements): only one thing changes |

**Results (CV macro-F1):**

| Model | Reference | Without PAM50 | Only PAM50 (44 genes) |
|---|---|---|---|
| Logistic regression | 0.928 | 0.925 (**−0.003**) | **0.940** |
| Random forest | 0.918 | 0.898 (**−0.021**, worse in all 5 folds) | 0.926 |
| Linear SVM | 0.900 | 0.899 (**−0.001**) | **0.940** |

- **Removing PAM50 barely matters** for LR and the SVM. The random forest loses a little (mostly LumB and Her2), because trees split on single strong genes and the replacements are slightly weaker one-gene separators.
- **44 PAM50 genes alone are as good as or better than thousands of genes**: the clearest sign of circularity, since the labels were computed from these genes.
- For *only PAM50*, the regularisation strength C of LR and SVM was re-tuned for 44 genes (on the training folds). With the frozen C of the full SVM (0.0001, tuned for 16,000 genes), the SVM with 44 genes collapsed to 0.43: too much regularisation for so few genes. The re-tuned scores are slightly optimistic.

### Finding 3: why removal can't remove the signal (redundancy)

For key PAM50 genes, the most correlated **non-PAM50** gene across the 656 training tumours:

| PAM50 gene | Most correlated non-PAM50 gene (r) | Non-PAM50 genes with \|r\| > 0.7 |
|---|---|---|
| MKI67 (proliferation) | KIF11 (0.90) | 87 |
| CCNB1 (proliferation) | KIF20A (0.88) | 75 |
| FOXA1 (luminal) | AGR2 (0.83) | 47 |
| ESR1 (oestrogen receptor) | C6orf97 (0.87) | 31 |
| ERBB2 (HER2) | STARD3 (0.88), a neighbour on chromosome 17 | 4 |
| KRT5 (basal) | DSC3 (0.86) | 9 |

When the PAM50 genes are removed, ANOVA simply picks such correlated genes instead. That's why the removal experiment **cannot show "new biology beyond PAM50"**.

### How to interpret the add-on

| Possible observation | What it means | What it does **not** mean |
|---|---|---|
| ANOVA picks most PAM50 genes | expected, because the labels are computed from them; ANOVA is consistent with the expert gene set | not a discovery that PAM50 genes are "critical" |
| Removing PAM50 barely changes the score | the subtype signal is **redundant**: many correlated genes carry the same information | not proof that the model found "new biology" beyond PAM50 |
| PAM50-only does very well | the labels are closely tied to these genes (circularity) | not "we found a minimal gene set" |

### Three common misunderstandings

| ❌ | ✅ |
|---|---|
| "ANOVA does not select PAM50 genes" | it selects most of them (35 of 44), without knowing the list |
| "Most selected genes are PAM50 genes, so PAM50 genes are critical" | most **PAM50 genes** are selected, but only ~3 % of the **selected genes** are PAM50; and removing them barely hurts, so they are informative but replaceable |
| "We remove the PAM50 genes to get a smaller / better model" | the removal is only a **check** for dependence; the final models stay as they are. "How few genes are enough?" would be a different question (lasso, optional) |

---

## 5. Where it lives in the project

| Part | Notebook | Uses the test set? |
|---|---|---|
| RQ2 (with vs. without ANOVA) | LR / RF / SVM notebooks (CV) + **Stage 6** (test, bootstrap) | yes, done 7 Dec |
| PAM50 add-on | `BRCA_RNAseq_RQ2_AddOn_PAM50.ipynb` (done, CV) | **no**; the six variants are saved, so Stage 6 *can* add them as an **exploratory** extra |

The add-on's conclusions come from CV. If Stage 6 also evaluates the saved variants on the test set, those numbers are **exploratory** (nothing is tuned on them).

---

## 6. Sentences for the slides

**RQ2 result:**
> "ANOVA feature selection did not reliably improve prediction: on the held-out test set it changed macro-F1 by −0.010 (LR), +0.018 (RF) and +0.007 (SVM), and all 95 % bootstrap intervals include zero. The cross-validation differences were partly reversed on the test set, which shows how optimistic CV-based selection can be."

**PAM50 add-on:**
> "Without knowing the PAM50 list, ANOVA ranks most PAM50 genes among the most discriminative genes (35 of 44 in the top 1100, about 3 expected by chance). With only these 44 genes, our models reach CV macro-F1 0.93–0.94, as good as with thousands of genes, which reflects that the labels are computed from them (circularity). Yet removing them barely changes performance (LR −0.003, SVM −0.001, RF −0.021), because many correlated genes carry the same signal (e.g. MKI67 has 87 non-PAM50 genes with |r| > 0.7)."

**Wording:** say "predicting the **subtype**", not "predicting outcomes" (outcome sounds like survival or relapse).
