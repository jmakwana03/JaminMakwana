# FoDS AS26 – Group Project 2: TCGA-BRCA

Predicting breast cancer (PAM50) subtypes from gene expression (RNA-seq, TCGA).

**New to the repo? Read [`GITHUB_GUIDE.md`](GITHUB_GUIDE.md) first.**  
**Where are we and what's next? See [`PROJECT_STATUS.md`](PROJECT_STATUS.md).**  
**Full plan (notebooks, slides, timeline): [`PROJECT_PLAN.md`](PROJECT_PLAN.md).**

## Research questions (updated 7 December 2026)
- **RQ1 Predict:** Can supervised machine learning predict the PAM50 subtype from gene expression? (logistic regression, SVM, random forest, kNN)
- **RQ2 Select:** Does ANOVA-based feature selection improve the classifiers' performance?
  *Add-on (exploratory):* models without / with only the 44 PAM50 genes, to illustrate the circularity of the labels.
- **RQ3 Structure:** Do the subtypes form clusters on their own when the labels are hidden?

Hypotheses, results and the reason for the RQ2 change: [`PROJECT_STATUS.md`](PROJECT_STATUS.md). RQ2 and the add-on explained: [`RQ2_OVERVIEW.md`](RQ2_OVERVIEW.md).

## Team
- Jamin Makwana
- (add the other three group members)

## Pipeline (run the notebooks in this order)
| Stage | Notebook (`notebooks/`) | What it does | Status |
|---|---|---|---|
| 1 | `Stage1_Data_Inspection_Cleaning.ipynb` | Cleaning → `cleaned_output/` (821 tumours × 16,172 genes) | done |
| 2 | `BRCA_RNAseq_Stage2_EDA_Updated.ipynb` | Exploratory data analysis | done |
| 3 | `BRCA_RNAseq_Stage3_ML_Preprocessing_Confirmed.ipynb` | One stratified 80/20 split (656 train / 165 test) → `stage3_output/` | done |
| 4 | `BRCA_RNAseq_Stage4_Logistic_Regression.ipynb` | Logistic regression, tuned with 5-fold CV on the training set, with/without ANOVA selection | done |
| 4b | `BRCA_RNAseq_Stage4b_SVM_No_PAM50.ipynb` | Linear vs. RBF SVM, tuned the same way, with/without ANOVA selection (saves both versions for Stage 6) | done |
| 5 | `BRCA_RNAseq_Stage5_Random_Forest_RQ1_RQ2.ipynb` | Random forest (eager learner), with/without ANOVA selection | done |
| 5b | – | k-nearest neighbours (lazy learner), to contrast eager vs. lazy learning | to do |
| RQ2 add-on | `BRCA_RNAseq_RQ2_AddOn_PAM50.ipynb` | PAM50 genes: ANOVA overlap, models without / only PAM50 (CV), redundancy; saves six variants for Stage 6 | done |
| 6 | `BRCA_RNAseq_Stage6_Final_Compatible_RQ1_RQ2.ipynb` | Final evaluation of LR, RF, SVM (with/without ANOVA) on the 165 test tumours, paired bootstrap | done (tests in Stage 6b) |
| RQ3 | `BRCA_RNAseq_RQ3_Clustering.ipynb` | Clustering of all 821 tumours (PCA, k-means, DBSCAN, silhouette, ARI, permutation test) | done |
| 6b | `BRCA_RNAseq_Stage6b_Statistical_Tests.ipynb` | Permutation test (H1 vs. chance), McNemar tests with Bonferroni, ROC/PR per subtype; reproduces Stage 6 exactly | done |
| 7 | `BRCA_RNAseq_Stage7_Interpretation.ipynb` | Interpretation: odds ratios, marker genes, RF importances, LumA vs. LumB (proliferation), unlabelled tumours | done |

## Repository structure
| Path | Content |
|---|---|
| `data/raw/` | put `dataset.csv` and `outcome.csv` here (local only, not in Git) |
| `notebooks/` | the Stage notebooks above |
| `notebooks/stage3_output/rq1_split_membership.csv` | **the shared train/test split** – the only data file in Git |
| `notebooks/*_output/` | everything else the notebooks write (local only, recreated by running them) |
| `results/figures/` | figures for the presentation |
| `results/` | small result summaries (e.g. `svm_stage4b_protocol.json`) |
| `presentation/` | slides (15 / 17 December) |
| `src/` | shared helper functions |

## Setup
```bash
git clone https://github.com/jmakwana03/JaminMakwana.git
cd JaminMakwana
conda env create -f environment.yml
conda activate myenv
```
Copy `dataset.csv` and `outcome.csv` into `data/raw/`, then run Stage 1 and Stage 3 once (see `GITHUB_GUIDE.md`).

## Ground rules
1. Never commit data (`.csv` is ignored on purpose).
2. Never make a new train/test split – always use `notebooks/stage3_output/rq1_split_membership.csv`.
3. The 165 test tumours are used **only in Stage 6**. All tuning uses 5-fold CV on the 656 training tumours.
4. Work on a branch, merge via pull request (details in `GITHUB_GUIDE.md`).
