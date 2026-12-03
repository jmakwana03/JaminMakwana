# FoDS AS26 – Group Project 2: TCGA-BRCA

Predicting breast cancer (PAM50) subtypes from gene expression (RNA-seq, TCGA).

## Research questions
- **RQ1:** Can a machine-learning model predict the PAM50 subtype from gene expression?
- **RQ2:** Is the information also present outside the 50 PAM50 genes?
- **RQ3:** Do the subtypes form clusters on their own when the labels are hidden?

## Team
- Jamin Makwana
- (add the other three group members)

## Repository structure
| Path | Content |
|---|---|
| `data/raw/` | `dataset.csv`, `outcome.csv` (local only, not in Git) |
| `data/processed/` | cleaned data (local only) |
| `notebooks/` | `01_cleaning`, `02_rq1_classification`, `03_rq2_without_pam50`, `04_rq3_clustering` |
| `notebooks/BRCA_RNAseq_Stage4b_SVM.ipynb` | Stage 4b: linear vs. RBF SVM, tuned on the Stage 3 training split (test set reserved for Stage 6) |
| `results/figures/svm/` | SVM figures (C curve, linear vs. RBF, feature selection, OOF confusion matrix, PCA 2D/3D) |
| `src/` | shared helper functions |
| `results/figures/` | figures for the presentation |
| `presentation/` | slides (15 / 17 December) |

## Setup
```bash
git clone https://github.com/jmakwana03/JaminMakwana.git
cd JaminMakwana
conda env create -f environment.yml
conda activate myenv
```
Copy `dataset.csv` and `outcome.csv` into `data/raw/` (the 128 MB file is excluded by `.gitignore`).

## Workflow
1. `git pull` before you start
2. work in your own notebook, one notebook per person at a time
3. `git add .` → `git commit -m "message"` → `git push`
