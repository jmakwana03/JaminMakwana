# GitHub guide for our group

How this repository is organised and how to work with it without breaking each other's work.

---

## 1. What is where

```
JaminMakwana/
├── README.md              overview, pipeline table, ground rules
├── GITHUB_GUIDE.md        this file
├── environment.yml        Python packages (conda environment "myenv")
├── data/
│   └── raw/               ← put dataset.csv + outcome.csv here (NOT uploaded to GitHub)
├── notebooks/
│   ├── Stage1_Data_Inspection_Cleaning.ipynb
│   ├── BRCA_RNAseq_Stage2_EDA_Updated.ipynb
│   ├── BRCA_RNAseq_Stage3_ML_Preprocessing_Confirmed.ipynb
│   ├── BRCA_RNAseq_Stage4_Logistic_Regression.ipynb
│   ├── BRCA_RNAseq_Stage4b_SVM.ipynb
│   ├── stage3_output/
│   │   └── rq1_split_membership.csv   ← the shared train/test split (IS on GitHub)
│   ├── cleaned_output/    ← created by Stage 1 (local only)
│   └── stage4_output/ …   ← created by the other Stages (local only)
├── results/
│   └── figures/           figures for the slides
├── presentation/          slides
└── src/                   shared helper code
```

### What is on GitHub and what is not

| On GitHub | Only on your computer |
|---|---|
| Notebooks (code **and** their outputs) | `dataset.csv`, `outcome.csv` (128 MB, too big) |
| The split file `rq1_split_membership.csv` | Everything in `notebooks/*_output/` except the split file |
| Figures in `results/figures/` | Saved models (`*.joblib`) |
| README, guide, `environment.yml` | `.vscode/`, `.DS_Store` |

This is controlled by `.gitignore`. All `.csv` files are ignored automatically, so you can't upload data by accident. The one exception is the split file.

---

## 2. First-time setup (once per computer)

```bash
git clone https://github.com/jmakwana03/JaminMakwana.git
cd JaminMakwana
conda env create -f environment.yml
conda activate myenv
```

Then:
1. Copy `dataset.csv` and `outcome.csv` (from Moodle / our shared folder) into `data/raw/`.
2. In VS Code, open the `JaminMakwana` folder, and select the kernel **myenv** in each notebook (top right, "Select Kernel").
3. Run **Stage 1** once. It creates `notebooks/cleaned_output/`.
4. Run **Stage 3** once. It recreates the split. Because the seed is fixed (42), the file is identical to the one on GitHub, so `git status` shows no change. If it *does* show a change to `rq1_split_membership.csv`, **don't commit it** and tell the group.

5. **Check that you're on the shared base.** From the repo root (`JaminMakwana/`) run:
   ```bash
   python src/verify_setup.py          # quick (~10 s)
   python src/verify_setup.py --full   # also re-computes the Stage 4 / 4b CV scores (~1 min)
   ```
   Every line must say `OK`. If anything says `FAIL`, don't start modelling; tell the group.

Now every later notebook (Stage 4, 4b, …) finds its inputs.

### Shared helper module

New notebooks (Stage 5 onward) don't copy the loading code. They start with:
```python
import sys; sys.path.append('..')
from src.project_utils import *

X_train, y_train = load_train()   # the 656 training tumours of the Stage 3 split
CV = get_cv()                     # the same 5 folds as Stage 4 / 4b
```
What else is in it (`pam50_genes`, `base_steps`, `save_stage`, `SUBTYPE_COLORS`, …) is documented at the top of `src/project_utils.py`. `load_test()` exists too, but **only Stage 6 may call it**.

> VS Code runs a notebook from the folder it is in (`notebooks/`). That's why the output folders appear inside `notebooks/`.

---

## 3. The daily workflow

### Short version

```bash
git checkout main
git pull                              # 1. get the latest version
git checkout -b my-topic              # 2. own branch for your task
# ... work, save ...
git status                            # 3. check what changed
git add notebooks/MyNotebook.ipynb    # 4. add only the files you mean
git commit -m "Short description"     # 5. save a snapshot
git push -u origin my-topic           # 6. upload the branch
# 7. on GitHub: open a pull request into main, merge it
```

### Why branches?

`main` is the version everyone relies on. If you work directly on `main` and push something half-finished, everybody gets it on their next `git pull`. On a branch you can work in peace; it reaches `main` only when you merge it.

```
main         ●────●────────────●──────   (stable, everyone pulls from here)
                   \          /
my-topic            ●──●──●──            (your work)
                              ↑ pull request + merge
```

### Step by step

**1. Pull before you start.** Always begin with the latest `main`:
```bash
git checkout main
git pull
```

**2. Make a branch** with a short, clear name, e.g. `stage5-random-forest`, `rq3-clustering`, `slides-results`:
```bash
git checkout -b stage5-random-forest
```

**3. Check what changed:**
```bash
git status
```
Only files you intentionally changed should appear. CSVs and output folders should **not** appear (the `.gitignore` hides them).

**4–5. Commit.** Add specific files rather than `git add .`, so nothing unexpected sneaks in:
```bash
git add notebooks/BRCA_RNAseq_Stage5_Random_Forest.ipynb
git commit -m "Add Stage 5 random forest notebook"
```
Commit often, with messages that say *what* you did.

**6. Push the branch:**
```bash
git push -u origin stage5-random-forest
```
(The `-u` is only needed the first time; afterwards `git push` is enough.)

**7. Pull request (PR).** On GitHub you'll see a yellow banner "*stage5-random-forest had recent pushes*" → **Compare & pull request**.
- base: `main`, compare: your branch
- write 1–2 sentences on what you did → **Create pull request**
- ideally one teammate has a quick look → **Merge pull request** → **Delete branch**

After merging, everyone runs `git checkout main` and `git pull`.

### The same in VS Code (no terminal)

| Action | Where |
|---|---|
| See current branch / switch branch | branch name in the **bottom-left corner** → pick a branch |
| New branch | bottom-left branch name → **Create new branch** |
| Pull / push | **Source Control** view (left sidebar) → **⋯** → Pull / Push, or the **Sync** button |
| Commit | Source Control view → **+** next to a file (= `git add`) → type message → **Commit** |
| Get a teammate's new branch | Source Control → **⋯** → **Fetch**, then switch branch bottom-left |

---

## 4. Rules for notebooks

Notebooks are big JSON files. Git can merge ordinary code line by line, but two people editing the **same notebook** at the same time almost always ends in a conflict that is painful to fix.

1. **One notebook = one person at a time.** Tell the group chat which notebook you're working on.
2. **New task → new notebook** (e.g. `BRCA_RNAseq_Stage5_Random_Forest.ipynb`), instead of adding sections to someone else's.
3. **Run all cells before committing** (Run All), so the saved outputs match the code.
4. GitHub may say *"Diff is too big to render"* for notebooks with plots. That's normal; click **⋯ → View file** to see the notebook.
5. Keep the naming: `BRCA_RNAseq_Stage<N>_<Topic>.ipynb`.

---

## 5. Project rules (methodology)

| Rule | Why |
|---|---|
| Never create a new train/test split; always load `stage3_output/rq1_split_membership.csv` | All models must be compared on the same tumours |
| Use `StratifiedKFold(n_splits=5, shuffle=True, random_state=42)` for all tuning | Same CV folds → fair model comparison |
| Imputation, scaling and feature selection go **inside** a `Pipeline` | Otherwise information leaks from validation/test data into training |
| The 165 test tumours are used **only in Stage 6, once** | Otherwise the final score is too optimistic |
| Main metric: macro-F1 | Classes are unbalanced (Her2 only 8 %) |

---

## 6. Common problems

| Message / problem | What to do |
|---|---|
| `FileNotFoundError: dataset.csv` | Put the CSVs in `data/raw/`, and open the repo folder (not a parent folder) in VS Code |
| `Missing required file: cleaned_output/...` | Run Stage 1 (and Stage 3) first |
| `Your local changes would be overwritten by merge/checkout` | Commit your changes first (`git add` + `git commit`), or stash them: `git stash`, then later `git stash pop` |
| `rejected ... fetch first` when pushing | Someone pushed in the meantime: `git pull`, then `git push` again |
| `CONFLICT (content): Merge conflict in ...ipynb` | Don't try to edit the JSON. Keep one version: `git checkout --theirs <file>` (their version) or `--ours` (yours), then `git add <file>` and `git commit`. Ask in the chat if unsure. |
| I'm on the wrong branch | bottom-left in VS Code, or `git branch` (shows current) and `git checkout <name>` |
| A CSV shows up in `git status` | Don't commit it. Check it's not in a folder that is excluded from `.gitignore` |
| Kernel not found / packages missing | `conda activate myenv`, then select **myenv** as the notebook kernel |

---

## 7. Useful commands

| Command | Does |
|---|---|
| `git status` | What changed, which branch am I on |
| `git pull` | Download and merge the latest version of the current branch |
| `git fetch` | Download info about new branches (without changing your files) |
| `git branch -a` | List all branches (local and on GitHub) |
| `git checkout <branch>` | Switch branch |
| `git checkout -b <branch>` | Create a new branch and switch to it |
| `git log --oneline -10` | Last 10 commits |
| `git diff` | Exact changes not yet committed |
| `git restore <file>` | Throw away your uncommitted changes to a file (careful: can't be undone) |
