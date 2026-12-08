"""Shared helpers for the TCGA-BRCA group project (FoDS AS26, Project 2).

Every model notebook from Stage 5 onward imports this module, so that all models use
exactly the same data, split, CV folds, preprocessing, PAM50 genes and colours.

Usage in a notebook inside notebooks/:

    import sys; sys.path.append('..')
    from src.project_utils import *

    X_train, y_train = load_train()
    CV = get_cv()

The values here reproduce Stages 1-4b exactly; run `python src/verify_setup.py` to check.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
from sklearn.feature_selection import VarianceThreshold
from sklearn.impute import SimpleImputer
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

__all__ = [
    "SEED", "CLASSES", "PAM50_ALL", "SUBTYPE_COLORS", "REPO_ROOT", "DATA_DIR",
    "load_train", "load_test", "load_all_labelled", "pam50_genes", "get_cv", "base_steps", "save_stage",
]

# ----------------------------------------------------------------------------- constants
SEED = 42                                   # used for the Stage 3 split, the CV folds and every model
CLASSES = ["LumA", "LumB", "Basal", "Her2"]   # fixed order for tables and confusion matrices

# Official PAM50 gene symbols (ORC6L is the old name of ORC6; both are listed).
# 6 of them are not in our data (CDH3, CENPF, EGFR, EXO1, KIF2C, MELK) -> pam50_genes() returns 44.
PAM50_ALL = (
    "ACTR3B ANLN BAG1 BCL2 BIRC5 BLVRA CCNB1 CCNE1 CDC20 CDC6 CDH3 CENPF CEP55 CXXC5 EGFR "
    "ERBB2 ESR1 EXO1 FGFR4 FOXA1 FOXC1 GPR160 GRB7 KIF2C KRT14 KRT17 KRT5 MAPT MDM2 MELK "
    "MIA MKI67 MLPH MMP11 MYBL2 MYC NAT1 NDC80 NUF2 ORC6L ORC6 PGR PHGDH PTTG1 RRM2 SFRP1 "
    "SLC39A6 TMEM45B TYMS UBE2C UBE2T"
).split()

# One colour per subtype for ALL figures (same as Stage 4b).
SUBTYPE_COLORS = {"LumA": "#1f77b4", "LumB": "#17becf", "Basal": "#d62728", "Her2": "#ff7f0e"}

# ----------------------------------------------------------------------------- paths
REPO_ROOT = Path(__file__).resolve().parents[1]
# The Stage notebooks run inside notebooks/, so their output folders live there.
DATA_DIR = REPO_ROOT / "notebooks"

_N_GENES = 16172          # after Stage 1 cleaning
_N_TRAIN, _N_TEST = 656, 165


def _load_checked(base: Path | str | None = None) -> tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    """Load the Stage 1 data and the Stage 3 split file, with the Stage 4 checks."""
    base = Path(base) if base is not None else DATA_DIR
    x_file = base / "cleaned_output" / "expression_supervised_4class.csv"
    y_file = base / "cleaned_output" / "labels_supervised_4class.csv"
    split_file = base / "stage3_output" / "rq1_split_membership.csv"
    for p in (x_file, y_file):
        if not p.exists():
            raise FileNotFoundError(f"Missing {p}. Run the Stage 1 notebook first (see GITHUB_GUIDE.md).")
    if not split_file.exists():
        raise FileNotFoundError(f"Missing {split_file}. It is in Git: run `git pull`.")

    X_all = pd.read_csv(x_file, index_col=0)
    y_table = pd.read_csv(y_file, index_col=0)
    assert y_table.shape[1] == 1, "Expected exactly one label column"
    y_all = y_table.iloc[:, 0].rename("BRCA_subtype")
    membership = pd.read_csv(split_file)

    # Same checks as Stage 4
    assert X_all.shape == (_N_TRAIN + _N_TEST, _N_GENES), f"Unexpected Stage 1 shape {X_all.shape}"
    assert X_all.index.is_unique and X_all.columns.is_unique
    assert X_all.index.equals(y_all.index), "Expression and label sample IDs/order differ"
    assert set(membership.sample_id) == set(X_all.index), "Split file does not match the cleaned data"
    assert (membership.set_index("sample_id").loc[y_all.index, "BRCA_subtype"].to_numpy()
            == y_all.to_numpy()).all(), "Labels in the split file differ from the cleaned labels"

    return X_all, y_all, membership


def _load_split(part: str, base: Path | str | None = None) -> tuple[pd.DataFrame, pd.Series]:
    X_all, y_all, membership = _load_checked(base)
    ids = membership.loc[membership["split"].eq(part), "sample_id"].tolist()
    expected = _N_TRAIN if part == "train" else _N_TEST
    assert len(ids) == expected, f"Expected {expected} {part} samples, got {len(ids)}"
    return X_all.loc[ids].copy(), y_all.loc[ids].copy()


def load_train(base: Path | str | None = None) -> tuple[pd.DataFrame, pd.Series]:
    """The 656 training tumours (Stage 3 split), in the same order as Stage 4/4b."""
    X, y = _load_split("train", base)
    assert set(y.unique()) == set(CLASSES)
    return X, y


def load_test(base: Path | str | None = None) -> tuple[pd.DataFrame, pd.Series]:
    """The 165 held-out test tumours. ONLY to be used in Stage 6, once all models are frozen."""
    return _load_split("test", base)


def load_all_labelled(base: Path | str | None = None) -> tuple[pd.DataFrame, pd.Series]:
    """All 821 labelled tumours (training + test), with the same checks.

    For UNSUPERVISED analyses only (RQ3 clustering): the labels may only be used AFTER
    clustering, to compare clusters with subtypes. Never use this for supervised training.
    """
    X_all, y_all, _ = _load_checked(base)
    return X_all.copy(), y_all.copy()


def pam50_genes(columns) -> list[str]:
    """PAM50 genes that are present in the given gene columns (44 for our data)."""
    cols = set(columns)
    return [g for g in PAM50_ALL if g in cols]


def get_cv() -> StratifiedKFold:
    """The CV folds used for ALL tuning and model comparisons (identical to Stage 4/4b)."""
    return StratifiedKFold(n_splits=5, shuffle=True, random_state=SEED)


def base_steps(scale: bool = True) -> list[tuple]:
    """First pipeline steps, identical to Stage 4/4b: median imputation -> zero-variance filter -> (scaling).

    Add your model (and optional selection / PCA) after these steps, e.g.
        Pipeline(base_steps() + [('select', SelectKBest(f_classif, k=1000)), ('classifier', model)])
    Use scale=False for tree models (scaling changes nothing for them).
    """
    steps = [
        ("imputer", SimpleImputer(strategy="median", keep_empty_features=True)),
        ("variance", VarianceThreshold(threshold=0.0)),
    ]
    if scale:
        steps.append(("scaler", StandardScaler()))
    return steps


def save_stage(stage: str, pipeline, summary: dict, name: str = "model") -> Path:
    """Save a fitted pipeline (.joblib) and its protocol (.json) in notebooks/<stage>_output/.

    Example: save_stage('stage5', final_rf, {'cv_macro_f1': 0.91, ...}, name='random_forest')
    """
    import joblib
    out = DATA_DIR / f"{stage}_output"
    out.mkdir(parents=True, exist_ok=True)
    joblib.dump(pipeline, out / f"{name}_fitted_training_pipeline.joblib")
    (out / f"{name}_protocol.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    return out
