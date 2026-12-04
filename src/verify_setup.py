"""Check that your local setup matches the shared project base (Stages 1, 3, 4 and 4b).

Run from the repo root after Stage 1 has created notebooks/cleaned_output/:

    python src/verify_setup.py          # quick checks (~1 min)
    python src/verify_setup.py --full   # also re-computes the Stage 4 and 4b CV scores (~3-5 min)

Every line must say OK. If not, do NOT start modelling; tell the group.
"""
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
warnings.filterwarnings("ignore")

from sklearn import __version__ as sklearn_version
from sklearn.dummy import DummyClassifier
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_validate
from sklearn.pipeline import Pipeline
from sklearn.svm import SVC

from src.project_utils import CLASSES, base_steps, get_cv, load_train, pam50_genes

FULL = "--full" in sys.argv
ok = True


def check(name, got, expected, tol=None):
    global ok
    good = abs(got - expected) <= tol if tol is not None else got == expected
    ok &= bool(good)
    print(f"[{'OK ' if good else 'FAIL'}] {name}: got {got}, expected {expected}")


print("scikit-learn", sklearn_version)

# Stage 1 + 3: data and split
X, y = load_train()
check("Stage 3 training samples", X.shape[0], 656)
check("Stage 1 genes", X.shape[1], 16172)
check("Missing cells in training set (Stage 4 output)", int(X.isna().sum().sum()), 6)
check("Class counts LumA/LumB/Basal/Her2", y.value_counts().reindex(CLASSES).tolist(), [336, 153, 113, 54])
check("PAM50 genes present", len(pam50_genes(X.columns)), 44)

# CV folds: same validation sizes as Stage 4/4b
cv = get_cv()
check("Validation fold sizes", [len(v) for _, v in cv.split(X, y)], [132, 131, 131, 131, 131])

# Stage 4 baseline (identical in Stage 4 and 4b)
base = cross_validate(DummyClassifier(strategy="most_frequent"), X, y, cv=cv, scoring="f1_macro")["test_score"]
check("Majority baseline CV macro-F1 (Stage 4: 0.1694)", round(base.mean(), 4), 0.1694)

if FULL:
    lr = Pipeline(base_steps() + [("classifier", LogisticRegression(
        C=0.01, class_weight="balanced", max_iter=3000, random_state=42))])
    s = cross_validate(lr, X, y, cv=cv, scoring="f1_macro", n_jobs=2)["test_score"]
    check("Stage 4 LogReg, all genes, C=0.01, balanced (0.8911)", round(s.mean(), 4), 0.8911, tol=0.0005)

    lr_k = Pipeline(base_steps() + [("select", SelectKBest(f_classif, k=1100)), ("classifier", LogisticRegression(
        C=0.01, class_weight="balanced", max_iter=3000, random_state=42))])
    s = cross_validate(lr_k, X, y, cv=cv, scoring="f1_macro", n_jobs=2)["test_score"]
    check("Stage 4 LogReg, top-1100 ANOVA (0.9276)", round(s.mean(), 4), 0.9276, tol=0.0005)

    svm = Pipeline(base_steps() + [("classifier", SVC(kernel="linear", C=1e-4, class_weight="balanced"))])
    s = cross_validate(svm, X, y, cv=cv, scoring="f1_macro", n_jobs=2)["test_score"]
    check("Stage 4b linear SVM per fold", [round(float(v), 4) for v in s], [0.8897, 0.8866, 0.8852, 0.9383, 0.8991])

print("\nALL CHECKS PASSED - you are on the shared base." if ok else "\nSOME CHECKS FAILED - do not start modelling, tell the group.")
sys.exit(0 if ok else 1)
