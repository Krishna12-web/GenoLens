"""Biomarker discovery: differential expression plus cross-validated sparse classifier."""
import io
import os
import warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


warnings.filterwarnings("ignore", category=FutureWarning, module="sklearn")
warnings.filterwarnings("ignore", category=RuntimeWarning, module="sklearn")
warnings.filterwarnings("ignore", category=UserWarning, module=r"sklearn\.feature_selection.*")


class InputError(ValueError):
    pass


def _positive_limit(name, default):
    try:
        value = int(os.environ.get(name, default))
    except ValueError as exc:
        raise RuntimeError(f"{name} must be a positive integer.") from exc
    if value < 1:
        raise RuntimeError(f"{name} must be a positive integer.")
    return value


MAX_SAMPLES = _positive_limit("MAX_SAMPLES", 2000)
MAX_GENES = _positive_limit("MAX_GENES", 80000)


def _read(b, **kw):
    try:
        return pd.read_csv(io.BytesIO(b), sep=None, engine="python", **kw)
    except Exception as e:
        raise InputError(f"Could not read the file as CSV or TSV: {e}")


def load_inputs(expr_bytes, labels_bytes, max_samples=MAX_SAMPLES, max_genes=MAX_GENES):
    expr = _read(expr_bytes, index_col=0)
    lab = _read(labels_bytes)
    if expr.shape[0] > max_genes:
        raise InputError(f"Expression matrix exceeds the limit of {max_genes} genes.")
    if lab.shape[1] < 2:
        raise InputError("The labels file needs two columns: sample and label.")
    lab = lab.iloc[:, :2]
    lab.columns = ["sample", "label"]
    lab = lab.dropna()
    lab["sample"] = lab["sample"].astype(str).str.strip()
    lab = lab.drop_duplicates("sample").set_index("sample")["label"].astype(str).str.strip()
    expr.columns = expr.columns.astype(str).str.strip()
    expr.index = expr.index.astype(str).str.strip()
    shared = [c for c in expr.columns if c in lab.index]
    if len(shared) > max_samples:
        raise InputError(f"Analysis exceeds the limit of {max_samples} samples.")
    if len(shared) < 6:
        raise InputError(
            f"Only {len(shared)} sample names match between the expression columns and the labels file. "
            "Expression must have genes as rows and samples as columns; sample names must match the labels file.")
    expr = expr[shared].apply(pd.to_numeric, errors="coerce")
    expr = expr.groupby(level=0).mean()
    y = lab.loc[shared]
    classes = sorted(y.unique())
    if len(classes) != 2:
        raise InputError(f"Labels must contain exactly two classes, found {len(classes)}: {classes[:6]}")
    if y.value_counts().min() < 3:
        raise InputError("Each class needs at least 3 samples.")
    return expr, y, classes


def clean(expr):
    notes = []
    keep = expr.isna().mean(axis=1) <= 0.2
    if (~keep).sum():
        notes.append(f"Removed {int((~keep).sum())} genes with more than 20% missing values.")
    expr = expr[keep]
    med = expr.median(axis=1)
    expr = expr.apply(lambda col: col.fillna(med))
    if expr.values.min() >= 0 and expr.values.max() > 100:
        expr = np.log2(expr + 1)
        notes.append("Values looked like raw counts or intensities, so log2(x + 1) was applied.")
    else:
        notes.append("Values were used as given, assumed to be already log-scale.")
    nz = expr.var(axis=1) > 0
    if (~nz).sum():
        notes.append(f"Removed {int((~nz).sum())} genes with zero variance.")
    return expr[nz], notes


def bh(p):
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1.0)
    return out


def differential(expr, y, classes):
    a = expr.loc[:, (y == classes[1]).values].values
    b = expr.loc[:, (y == classes[0]).values].values
    _, p = stats.ttest_ind(a, b, axis=1, equal_var=False)
    p = np.nan_to_num(p, nan=1.0)
    return pd.DataFrame({"gene": expr.index, "log2fc": a.mean(1) - b.mean(1),
                         "p": p, "fdr": bh(p)}).sort_values(["fdr", "p"])


def _model(n_genes):
    return make_pipeline(
        StandardScaler(), SelectKBest(f_classif, k=min(500, n_genes)),
        LogisticRegressionCV(penalty="l1", solver="liblinear", Cs=10, cv=3,
                             scoring="roc_auc", max_iter=2000))


def _selected(pipe, genes):
    mask = pipe[1].get_support()
    coef = pipe[2].coef_[0]
    names = np.asarray(genes)[mask]
    return {str(g): float(c) for g, c in zip(names, coef) if c != 0}


def classifier(expr, y, classes):
    yb = (y.values == classes[1]).astype(int)
    if min(np.bincount(yb)) < 6:
        return {"skipped": "The classifier needs at least 6 samples in each class."}
    X, genes = expr.T.values, list(expr.index)
    k = min(5, int(min(np.bincount(yb))))
    aucs, freq = [], {}
    for tr, te in StratifiedKFold(k, shuffle=True, random_state=0).split(X, yb):
        m = _model(len(genes)).fit(X[tr], yb[tr])
        aucs.append(float(roc_auc_score(yb[te], m.predict_proba(X[te])[:, 1])))
        for g in _selected(m, genes):
            freq[g] = freq.get(g, 0) + 1
    final = _selected(_model(len(genes)).fit(X, yb), genes)
    rows = sorted(final.items(), key=lambda kv: -abs(kv[1]))
    return {"cv_folds": k, "cv_auc_mean": float(np.mean(aucs)), "cv_auc_std": float(np.std(aucs)),
            "cv_auc_folds": [round(a, 3) for a in aucs],
            "note": "Gene selection and tuning happen inside each training fold, so the AUC is not inflated by selection.",
            "genes": [{"gene": g, "coef": round(c, 4), "folds_selected": freq.get(g, 0)} for g, c in rows[:50]],
            "n_genes_selected": len(final)}


def analyze(expr_bytes, labels_bytes, max_samples=MAX_SAMPLES, max_genes=MAX_GENES):
    expr, y, classes = load_inputs(
        expr_bytes, labels_bytes, max_samples=max_samples, max_genes=max_genes
    )
    expr, notes = clean(expr)
    if expr.shape[0] < 10:
        raise InputError("Fewer than 10 usable genes remain after cleaning.")
    de = differential(expr, y, classes)
    counts = y.value_counts()
    top = de.head(50)
    vol = de.head(10000)
    return {
        "summary": {"n_samples": int(len(y)), "n_genes": int(expr.shape[0]),
                    "classes": {c: int(counts[c]) for c in classes},
                    "direction": f"log2 fold change is {classes[1]} minus {classes[0]}",
                    "significant_fdr_0_05": int((de.fdr < 0.05).sum()), "notes": notes},
        "volcano": [[g, round(float(l), 4), round(float(-np.log10(max(f, 1e-300))), 3)]
                    for g, l, f in zip(vol.gene, vol.log2fc, vol.fdr)],
        "differential": [{"gene": r.gene, "log2fc": round(float(r.log2fc), 4),
                          "p": float(r.p), "fdr": float(r.fdr)} for r in top.itertuples()],
        "classifier": classifier(expr, y, classes),
    }
