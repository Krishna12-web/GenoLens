"""Train a variant pathogenicity classifier on real ClinVar data.

Run:  python train_variant_model.py
Needs: pip install scikit-learn pandas numpy joblib requests

Data: NCBI ClinVar GRCh38 VCF (downloaded, about 180 MB). Nothing is simulated.
Label: Pathogenic / Likely pathogenic = 1, Benign / Likely benign = 0.
Uncertain and conflicting records are dropped.
Features: molecular consequence, variant type, allele frequencies
(ESP, ExAC, 1000 Genomes), ref/alt length. Review status is NOT used,
since it would leak the label. Train/test split is by gene so the model
is tested on genes it has never seen.
"""
import gzip, json, math, os, sys
import numpy as np, pandas as pd, joblib, requests
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.model_selection import GroupShuffleSplit
from sklearn.preprocessing import OrdinalEncoder

URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
VCF = "clinvar.vcf.gz"
POS = {"Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"}
NEG = {"Benign", "Likely_benign", "Benign/Likely_benign"}
OK_REVIEW = ("criteria_provided", "reviewed_by_expert_panel", "practice_guideline")


def download(path=VCF):
    if os.path.exists(path):
        return
    part = path + ".part"
    with requests.get(URL, stream=True, timeout=60) as r:
        r.raise_for_status()
        with open(part, "wb") as f:
            for chunk in r.iter_content(1 << 20):
                f.write(chunk)
    os.replace(part, path)   # only a complete download gets the final name


def parse_info(info):
    d = {}
    for kv in info.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k] = v
    return d


def parse_line(line):
    """Return a feature dict for one ClinVar VCF line, or None to skip it."""
    f = line.rstrip("\n").split("\t")
    if len(f) < 8:
        return None
    ref, alt = f[3], f[4]
    if "," in alt:
        return None
    d = parse_info(f[7])
    sig = d.get("CLNSIG")
    if sig in POS:
        y = 1
    elif sig in NEG:
        y = 0
    else:
        return None
    rev = d.get("CLNREVSTAT", "")
    if rev.startswith("no_") or not any(rev.startswith(t) for t in OK_REVIEW):
        return None
    gene = d.get("GENEINFO", "").split(":")[0].split("|")[0]
    if not gene:
        return None
    mc = d.get("MC", "")
    conseq = mc.split(",")[0].split("|")[-1] if mc else "unknown"
    vtype = "snv" if len(ref) == 1 and len(alt) == 1 else (
        "ins" if len(alt) > len(ref) else "del" if len(alt) < len(ref) else "mnv")

    def af(k):
        try:
            return float(d[k])
        except (KeyError, ValueError):
            return np.nan

    return {"gene": gene, "y": y, "conseq": conseq, "vtype": vtype,
            "af_esp": af("AF_ESP"), "af_exac": af("AF_EXAC"), "af_tgp": af("AF_TGP"),
            "len_diff": len(alt) - len(ref)}


def load(path=VCF):
    rows = []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            r = parse_line(line)
            if r:
                rows.append(r)
    return pd.DataFrame(rows)


def main():
    download()
    df = load()
    print(f"{len(df)} labeled variants, {df.y.mean():.1%} pathogenic, {df.gene.nunique()} genes")
    cat, num = ["conseq", "vtype"], ["af_esp", "af_exac", "af_tgp", "len_diff"]
    enc = OrdinalEncoder(handle_unknown="use_encoded_value", unknown_value=-1)
    X = pd.concat([pd.DataFrame(enc.fit_transform(df[cat]), columns=cat), df[num].reset_index(drop=True)], axis=1)
    tr, te = next(GroupShuffleSplit(n_splits=1, test_size=0.2, random_state=42).split(X, df.y, df.gene))
    model = HistGradientBoostingClassifier(categorical_features=[0, 1], max_iter=300,
                                           learning_rate=0.08, random_state=42)
    model.fit(X.iloc[tr], df.y.iloc[tr])
    p = model.predict_proba(X.iloc[te])[:, 1]
    base = HistGradientBoostingClassifier(categorical_features=[0], max_iter=100, random_state=42)
    base.fit(X.iloc[tr][["conseq"]], df.y.iloc[tr])
    pb = base.predict_proba(X.iloc[te][["conseq"]])[:, 1]
    te_df = df.iloc[te].reset_index(drop=True)
    by = []
    for c, g in te_df.groupby("conseq"):
        yy = g.y.values
        if len(g) >= 200 and 0 < yy.sum() < len(yy):
            by.append({"consequence": c, "n": int(len(g)), "pathogenic_fraction": round(float(yy.mean()), 3),
                       "roc_auc": float(roc_auc_score(yy, p[g.index.values]))})
    by = sorted(by, key=lambda r: -r["n"])[:15]
    mis = next((r for r in by if r["consequence"] == "missense_variant"), None)
    m = {"n_train": int(len(tr)), "n_test": int(len(te)),
         "roc_auc": float(roc_auc_score(df.y.iloc[te], p)),
         "pr_auc": float(average_precision_score(df.y.iloc[te], p)),
         "roc_auc_consequence_only_baseline": float(roc_auc_score(df.y.iloc[te], pb)),
         "roc_auc_missense": mis["roc_auc"] if mis else None,
         "by_consequence": by, "split": "held-out genes"}
    print(json.dumps({k: v for k, v in m.items() if k != "by_consequence"}, indent=2))
    print("\nHeld-out AUC within each consequence type (the honest measure, since type alone is a strong clue):")
    for r in by:
        print(f"  {r['consequence']:<36} n={r['n']:>7}  pathogenic={r['pathogenic_fraction']:.1%}  AUC={r['roc_auc']:.3f}")
    joblib.dump({"model": model, "encoder": enc, "cat": cat, "num": num}, "variant_model.joblib")
    json.dump(m, open("metrics.json", "w"), indent=2)


if __name__ == "__main__":
    main()
