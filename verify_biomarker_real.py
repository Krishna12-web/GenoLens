"""Check the biomarker module on REAL data with known biology.

Uses the 700 real PBMC cells that ship inside the scanpy package (cell types come from FACS-sorted
reference populations). Compares CD14+ monocytes with CD19+ B cells and requires the textbook
marker genes to come out on the right side. Single cells are not independent patients, so treat the
p-values as a sanity check, not as a clinical statistic.

  pip install scanpy
  python verify_biomarker_real.py
"""
import sys
import numpy as np, pandas as pd
import biomarker


def run():
    import scanpy as sc
    a = sc.datasets.pbmc68k_reduced()
    X = a.raw.X.toarray() if hasattr(a.raw.X, "toarray") else np.asarray(a.raw.X)
    df = pd.DataFrame(X.T, index=a.raw.var_names, columns=a.obs_names)
    lab = a.obs["bulk_labels"].astype(str)
    keep = lab.isin(["CD14+ Monocyte", "CD19+ B"]).values
    e = df.loc[:, keep]
    l = pd.DataFrame({"sample": e.columns, "label": lab[keep].values})
    r = biomarker.analyze(e.to_csv().encode(), l.to_csv(index=False).encode())
    d = r["differential"]
    top = {x["gene"]: x["log2fc"] for x in d[:50]}
    checks = []
    # log2fc is "CD19+ B" minus "CD14+ Monocyte": B markers positive, monocyte markers negative
    for g in ("CD79A", "MS4A1"):
        checks.append((f"B cell marker {g} in top 50, higher in B cells", top.get(g, -1) > 0, f"log2fc {top.get(g)}"))
    for g in ("LYZ", "CST3", "FCN1"):
        checks.append((f"Monocyte marker {g} in top 50, higher in monocytes", top.get(g, 1) < 0, f"log2fc {top.get(g)}"))
    auc = r["classifier"]["cv_auc_mean"]
    checks.append(("Cross-validated AUC above 0.95 (an easy task, so this only guards against breakage)", auc > 0.95, f"AUC {auc:.3f}"))
    return checks


def main():
    try:
        checks = run()
    except ImportError:
        sys.exit("This check needs scanpy: pip install scanpy")
    for name, ok, detail in checks:
        print(("PASS  " if ok else "FAIL  ") + name + f"  ({detail})")
    ok = all(c[1] for c in checks)
    print("\nREAL DATA CHECK PASSED" if ok else "\nREAL DATA CHECK FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
