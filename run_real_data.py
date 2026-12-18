"""Run the real-data steps in one go and print a summary.

  python run_real_data.py                                   ClinVar training plus the PBMC check
  python run_real_data.py --geo GSE2034                     also lists label fields of that series
  python run_real_data.py --geo GSE2034 --field "<field>" [--keep a,b]     also analyses that cohort

Every step is real data: NCBI ClinVar, the real PBMC cells in scanpy, and GEO series you name.
A step that fails (for example no internet) is reported and the next step still runs.
"""
import argparse, json, os, subprocess, sys, traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
summary = []


def step(name, fn):
    print(f"\n=== {name} ===")
    try:
        status, note = fn()
    except SystemExit as e:
        status, note = "FAILED", str(e)
    except subprocess.CalledProcessError:
        status, note = "FAILED", "see the message printed just above"
    except Exception as e:
        if os.environ.get("DEBUG"):
            traceback.print_exc()
        status, note = "FAILED", f"{type(e).__name__}: {str(e)[:150]}"
    summary.append((name, status, note))


def clinvar():
    import train_variant_model as t
    t.main()
    m = json.load(open(os.path.join(HERE, "metrics.json")))
    note = f"held-out ROC AUC {m['roc_auc']:.3f}, PR AUC {m['pr_auc']:.3f}, consequence-only baseline {m['roc_auc_consequence_only_baseline']:.3f}"
    if m.get("roc_auc_missense") is not None:
        note += f"; missense variants only {m['roc_auc_missense']:.3f}"
    if m["roc_auc"] < 0.6:
        return "CHECK", note + ". This is unexpectedly low; the parsing may be wrong, send me the output."
    if m["roc_auc"] <= m["roc_auc_consequence_only_baseline"]:
        note += ". The frequency features added nothing over consequence alone."
    return "OK", note


def pbmc():
    try:
        import verify_biomarker_real as v
    except ImportError:
        return "SKIPPED", "pip install scanpy to run this check"
    try:
        checks = v.run()
    except ImportError:
        return "SKIPPED", "pip install scanpy to run this check"
    for n, ok, d in checks:
        print(("PASS  " if ok else "FAIL  ") + n + f"  ({d})")
    bad = [n for n, ok, _ in checks if not ok]
    return ("OK", f"{len(checks)} of {len(checks)} checks passed") if not bad else ("FAILED", f"{len(bad)} check(s) failed")


def geo(acc, field, keep):
    if not field:
        subprocess.run([sys.executable, os.path.join(HERE, "geo_import.py"), acc, "--list"], check=True)
        return "NEXT", "Pick a field that separates two groups, then re-run with --field"
    out = os.path.join(HERE, "data", acc)
    cmd = [sys.executable, os.path.join(HERE, "geo_import.py"), acc, "--field", field, "--out", out]
    if keep:
        cmd += ["--keep", keep]
    subprocess.run(cmd, check=True)
    import biomarker
    r = biomarker.analyze(open(os.path.join(out, "expression.csv"), "rb").read(), open(os.path.join(out, "labels.csv"), "rb").read())
    s, c = r["summary"], r["classifier"]
    print(json.dumps({"samples": s["n_samples"], "classes": s["classes"], "genes": s["n_genes"],
                      "fdr_below_0.05": s["significant_fdr_0_05"]}))
    print("Top genes:", ", ".join(d["gene"] for d in r["differential"][:10]))
    if "cv_auc_mean" in c:
        print(f"Cross-validated AUC {c['cv_auc_mean']:.3f} (folds {c['cv_auc_folds']})")
    return "OK", f"{s['n_samples']} samples, {s['significant_fdr_0_05']} genes at FDR below 0.05, files in {out}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--geo")
    ap.add_argument("--field")
    ap.add_argument("--keep")
    a = ap.parse_args()
    step("1. Train variant model on real ClinVar", clinvar)
    step("2. Biomarker module on real PBMC cells", pbmc)
    if a.geo:
        step(f"3. Real GEO cohort {a.geo}", lambda: geo(a.geo, a.field, a.keep))
    print("\n" + "=" * 60)
    for n, s, note in summary:
        print(f"{s:8} {n}\n         {note}")
    sys.exit(0 if all(s in ("OK", "NEXT") for _, s, _ in summary) else 1)


if __name__ == "__main__":
    main()
