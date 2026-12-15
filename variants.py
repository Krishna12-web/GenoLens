"""Score variants from a VCF using the model trained by train_variant_model.py.

Reads consequence and allele frequency from ClinVar style tags (MC, AF_ESP, AF_EXAC, AF_TGP),
from VEP output (CSQ) or from SnpEff output (ANN), so VCFs from the Nextflow pipeline work.
"""
import gzip, io, json, os, re
import joblib, numpy as np, pandas as pd
from train_variant_model import parse_info

HERE = os.path.dirname(os.path.abspath(__file__))
MODEL_PATH = os.environ.get("VARIANT_MODEL", os.path.join(HERE, "variant_model.joblib"))
METRICS_PATH = os.environ.get("VARIANT_METRICS", os.path.join(HERE, "metrics.json"))
MAX_VARIANTS = 50000

# Most to least severe, used to pick one consequence when a variant has several.
SEVERITY = ["transcript_ablation", "splice_acceptor_variant", "splice_donor_variant", "stop_gained",
            "frameshift_variant", "stop_lost", "start_lost", "transcript_amplification", "inframe_insertion",
            "inframe_deletion", "missense_variant", "protein_altering_variant", "splice_region_variant",
            "incomplete_terminal_codon_variant", "start_retained_variant", "stop_retained_variant",
            "synonymous_variant", "coding_sequence_variant", "mature_miRNA_variant", "5_prime_UTR_variant",
            "3_prime_UTR_variant", "non_coding_transcript_exon_variant", "intron_variant",
            "NMD_transcript_variant", "non_coding_transcript_variant", "upstream_gene_variant",
            "downstream_gene_variant", "intergenic_variant"]
RANK = {t: i for i, t in enumerate(SEVERITY)}
# VEP/SnpEff names that ClinVar's MC tag spells differently, so they match the training data.
TO_CLINVAR = {"stop_gained": "nonsense", "start_lost": "initiator_codon_variant",
              "non_coding_transcript_exon_variant": "non-coding_transcript_variant",
              "upstream_gene_variant": "2KB_upstream_variant", "downstream_gene_variant": "500B_downstream_variant"}


class ModelMissing(RuntimeError):
    pass


def model_info():
    if not os.path.exists(MODEL_PATH):
        return {"trained": False}
    info = {"trained": True}
    if os.path.exists(METRICS_PATH):
        info["metrics"] = json.load(open(METRICS_PATH))
    return info


def worst(terms):
    terms = [t for t in terms if t]
    if not terms:
        return None
    best = min(terms, key=lambda t: RANK.get(t, len(SEVERITY)))
    return TO_CLINVAR.get(best, best)


def csq_format(header_lines):
    for line in header_lines:
        m = re.match(r'##INFO=<ID=CSQ,.*?Format: ?([^">]+)', line)
        if m:
            return [x.strip() for x in m.group(1).split("|")]
    return None


def from_csq(info, alt, n_alts, fmt):
    if "CSQ" not in info or not fmt:
        return None
    ix = {k: i for i, k in enumerate(fmt)}
    recs = [r.split("|") for r in info["CSQ"].split(",")]
    if n_alts > 1 and "Allele" in ix:
        recs = [r for r in recs if len(r) > ix["Allele"] and r[ix["Allele"]] == alt]
    if not recs or "Consequence" not in ix:
        return None

    def get(r, k):
        return r[ix[k]] if k in ix and ix[k] < len(r) else ""

    def num(*keys):
        for k in keys:
            for r in recs:
                try:
                    return float(get(r, k))
                except ValueError:
                    pass
        return np.nan

    return {"conseq": worst([t for r in recs for t in get(r, "Consequence").split("&")]),
            "gene": next((get(r, "SYMBOL") for r in recs if get(r, "SYMBOL")), ""),
            "af_tgp": num("AF"), "af_exac": num("gnomADe_AF", "gnomAD_AF", "gnomADg_AF")}


def from_ann(info, alt, n_alts):
    # SnpEff fixed order: Allele | Annotation | Impact | Gene_Name | ...
    if "ANN" not in info:
        return None
    recs = [r.split("|") for r in info["ANN"].split(",")]
    if n_alts > 1:
        recs = [r for r in recs if r[0] == alt]
    recs = [r for r in recs if len(r) > 3]
    if not recs:
        return None
    return {"conseq": worst([t for r in recs for t in r[1].split("&")]),
            "gene": next((r[3] for r in recs if r[3]), "")}


def _lines(data):
    src = gzip.GzipFile(fileobj=io.BytesIO(data)) if data[:2] == b"\x1f\x8b" else io.BytesIO(data)
    for raw in src:                      # streamed, so a large file is never decompressed all at once
        yield raw.decode("utf-8", "replace").rstrip("\r\n")


def parse_vcf(data):
    headers, fmt, fmt_ready, rows = [], None, False, []
    for line in _lines(data):
        if not line:
            continue
        if line.startswith("#"):
            if line.startswith("##INFO"):
                headers.append(line)
            continue
        if not fmt_ready:
            fmt, fmt_ready = csq_format(headers), True
        f = line.split("\t")
        if len(f) < 5:
            continue
        info = parse_info(f[7]) if len(f) > 7 else {}
        alts = [a for a in f[4].split(",") if a not in ("*", ".")]
        mc = info.get("MC", "")
        for alt in alts:
            ref = f[3]

            def af(k):
                try:
                    return float(info[k]) if len(alts) == 1 else np.nan
                except (KeyError, ValueError):
                    return np.nan

            ann = {} if mc else (from_csq(info, alt, len(alts), fmt) or from_ann(info, alt, len(alts)) or {})
            conseq = mc.split(",")[0].split("|")[-1] if mc else (ann.get("conseq") or "unknown")
            gene = info.get("GENEINFO", "").split(":")[0].split("|")[0] or ann.get("gene", "")
            tgp, exac = af("AF_TGP"), af("AF_EXAC")
            rows.append({
                "chrom": f[0], "pos": f[1], "ref": ref, "alt": alt, "gene": gene, "conseq": conseq,
                "annotated": conseq != "unknown",
                "vtype": "snv" if len(ref) == 1 and len(alt) == 1 else (
                    "ins" if len(alt) > len(ref) else "del" if len(alt) < len(ref) else "mnv"),
                "af_esp": af("AF_ESP"),
                "af_exac": exac if not np.isnan(exac) else ann.get("af_exac", np.nan),
                "af_tgp": tgp if not np.isnan(tgp) else ann.get("af_tgp", np.nan),
                "len_diff": len(alt) - len(ref)})
            if len(rows) >= MAX_VARIANTS:
                return pd.DataFrame(rows), True
    return pd.DataFrame(rows), False


def score(data):
    if not os.path.exists(MODEL_PATH):
        raise ModelMissing("No trained model found. Run train_variant_model.py first.")
    df, truncated = parse_vcf(data)
    if df.empty:
        raise ValueError("No variants found in the file.")
    m = joblib.load(MODEL_PATH)
    X = pd.concat([pd.DataFrame(m["encoder"].transform(df[m["cat"]]), columns=m["cat"]),
                   df[m["num"]].reset_index(drop=True)], axis=1)
    df["score"] = m["model"].predict_proba(X)[:, 1]
    df = df.sort_values("score", ascending=False)
    out = df.head(500).copy()
    out["score"] = out["score"].round(4)
    out["call"] = np.where(out.score >= 0.5, "likely pathogenic", "likely benign")
    out = out.replace({np.nan: None})
    return {"n_variants": int(len(df)), "truncated_at": MAX_VARIANTS if truncated else None,
            "n_without_consequence": int((~df.annotated).sum()),
            "variants": out[["chrom", "pos", "ref", "alt", "gene", "conseq", "score", "call", "annotated"]]
            .to_dict("records")}
