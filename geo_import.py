"""Turn a GEO series matrix into expression.csv and labels.csv for the app.

  python geo_import.py GSE2034 --list
  python geo_import.py GSE2034 --field "<field name from --list>" --out data
  python geo_import.py GSE2034 --field "<field>" --keep "value1,value2"   # fields with more than two values
  python geo_import.py GSE2034 --field "<field>" --no-map                  # keep probe IDs

Needs internet. Probe IDs are converted to gene symbols using the platform annotation
from GEO. Probes that map to several genes use the first symbol; probes with no symbol
are dropped; the app averages probes that share a gene.
"""
import argparse, gzip, io, os, sys
import pandas as pd, requests


def stub(acc):
    """GEO groups records by dropping the last three digits: GSE2034 -> GSE2nnn, GPL96 -> GPLnnn."""
    return f"{acc[:3]}{acc[3:][:-3]}nnn"


def url(acc):
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub(acc)}/{acc}/matrix/{acc}_series_matrix.txt.gz"


def platform_urls(gpl):
    return [f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{stub(gpl)}/{gpl}/annot/{gpl}.annot.gz",
            f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=full"]


def platform_id(lines):
    ids = set()
    for line in lines:
        if line.startswith("!Series_platform_id"):
            ids.add(line.split("\t")[1].strip().strip('"'))
        elif line.startswith("!series_matrix_table_begin"):
            break
    return ids


def parse_platform(lines):
    """Read the table of a GEO platform file and return a probe -> gene symbol Series."""
    rows, in_t = [], False
    for line in lines:
        line = line.rstrip("\n")
        if line.startswith("!platform_table_begin"):
            in_t = True
        elif line.startswith("!platform_table_end"):
            break
        elif in_t:
            rows.append(line)
    if not rows:
        raise ValueError("no platform table found")
    t = pd.read_csv(io.StringIO("\n".join(rows)), sep="\t", dtype=str, quoting=3, on_bad_lines="skip")
    col = next((c for c in t.columns if c.strip().lower().replace("_", " ") in ("gene symbol", "symbol", "gene_symbol")), None)
    if col is None:
        raise ValueError(f"no gene symbol column; columns are {list(t.columns)[:15]}")
    sym = t.set_index(t.columns[0])[col].fillna("").str.split("///").str[0].str.strip()
    sym = sym[(sym != "") & (sym != "---")]
    return sym


def fetch_platform(gpl):
    tried = []
    for path in platform_urls(gpl):
        try:
            r = requests.get(path, timeout=300)
        except requests.RequestException as e:
            tried.append(f"{type(e).__name__} for {path}")
            continue
        if r.status_code != 200:
            tried.append(f"HTTP {r.status_code} for {path}")
            continue
        raw = gzip.decompress(r.content) if r.content[:2] == b"\x1f\x8b" else r.content
        try:
            return parse_platform(raw.decode("utf-8", "replace").splitlines())
        except ValueError as e:
            tried.append(f"{e} in {path}")
    raise SystemExit(f"Could not build a gene map for {gpl}.\n  " + "\n  ".join(tried)
                     + "\nRe-run with --no-map to keep probe IDs, and send me the lines above.")


def parse(lines):
    ids, chars, table, in_t = None, [], [], False
    for line in lines:
        line = line.rstrip("\n")
        if line.startswith("!series_matrix_table_begin"):
            in_t = True
        elif line.startswith("!series_matrix_table_end"):
            in_t = False
        elif in_t:
            table.append(line)
        elif line.startswith("!Sample_geo_accession"):
            ids = [v.strip('"') for v in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            chars.append([v.strip('"') for v in line.split("\t")[1:]])
    if ids is None or not table:
        raise SystemExit("This does not look like a GEO series matrix file.")
    fields = {}
    for i, row in enumerate(chars):
        keys = {v.split(":", 1)[0].strip().lower() for v in row if ":" in v}
        if len(keys) == 1:
            fields[keys.pop()] = [v.split(":", 1)[1].strip() if ":" in v else "" for v in row]
        else:
            fields[f"characteristics_{i}"] = row
    expr = pd.read_csv(io.StringIO("\n".join(table)), sep="\t", index_col=0, na_values=["null", "NA", ""])
    return ids, fields, expr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("accession")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--field")
    ap.add_argument("--out", default="data")
    ap.add_argument("--keep", help="comma separated label values to keep (use when a field has more than two values)")
    ap.add_argument("--no-map", action="store_true", help="keep probe IDs instead of gene symbols")
    a = ap.parse_args()
    try:
        r = requests.get(url(a.accession), timeout=120)
    except requests.RequestException as e:
        sys.exit(f"Could not reach NCBI GEO ({type(e).__name__}). Check your internet connection and try again.")
    if r.status_code != 200:
        sys.exit(f"Download failed ({r.status_code}). Series with several platforms use a different file name.")
    lines = gzip.decompress(r.content).decode("utf-8", "replace").splitlines()
    plats = platform_id(lines)
    ids, fields, expr = parse(lines)
    if a.list or not a.field:
        for k, v in fields.items():
            vc = pd.Series(v).value_counts()
            print(f"{k!r}: {({str(i): int(n) for i, n in vc.head(8).items()})}")
        return
    key = a.field.lower()
    if key not in fields:
        sys.exit(f"Field not found. Available: {list(fields)}")
    lab = pd.DataFrame({"sample": ids, "label": fields[key]})
    lab = lab[~lab.label.str.strip().str.lower().isin(["", "na", "n/a", "null", "nan", "unknown"])]
    if a.keep:
        keep = {k.strip() for k in a.keep.split(",")}
        lab = lab[lab.label.isin(keep)]
    n = lab.label.nunique()
    if n != 2:
        sys.exit(f"The app needs exactly two classes but this selection has {n}: {sorted(lab.label.unique())[:10]}. Use --keep to choose two.")
    expr = expr[[c for c in expr.columns if c in set(lab["sample"])]]
    if not a.no_map:
        if len(plats) != 1:
            sys.exit(f"Series uses platforms {sorted(plats)}. Re-run with --no-map and map probes yourself.")
        sym = fetch_platform(next(iter(plats)))
        expr = expr[expr.index.isin(sym.index)]
        expr.index = sym.loc[expr.index].values
        print(f"Mapped to {expr.index.nunique()} gene symbols")
    os.makedirs(a.out, exist_ok=True)
    expr.to_csv(os.path.join(a.out, "expression.csv"))
    lab.to_csv(os.path.join(a.out, "labels.csv"), index=False)
    print(f"Wrote {a.out}/expression.csv and {a.out}/labels.csv ({len(lab)} samples)")


if __name__ == "__main__":
    main()
