"""Build an nf-core/sarek samplesheet from a folder of paired FASTQ files.

  python make_samplesheet.py <fastq_folder> samplesheet.csv

Recognised names (paired end only):
  SampleA_S1_L001_R1_001.fastq.gz   SampleA_R1.fastq.gz   SampleA_1.fq.gz
Each distinct sample name becomes its own patient. Edit the CSV by hand for tumor/normal pairs.
"""
import csv, os, re, sys

PAT = re.compile(r"^(?P<sample>.+?)(?:_S\d+)?(?:_(?P<lane>L\d{3}))?[_.]R?(?P<read>[12])(?:_001)?\.f(?:ast)?q\.gz$")


def build(folder):
    groups = {}
    for name in sorted(os.listdir(folder)):
        m = PAT.match(name)
        if not m:
            continue
        key = (m["sample"], m["lane"] or "L001")
        groups.setdefault(key, {})[m["read"]] = os.path.abspath(os.path.join(folder, name))
    rows = []
    for (sample, lane), reads in sorted(groups.items()):
        if "1" not in reads or "2" not in reads:
            raise SystemExit(f"{sample} {lane} is missing a mate file. Only paired-end reads are supported.")
        if re.search(r"\s", sample):
            raise SystemExit(f"Sample name has spaces: {sample!r}")
        rows.append({"patient": sample, "sample": sample, "lane": lane, "fastq_1": reads["1"], "fastq_2": reads["2"]})
    if not rows:
        raise SystemExit("No paired FASTQ files recognised in that folder.")
    return rows


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    rows = build(sys.argv[1])
    with open(sys.argv[2], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["patient", "sample", "lane", "fastq_1", "fastq_2"])
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {sys.argv[2]}: {len({r['sample'] for r in rows})} samples, {len(rows)} lanes")


if __name__ == "__main__":
    main()
