"""Make a small VCF of real ClinVar records for trying the Variant scoring tab.

  python make_demo_vcf.py [clinvar.vcf.gz] [demo_clinvar_records.vcf] [count]

Uses the clinvar.vcf.gz that train_variant_model.py already downloaded. The records are a random
sample of real ClinVar entries that carry a consequence tag. They were part of the training data, so
scores on them say nothing about accuracy. Use this file to demonstrate the tab, not to evaluate the model.
"""
import gzip, os, random, sys


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else "clinvar.vcf.gz"
    dst = sys.argv[2] if len(sys.argv) > 2 else "demo_clinvar_records.vcf"
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 300
    if not os.path.exists(src):
        sys.exit(f"{src} not found. Run train_variant_model.py first, or pass the path to clinvar.vcf.gz.")
    rng, header, picked, seen = random.Random(42), [], [], 0
    with gzip.open(src, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("#"):
                header.append(line)
            elif "MC=" in line:
                seen += 1
                if len(picked) < n:
                    picked.append(line)
                else:
                    j = rng.randrange(seen)
                    if j < n:
                        picked[j] = line
    with open(dst, "w", encoding="utf-8", newline="\n") as out:
        out.writelines(header + picked)
    print(f"Wrote {dst}: {len(picked)} real ClinVar records sampled from {seen}")


if __name__ == "__main__":
    main()
