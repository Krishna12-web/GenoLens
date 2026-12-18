# Genomics Workbench: project report

## 1. Summary

Genomics Workbench is a research tool with three parts:

1. **Biomarker discovery.** Takes an expression matrix and two-class labels, finds genes that differ between the groups, and builds a cross-validated sparse classifier.
2. **Variant scoring.** Scores variants in a VCF file with a gradient boosting model trained on real ClinVar data.
3. **FASTQ to VCF pipeline.** A wrapper around nf-core/sarek (alignment, GATK HaplotypeCaller, SnpEff) that produces VCF files the scorer can read.

Everything was evaluated on real public data. The honest headline results are:

- Variant model: ROC AUC **0.728 on missense variants** (the hard case), tested on genes the model never saw. The overall figure of 0.990 is high mostly because consequence type alone is a strong clue.
- Biomarker module on real tumor expression (GSE2034, bone relapse): cross-validated ROC AUC **0.652**. There is signal, but prediction is modest.
- Biomarker module on real PBMC cells: recovered the textbook marker genes of monocytes and B cells.

## 2. Problem

Analysing sequencing data normally means chaining several command-line tools and writing custom code each time. The aim was a single, reproducible tool that accepts real data, reports honest performance, and is clear about what it cannot do.

## 3. System overview

- **Backend:** Python, FastAPI. Modules: `biomarker.py`, `variants.py`, `report.py`, `train_variant_model.py`, `geo_import.py`.
- **Interface:** one HTML page with Home, Biomarker discovery and Variant scoring views. It loads nothing from other websites. Results are not stored.
- **Pipeline:** `pipeline/run_pipeline.sh` and `pipeline/make_samplesheet.py`, using nf-core/sarek 3.12.0.
- **Safeguards:** `selftest.py` (offline tests), `check_launch.py` (pre-launch checklist), privacy and terms pages.

## 4. Methods

### 4.1 Variant model

- **Data:** the NCBI ClinVar GRCh38 VCF, downloaded at training time.
- **Labels:** Pathogenic, Likely pathogenic and Pathogenic/Likely pathogenic are 1. Benign, Likely benign and Benign/Likely benign are 0. Uncertain, conflicting and multi-allelic records are dropped. Only records with submitted criteria, an expert panel or a practice guideline are kept.
- **Features:** molecular consequence, variant type (SNV, insertion, deletion, other), allele frequencies from ESP, ExAC and 1000 Genomes, and length difference between alleles. Review status is deliberately not used, because it would leak the label.
- **Split:** 80% of genes for training, 20% held out for testing (grouped by gene, so no gene appears in both).
- **Model:** histogram-based gradient boosting (scikit-learn), 300 iterations, learning rate 0.08.
- **Metrics:** ROC AUC and PR AUC overall, against a baseline that uses consequence only, and ROC AUC within each consequence type.

### 4.2 Biomarker module

- Expression values that look like raw counts or intensities are transformed with log2(x + 1). Genes with over 20% missing values or zero variance are removed. Duplicate gene IDs are averaged.
- Differential expression: Welch t-test per gene, Benjamini-Hochberg false discovery rate, log2 fold change.
- Classifier: standardisation, selection of the top 500 genes by F statistic, then L1 logistic regression with an internal 3-fold search for the penalty. This is wrapped in an outer stratified 5-fold cross-validation, so gene selection and tuning happen only on training folds. The reported AUC is therefore not inflated by selection.

### 4.3 GEO importer

`geo_import.py` downloads a GEO series matrix, lets you pick a two-valued label field, converts probe IDs to gene symbols using the platform annotation (first symbol when a probe maps to several genes, unmapped probes dropped), and writes the two files the app expects.

### 4.4 FASTQ pipeline

`run_pipeline.sh` runs nf-core/sarek 3.12.0 with `--tools haplotypecaller,snpeff` and copies the annotated VCFs to a folder for upload. The variant reader understands ClinVar tags, VEP (CSQ) and SnpEff (ANN).

### 4.5 Optional plain-language report

If an API key is set, a button sends the top 10 result rows to the Anthropic API and shows a short explanation. The model is told to use only that table and not to add disease or clinical claims. A check flags any position in the text that was not sent. It is off by default and needs explicit consent in the interface.

## 5. Results on real data

### 5.1 Variant model (real ClinVar)

| Quantity | Value |
|---|---|
| Labeled variants used | 1,727,637 (19.6% pathogenic) |
| Genes | 16,787 |
| Training set | 1,352,804 variants |
| Test set (held-out genes) | 374,833 variants |
| ROC AUC, all variants | 0.990 |
| PR AUC, all variants | 0.957 |
| ROC AUC, consequence-only baseline | 0.983 |
| **ROC AUC, missense variants only** | **0.728** |

ROC AUC within each consequence type on the held-out genes:

| Consequence | Variants | Pathogenic share | ROC AUC |
|---|---|---|---|
| intron_variant | 117,440 | 0.8% | 0.694 |
| synonymous_variant | 111,273 | 0.1% | 0.603 |
| missense_variant | 42,461 | 27.3% | 0.728 |
| frameshift_variant | 30,953 | 99.4% | 0.623 |
| non-coding_transcript_variant | 26,855 | 0.7% | 0.863 |
| nonsense | 19,391 | 98.9% | 0.706 |
| 3_prime_UTR_variant | 6,129 | 0.3% | 0.899 |
| splice_donor_variant | 5,933 | 97.4% | 0.859 |
| 5_prime_UTR_variant | 5,363 | 1.1% | 0.779 |
| splice_acceptor_variant | 4,839 | 97.5% | 0.839 |
| unknown | 2,436 | 22.2% | 0.885 |
| initiator_codon_variant | 524 | 87.6% | 0.793 |
| inframe_deletion | 479 | 52.4% | 0.636 |
| inframe_insertion | 210 | 31.9% | 0.677 |

**Reading this.** The overall 0.990 is largely explained by consequence type: benign records are mostly synonymous or intronic, and pathogenic records are mostly truncating or missense, so a consequence-only baseline already reaches 0.983. The fair measure is within missense variants (27.3% pathogenic), where the model reaches 0.728. In classes that are almost entirely one label, such as frameshift (99.4% pathogenic), the within-class AUC rests on few exceptions and says little.

### 5.2 Biomarker module on real PBMC cells

Using the 700 real PBMC cells bundled with the scanpy package (cell types come from sorted reference populations), CD14+ monocytes (129 cells) were compared with CD19+ B cells (95 cells).

- Monocyte markers TYROBP, AIF1, CST3, LST1, FCER1G, LYZ and FCN1 were among the top genes, higher in monocytes.
- B-cell markers CD79A and MS4A1 were among the top genes, higher in B cells.
- Cross-validated AUC was 1.0. The two cell types are very different, so this guards against breakage and is not an achievement.
- Single cells are not independent patients, so the p-values are a sanity check and not a clinical statistic.

### 5.3 Biomarker module on a real tumor cohort (GSE2034)

Label: "bone relapses (1=yes, 0=no)". 286 samples (217 with 0, 69 with 1). 13,101 gene symbols after mapping probes with the platform annotation.

| Quantity | Value |
|---|---|
| Genes with FDR below 0.05 | 433 |
| Cross-validated ROC AUC (5 folds) | 0.652 |
| Fold values | 0.666, 0.647, 0.568, 0.673, 0.704 |

The top genes by significance were DNASE2, CD44, IGHV4-31, IGLJ3, IGLL5, IGKC, NFYC, ABCC5, IGLV1-44 and IGLV6-57. Several are immunoglobulin genes, which suggests immune-cell content of the tumor. The direction of effect and any confounding by tumor subtype were not examined.

## 6. Verification

- `selftest.py`: ten offline tests covering the statistics (planted genes are found, shuffled labels give no signal), the VCF reader (ClinVar, VEP, SnpEff, gzip, Windows line endings), training and serving a model, the API and its error cases, interrupted downloads, GEO URL building and parsing, and samplesheet building. The tests use generated data only to check that the code runs, and say nothing about science.
- Real-data checks: `verify_biomarker_real.py` (PBMC markers), and the ClinVar and GEO runs reported above.
- The interface was exercised in a simulated browser during development using real PBMC data, including the error states and a hostile gene name that must render as text.
- The pipeline's samplesheet and parameters were validated against nf-core/sarek's own schemas. The pipeline itself was not executed during development.
- The AI report was tested with a mocked API only.

## 7. Limitations

- The variant model uses consequence and population frequency only. It separates missense variants only modestly (0.728). Conservation and structure scores would be the next improvement.
- ClinVar labels are not an unbiased sample of variants, and the labels themselves contain errors and disagreements between submitters.
- The frequency features come from older cohorts (ESP, ExAC, 1000 Genomes).
- The GSE2034 bone-relapse analysis is modest (AUC 0.652); it is not a 5-year distant-metastasis-free-survival model. No external validation result is reported. The GSE2034 GEO series matrix exposes only a binary bone-relapse label and has no per-sample follow-up time/event fields, so it cannot produce the requested 5-year training labels. GSE7390 is a same-platform independent candidate and exposes `t.dmfs`/`e.dmfs`, but a matching GSE2034 outcome table is needed before a valid test AUC can be calculated.
- The biomarker classifier uses a binary label. It does not use time-to-event data.
- The pipeline needs Linux, macOS or WSL2 with Docker. Whole genomes need a large machine.
- Analyses run while the request waits, so very large jobs need a job queue.
- Research use only. Not validated for diagnosis or any clinical decision.

## 8. Privacy and ethics

Uploads are processed for the request and not saved. There are no accounts, cookies or analytics, and the pages load nothing from other sites. The optional AI report sends only the chosen result rows, only after consent. Users are told not to upload identifiable patient data. The privacy and terms pages still need independent legal review before any public launch; the hosting provider's access-log retention period is not yet confirmed.

## 9. How to reproduce

    pip install -r requirements.txt
    pip install scanpy
    python selftest.py
    python run_real_data.py --geo GSE2034 --field "bone relapses (1=yes, 0=no)"
    uvicorn app:app --port 8000

For a variant demo, `python make_demo_vcf.py` writes a small VCF of real ClinVar records. Those records were part of the training data, so scores on them do not measure accuracy.

## 10. Future work

Obtain the GSE2034 sample-level follow-up/event metadata and run the prespecified 5-year external validation on GSE7390 without tuning on the test cohort; adjustment for subtype; time-to-event models; conservation and structure features for missense variants; a job queue; running the pipeline from the interface.

## 11. Data sources and references

- NCBI ClinVar, [GRCh38 VCF](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz). VCF header release date: 2026-12-08 (`##fileDate`); downloaded 2026-12-15 (local file timestamp).
- NCBI GEO [GSE2034](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE2034), platform GPL96. Publication: Wang Y, et al. “Gene-expression profiles to predict distant metastasis of lymph-node-negative primary breast cancer.” *The Lancet*. 2005;365(9460):671–679. [PubMed 15721472](https://pubmed.ncbi.nlm.nih.gov/15721472/); [DOI 10.1016/S0140-6736(05)17947-1](https://doi.org/10.1016/S0140-6736(05)17947-1). The publication citation and journal metadata were checked against PubMed.
- Candidate independent cohort: NCBI GEO [GSE7390](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE7390), 198 samples on GPL96. The GEO matrix has `t.dmfs` and `e.dmfs`; no external score or AUC is reported because the corresponding time/event fields are not present in the GSE2034 matrix.
- PBMC data from Scanpy's [`pbmc68k_reduced`](https://github.com/scverse/scanpy/blob/main/src/scanpy/datasets/_datasets.py) dataset (700 processed cells, subsampled from the [10x Genomics PBMC 68k dataset](https://www.10xgenomics.com/datasets/fresh-68-k-pb-m-cs-donor-a-1-standard-1-1-0)).
- nf-core/sarek [release 3.12.0](https://github.com/nf-core/sarek/releases/tag/3.12.0).
