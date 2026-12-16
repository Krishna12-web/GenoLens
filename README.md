# Genomics Workbench

A web app plus a pipeline, for research use:

- **Biomarker discovery.** Upload an expression matrix and two-class labels. Runs a Welch t-test per gene with Benjamini-Hochberg FDR, draws a volcano plot, and fits an L1 logistic regression classifier. Gene selection and tuning happen inside each cross-validation fold, so the reported AUC is not inflated.
- **Variant scoring.** Upload a VCF and get a pathogenicity score per variant from a gradient boosting model trained on real ClinVar data. Reads ClinVar, VEP and SnpEff annotations.
- **FASTQ to VCF pipeline.** nf-core/sarek 3.12.0 (BWA-MEM alignment, GATK HaplotypeCaller, SnpEff), wrapped in one script.

## Run everything, in this order

### 0. Requirements
Python 3.10 or newer. For step 5 only: Linux, macOS or WSL2 on Windows, plus Java 17+, Docker and Nextflow 25.10.4 or newer.

### Fastest way to test on real data

    pip install scanpy                        # only for the real PBMC check
    python run_real_data.py                   # trains on real ClinVar, then checks the biomarker module on real PBMC cells
    python run_real_data.py --geo GSE2034     # also lists the label fields of a real GEO cohort

Each step is reported as OK, FAILED or SKIPPED, and a failing step does not stop the next. Do steps 1 to 3 below first.

### 1. Install and self-test (2 minutes, no internet needed after install)

    python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
    pip install -r requirements.txt
    python selftest.py

Expect `ALL TESTS PASSED`. This uses generated data only to prove the code runs. It says nothing about science.

### 2. Train the variant model on real ClinVar (10 to 30 minutes, about 180 MB download)

    python train_variant_model.py

Prints held-out ROC AUC and PR AUC, compared with a consequence-only baseline, and writes `variant_model.joblib` and `metrics.json`. The test set is whole genes the model never saw. Whatever number prints is the real result. Do not quote it anywhere until you have read it.

### 3. Start the app

    uvicorn app:app --port 8000

Open http://localhost:8000. The Home page shows your real model metrics from step 2, and the Variant scoring tab repeats them.

The frontend is written in React. Its source is in `frontend/src`, and the
production build is written to `static` for FastAPI to serve:

    cd frontend
    npm install
    npm run build

For frontend development, run `npm run dev` in `frontend` while the FastAPI
server is running on port 8000. The Vite development server proxies `/api`
requests to FastAPI.

To try Variant scoring with real records, make a small demo file from the ClinVar download and upload it:

    python make_demo_vcf.py

Those records were in the training data, so their scores do not measure accuracy. Use the file to demonstrate the tab only.

Optional plain-language report: set `ANTHROPIC_API_KEY` before starting the server and a "Generate plain-language report" button appears under variant results. It sends only the top 10 result rows (position, alleles, gene, consequence, score) to the Anthropic API, and only after the user ticks a consent box. The model is told to use only that table and not to add disease, clinical or literature claims. If the text mentions a position that was not sent, the app flags it. Set `REPORT_MODEL` to change the model (default `claude-sonnet-5-5`). Leave the key unset and the feature is off and invisible.

    export ANTHROPIC_API_KEY=your-key        # Windows PowerShell: $env:ANTHROPIC_API_KEY="your-key"
    uvicorn app:app --port 8000

### 4. Biomarker discovery on real public data

    python geo_import.py GSE2034 --list
    python geo_import.py GSE2034 --field "<a field with two values>" --out data

Upload `data/expression.csv` and `data/labels.csv` on the Biomarker discovery tab. Probe IDs are converted to gene symbols using the GEO platform annotation. If a field has more than two values, add `--keep "a,b"`. If the importer cannot build the gene map, it says so and you can add `--no-map` to keep probe IDs.

### 5. FASTQ to annotated VCF

    cd pipeline
    ./run_pipeline.sh test                    # small built-in test, confirms Docker and Nextflow work
    ./run_pipeline.sh run /path/to/fastq      # real run; paired-end FASTQ only
    WES=1 TARGETS=targets.bed ./run_pipeline.sh run /path/to/fastq     # exome

Annotated VCFs are copied to `pipeline/for_app/`. Upload them on the Variant scoring tab. A human whole genome needs a large machine (plan for 32 GB or more of RAM, several hundred GB of disk and many hours), and the first run downloads reference and annotation data. Exomes are much lighter. Start with the test run.

### 6. Before any public launch

    python check_launch.py --domain your-domain.com

It fails until all of these are true: privacy and terms pages exist and are linked, every `[PLACEHOLDER]` in them is replaced (operator name, contact email, log retention period, jurisdiction, date), favicon present, no "made with AI" tag, and your custom domain answers over HTTPS with a valid certificate. Have the privacy and terms text reviewed against the law where you operate (for India, the DPDP Act 2023) before launch. They are a working draft, not legal advice.

## Input rules

Expression: genes as rows, samples as columns, first column is the ID. Raw counts or intensities are log2(x + 1) transformed automatically; values that already look log-scale are used as given. Duplicate gene IDs are averaged. Genes with over 20% missing values are dropped.

Variants: consequence and frequency are read from ClinVar tags (MC, AF_ESP, AF_EXAC, AF_TGP), VEP (CSQ) or SnpEff (ANN). VEP and SnpEff consequence names are converted to ClinVar's names where they differ. VEP's AF (1000 Genomes) is used as the 1000 Genomes frequency and gnomAD frequency as a stand-in for ExAC. SnpEff output has no frequencies, so scores for pipeline variants rest mostly on consequence. Add frequency annotation if you want more.

## Known limits

- AI reports can contain mistakes even with the safeguards. They restate the table in plain words and are labelled as AI written. Read them as a convenience, not as evidence.
- Research use only. Not validated for diagnosis. No login, no stored uploads, 200 MB per file, 50,000 variants per VCF.
- The variant model uses consequence and population frequency only, so it separates missense variants poorly. Conservation and structure scores are the next accuracy step.
- Analyses run while the request waits. That is fine for small files; large jobs need a job queue.
- Multi-allelic indels in VEP output are matched loosely.

## Files

    app.py, biomarker.py, variants.py, report.py, train_variant_model.py, geo_import.py
    frontend/          React source, package manifest and Vite configuration
    static/            production React build, privacy.html, terms.html
    pipeline/          run_pipeline.sh, make_samplesheet.py
    run_real_data.py, verify_biomarker_real.py     real-data runner and the real PBMC check
    make_demo_vcf.py                               small VCF of real ClinVar records for demos
    REPORT.md                                      project report with the real results
    selftest.py, check_launch.py, requirements.txt
