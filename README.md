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
    python -m unittest discover -s tests -v

The tests cover API security headers, hidden docs, rate/concurrency limits,
consent validation, and expression input caps. They do not validate scientific
performance.

### 2. Train the variant model on real ClinVar (10 to 30 minutes, about 180 MB download)

    python train_variant_model.py

Prints held-out ROC AUC and PR AUC, compared with a consequence-only baseline, and writes `variant_model.joblib` and `metrics.json`. The test set is whole genes the model never saw. Whatever number prints is the real result. Do not quote it anywhere until you have read it.

### 3. Start the app

    uvicorn app:app --port 8000

Open http://localhost:8000. The Home page shows your real model metrics from step 2, and the Variant scoring tab repeats them.

The frontend is written in React. Its source is in `frontend/src`, and the
production build is written to `static` for FastAPI to serve:

    cd frontend
    npm ci
    npm run build

For frontend development, run `npm run dev` in `frontend` while the FastAPI
server is running on port 8000. The Vite development server proxies `/api`
requests to FastAPI. The production build uses external `static/app.js` and
`static/app.css` files so the deployed content policy does not need inline code.

### Production deployment with HTTPS

Point your domain's DNS records at the server, install Docker Compose, then:

See [DEPLOY.md](DEPLOY.md) for the full server setup and launch checklist.

    Copy-Item .env.example .env

Edit `.env` and set `DOMAIN` to your real hostname. Start the app and Caddy:

    docker compose up --build -d
    docker compose logs -f

Caddy obtains and renews the HTTPS certificate automatically. The application
container is only reachable through Caddy, listens with one worker so the
in-memory limits are shared across requests, and is not published directly to
the host. Open `https://your-domain.com`. Stop the deployment with
`docker compose down`.

The security limits can be adjusted in `.env`:

| Variable | Default | Meaning |
| --- | ---: | --- |
| `RATE_LIMIT_REQUESTS` | 20 | Analysis/report requests per address per window |
| `RATE_LIMIT_WINDOW_SECONDS` | 3600 | Rate-limit window in seconds |
| `MAX_CONCURRENT_ANALYSES` | 2 | Analysis/report requests running at once |
| `MAX_UPLOAD_MB` | 50 | Maximum size of each uploaded file |
| `MAX_SAMPLES` | 2000 | Maximum matched samples in an expression analysis |
| `MAX_GENES` | 80000 | Maximum input genes in an expression matrix |

These in-memory request limits apply per server process. Keep one worker per
instance, as the provided Compose setup does; multi-instance deployments need
a shared rate-limit and concurrency store. Analysis and report requests require
an explicit research-use, no-medical-advice, and no-identifiable-data
confirmation in both the UI and API.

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

The checker verifies local privacy/terms content, placeholders, linked pages,
icons, metadata, robots.txt, and the absence of inline scripts/styles. With a
domain it also checks HTTPS, security headers, hidden API docs, JavaScript/CSS
MIME types, the `/privacy` and `/terms` shortcuts, and HTTP-to-HTTPS redirects.
Replace every `[PLACEHOLDER]` in the legal pages (operator name, contact email,
log retention period, jurisdiction, date) and have them reviewed against the
law where you operate (for India, the DPDP Act 2023). They are a working draft,
not legal advice. The access-log retention period still needs confirmation
from the hosting provider, so the launch checker will continue to fail until
that value is set. Do not launch before an independent legal review.

## Input rules

Expression: genes as rows, samples as columns, first column is the ID. Raw counts or intensities are log2(x + 1) transformed automatically; values that already look log-scale are used as given. Duplicate gene IDs are averaged. Genes with over 20% missing values are dropped.

Variants: consequence and frequency are read from ClinVar tags (MC, AF_ESP, AF_EXAC, AF_TGP), VEP (CSQ) or SnpEff (ANN). VEP and SnpEff consequence names are converted to ClinVar's names where they differ. VEP's AF (1000 Genomes) is used as the 1000 Genomes frequency and gnomAD frequency as a stand-in for ExAC. SnpEff output has no frequencies, so scores for pipeline variants rest mostly on consequence. Add frequency annotation if you want more.

## Known limits

- AI reports can contain mistakes even with the safeguards. They restate the table in plain words and are labelled as AI written. Read them as a convenience, not as evidence.
- Research use only. Not validated for diagnosis. No login or stored uploads. Default upload limit is 50 MB per file, with 50,000 variants per VCF.
- The variant model uses consequence and population frequency only, so it separates missense variants poorly. Conservation and structure scores are the next accuracy step.
- Analyses run while the request waits. That is fine for small files; large jobs need a job queue.
- Multi-allelic indels in VEP output are matched loosely.

## Files

    app.py, biomarker.py, variants.py, report.py, train_variant_model.py
    geo_import.py, run_real_data.py, verify_biomarker_real.py, make_demo_vcf.py
    selftest.py, REPORT.md, DEPLOY.md
    frontend/          React source, public icons, package manifest and Vite configuration
    static/            production app.js/app.css, legal pages, icons, robots.txt
    pipeline/          nf-core/sarek FASTQ-to-VCF wrapper and samplesheet builder
    Dockerfile         multi-stage React build and non-root Python runtime
    docker-compose.yml Caddy HTTPS reverse proxy and configurable app limits
    Caddyfile          automatic HTTPS configuration
    check_launch.py    local and deployed security checks
    tests/             focused security and input-limit tests
    requirements.txt, README.md, .env.example
