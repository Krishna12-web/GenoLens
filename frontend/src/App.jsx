import { useCallback, useEffect, useRef, useState } from "react";

const TABS = ["home", "bio", "var"];

const fmt = (value, digits = 3) =>
  value === null || value === undefined
    ? ""
    : Math.abs(value) < 0.001 && value !== 0
      ? Number(value).toExponential(2)
      : Number(value).toFixed(digits);

async function post(url, formData) {
  const response = await fetch(url, { method: "POST", body: formData });
  let json = {};
  try {
    json = await response.json();
  } catch {
    // The status text below is more useful when the server sends no JSON.
  }
  if (!response.ok) {
    throw new Error(json.detail || `Request failed (${response.status})`);
  }
  return json;
}

function Table({ headers, rows }) {
  return (
    <div className="tbl">
      <table>
        <thead>
          <tr>
            {headers.map((header) => (
              <th key={header}>{header}</th>
            ))}
          </tr>
        </thead>
        <tbody>
          {rows.map((row, rowIndex) => (
            <tr key={rowIndex}>
              {row.map((cell, cellIndex) => (
                <td
                  key={cellIndex}
                  className={typeof cell === "number" ? "n" : undefined}
                >
                  {String(cell)}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}

function Volcano({ points }) {
  const width = 640;
  const height = 340;
  const margin = { l: 46, r: 14, t: 12, b: 40 };
  const maxX = Math.max(1, ...points.map((point) => Math.abs(point[1])));
  const maxY = Math.max(2, ...points.map((point) => point[2]));
  const x = (value) =>
    margin.l +
    ((value + maxX) / (2 * maxX)) * (width - margin.l - margin.r);
  const y = (value) =>
    height -
    margin.b -
    (value / maxY) * (height - margin.t - margin.b);
  const threshold = -Math.log10(0.05);

  return (
    <svg
      viewBox={`0 0 ${width} ${height}`}
      className="volcano-chart"
    >
      <line
        x1={margin.l}
        y1={height - margin.b}
        x2={width - margin.r}
        y2={height - margin.b}
        className="ax"
      />
      <line
        x1={margin.l}
        y1={margin.t}
        x2={margin.l}
        y2={height - margin.b}
        className="ax"
      />
      <line
        x1={margin.l}
        x2={width - margin.r}
        y1={y(threshold)}
        y2={y(threshold)}
        className="ax"
        strokeDasharray="4 3"
      />
      {points.map((point, index) => {
        const hit = point[2] >= threshold && Math.abs(point[1]) >= 1;
        return (
          <circle
            key={index}
            cx={x(point[1])}
            cy={y(point[2])}
            r={hit ? 2.6 : 1.8}
            className={hit ? "v-hit" : "v-miss"}
          />
        );
      })}
      <text
        x={(width + margin.l) / 2}
        y={height - 8}
        textAnchor="middle"
      >
        log2 fold change
      </text>
      <text
        x={12}
        y={height / 2}
        textAnchor="middle"
        transform={`rotate(-90 12 ${height / 2})`}
      >
        -log10 FDR
      </text>
      {[-maxX, 0, maxX].map((value) => (
        <text
          key={value}
          x={x(value)}
          y={height - margin.b + 14}
          textAnchor="middle"
        >
          {value.toFixed(1)}
        </text>
      ))}
      {[0, maxY].map((value) => (
        <text
          key={value}
          x={margin.l - 6}
          y={y(value) + 4}
          textAnchor="end"
        >
          {value.toFixed(0)}
        </text>
      ))}
    </svg>
  );
}

function modelInfoText(info, error) {
  if (error) return error;
  if (!info) return "Checking for a trained model.";
  if (!info.trained) {
    return "No trained model found. Run train_variant_model.py first, then restart the server.";
  }
  if (!info.metrics) return "Trained model loaded.";

  const metrics = info.metrics;
  return `Model trained on ClinVar. Held-out gene test: ROC AUC ${fmt(
    metrics.roc_auc
  )}, PR AUC ${fmt(metrics.pr_auc)} (consequence-only baseline ROC AUC ${fmt(
    metrics.roc_auc_consequence_only_baseline
  )}).${
    metrics.roc_auc_missense != null
      ? ` Missense variants only: ROC AUC ${fmt(metrics.roc_auc_missense)}.`
      : ""
  } The overall figure is high partly because benign and pathogenic variants differ in consequence type, so the missense figure is the fairer measure.`;
}

function ModelCard({ info, error }) {
  if (error) {
    return <p className="note">{error}</p>;
  }
  if (!info) {
    return <p className="note">Checking for a trained model.</p>;
  }
  if (!info.trained) {
    return (
      <p className="note">
        No trained model found. Run train_variant_model.py first, then restart
        the server.
      </p>
    );
  }
  if (!info.metrics) {
    return (
      <p className="note">
        A trained model is loaded, but no metrics file was found.
      </p>
    );
  }

  const metrics = info.metrics;
  const testSize = metrics.n_test
    ? `${Number(metrics.n_test).toLocaleString("en-US")} variants from genes the model never saw. `
    : "";

  return (
    <>
      <div className="stats">
        {metrics.roc_auc_missense != null && (
          <div className="stat key">
            <b>{fmt(metrics.roc_auc_missense)}</b>
            <span>ROC AUC, missense variants only</span>
          </div>
        )}
        <div className="stat">
          <b>{fmt(metrics.roc_auc)}</b>
          <span>ROC AUC, all variants</span>
        </div>
        <div className="stat">
          <b>{fmt(metrics.roc_auc_consequence_only_baseline)}</b>
          <span>ROC AUC, consequence-only baseline</span>
        </div>
        <div className="stat">
          <b>{fmt(metrics.pr_auc)}</b>
          <span>PR AUC, all variants</span>
        </div>
      </div>
      <p className="note">
        Test set: {testSize}
        The overall figure is high partly because consequence type is a strong
        clue, so the missense figure is the fairer measure.
      </p>
      {metrics.by_consequence && metrics.by_consequence.length > 0 && (
        <details>
          <summary>ROC AUC within each consequence type</summary>
          <Table
            headers={["Consequence", "Variants", "Pathogenic share", "ROC AUC"]}
            rows={metrics.by_consequence.map((row) => [
              row.consequence,
              Number(row.n).toLocaleString("en-US"),
              `${(row.pathogenic_fraction * 100).toFixed(1)}%`,
              fmt(row.roc_auc),
            ])}
          />
        </details>
      )}
    </>
  );
}

function BiomarkerResults({ result }) {
  const summary = result.summary;
  const classes = Object.entries(summary.classes)
    .map(([name, count]) => `${name}: ${count}`)
    .join(", ");
  const classifier = result.classifier;

  return (
    <>
      <div className="card">
        <h2>Summary</h2>
        <dl>
          <dt>Samples</dt>
          <dd>
            {summary.n_samples} ({classes})
          </dd>
          <dt>Genes tested</dt>
          <dd>{summary.n_genes}</dd>
          <dt>FDR below 0.05</dt>
          <dd>{summary.significant_fdr_0_05}</dd>
          <dt>Direction</dt>
          <dd>{summary.direction}</dd>
        </dl>
        <p className="note">{summary.notes.join(" ")}</p>
      </div>
      <div className="card">
        <h2>Volcano plot</h2>
        <Volcano points={result.volcano} />
        <p className="note">
          Dark points have FDR below 0.05 and an absolute log2 fold change of at
          least 1. Welch t-test with Benjamini-Hochberg correction.
        </p>
      </div>
      <div className="card">
        <h2>Top differentially expressed genes</h2>
        <Table
          headers={["Gene", "log2 fold change", "p value", "FDR"]}
          rows={result.differential.map((row) => [
            row.gene,
            fmt(row.log2fc),
            fmt(row.p),
            fmt(row.fdr),
          ])}
        />
      </div>
      <div className="card">
        <h2>Sparse classifier (L1 logistic regression)</h2>
        {classifier.skipped ? (
          <p className="note">{classifier.skipped}</p>
        ) : (
          <>
            <dl>
              <dt>{classifier.cv_folds}-fold CV AUC</dt>
              <dd>
                {fmt(classifier.cv_auc_mean)} (SD{" "}
                {fmt(classifier.cv_auc_std)}; folds{" "}
                {classifier.cv_auc_folds.join(", ")})
              </dd>
              <dt>Genes in final model</dt>
              <dd>{classifier.n_genes_selected}</dd>
            </dl>
            <p className="note">{classifier.note}</p>
            <Table
              headers={["Gene", "Coefficient", "Folds selected"]}
              rows={classifier.genes.map((gene) => [
                gene.gene,
                fmt(gene.coef, 4),
                `${gene.folds_selected} of ${classifier.cv_folds}`,
              ])}
            />
          </>
        )}
      </div>
    </>
  );
}

function ReportPanel({ variants, logActivity }) {
  const [checked, setChecked] = useState(false);
  const [running, setRunning] = useState(false);
  const [error, setError] = useState("");
  const [report, setReport] = useState(null);

  async function generateReport() {
    setError("");
    setRunning(true);
    try {
      if (!checked) {
        throw new Error("Tick the box to confirm before generating.");
      }
      const response = await fetch("/api/variants/report", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify({
          variants,
          research_confirmation: checked,
        }),
      });
      let json = {};
      try {
        json = await response.json();
      } catch {
        // The fallback error below is used for non-JSON responses.
      }
      if (!response.ok) {
        throw new Error(
          typeof json.detail === "string"
            ? json.detail
            : "The report request was rejected."
        );
      }
      setReport(json);
      logActivity(
        "Report",
        "Plain-language report written",
        `Top ${variants.length} variants`
      );
    } catch (caught) {
      setError(caught.message);
    } finally {
      setRunning(false);
    }
  }

  return (
    <div className="card">
      <h2>Plain-language report</h2>
      <label className="consent">
        <input
          type="checkbox"
          id="repOk"
          checked={checked}
          onChange={(event) => setChecked(event.target.checked)}
        />{" "}
        I confirm this is for research only, is not medical advice, and includes
        no identifiable personal data. I also understand that the top{" "}
        {variants.length} rows above (position, alleles, gene, consequence,
        score) will be sent to the Anthropic API to write this report. My
        uploaded file is not sent.
      </label>
      <button className="run" disabled={running} onClick={generateReport}>
        {running ? "Running" : "Generate plain-language report"}
      </button>
      {error && <div className="err">{error}</div>}
      {report &&
        report.report.split(/\n+/).map((text, index) => (
          <p key={index}>{text}</p>
        ))}
      {report &&
        report.warnings.map((warning, index) => (
          <p className="err" key={index}>
            {warning}
          </p>
        ))}
      {report && (
        <p className="note">
          Written by an AI model from the table above only. It can contain
          mistakes. Not medical advice.
        </p>
      )}
    </div>
  );
}

function VariantResults({ result, reportEnabled, logActivity }) {
  let text = `${result.n_variants} variants scored. ${result.n_without_consequence} had no consequence tag.`;
  if (result.truncated_at) {
    text += ` Only the first ${result.truncated_at} were read.`;
  }
  text += " Showing the 500 highest scores.";

  return (
    <>
      <div className="card">
        <h2>Results</h2>
        <p className="note">{text}</p>
        <Table
          headers={[
            "Chrom",
            "Position",
            "Ref",
            "Alt",
            "Gene",
            "Consequence",
            "Score",
            "Call",
            "Annotated",
          ]}
          rows={result.variants.map((variant) => [
            variant.chrom,
            variant.pos,
            variant.ref,
            variant.alt,
            variant.gene || "",
            variant.conseq,
            fmt(variant.score),
            variant.call,
            variant.annotated ? "yes" : "no",
          ])}
        />
      </div>
      {reportEnabled && (
        <ReportPanel
          variants={result.variants.slice(0, 10)}
          logActivity={logActivity}
        />
      )}
    </>
  );
}

function BiomarkerSection({ logActivity }) {
  const expressionRef = useRef(null);
  const labelsRef = useRef(null);
  const [running, setRunning] = useState(false);
  const [confirmed, setConfirmed] = useState(false);
  const [error, setError] = useState("");
  const [result, setResult] = useState(null);

  async function runAnalysis() {
    setError("");
    setRunning(true);
    try {
      const expression = expressionRef.current.files[0];
      const labels = labelsRef.current.files[0];
      if (!expression || !labels) {
        throw new Error("Choose both files.");
      }
      if (!confirmed) {
        throw new Error("Confirm the research-use and privacy conditions first.");
      }
      const formData = new FormData();
      formData.append("expression", expression);
      formData.append("labels", labels);
      formData.append("research_confirmation", "true");
      const response = await post("/api/biomarkers", formData);
      setResult(response);
      logActivity(
        "Biomarker",
        "Biomarker analysis completed",
        `${expression.name}: ${response.summary.n_samples} samples, ${response.summary.significant_fdr_0_05} genes at FDR below 0.05`
      );
    } catch (caught) {
      setError(caught.message);
    } finally {
      setRunning(false);
    }
  }

  return (
    <section id="bio">
      <h1>Biomarker discovery</h1>
      <p className="lead">
        Welch t-test per gene with false discovery rate correction, plus a
        sparse classifier checked by cross-validation.
      </p>
      <div className="card">
        <h2>Upload expression data</h2>
        <div className="grid2">
          <div>
            <label htmlFor="expr">Expression matrix (CSV or TSV)</label>
            <input
              id="expr"
              type="file"
              accept=".csv,.tsv,.txt"
              ref={expressionRef}
            />
            <p className="hint">
              Genes as rows, samples as columns. First column holds gene or
              probe IDs.
            </p>
          </div>
          <div>
            <label htmlFor="labels">Sample labels (CSV or TSV)</label>
            <input
              id="labels"
              type="file"
              accept=".csv,.tsv,.txt"
              ref={labelsRef}
            />
            <p className="hint">
              Two columns: sample, label. Exactly two classes, for example
              relapse and no relapse.
            </p>
          </div>
        </div>
        <label className="consent">
          <input
            type="checkbox"
            checked={confirmed}
            onChange={(event) => setConfirmed(event.target.checked)}
          />{" "}
          I confirm this is for research only, is not medical advice, and these
          files contain no identifiable personal data.
        </label>
        <button className="run" disabled={running || !confirmed} onClick={runAnalysis}>
          {running ? "Running" : "Run analysis"}
        </button>
        {error && <div className="err">{error}</div>}
      </div>
      {result && <BiomarkerResults result={result} />}
    </section>
  );
}

function VariantSection({ modelInfo, modelError, reportEnabled, logActivity }) {
  const vcfRef = useRef(null);
  const [running, setRunning] = useState(false);
  const [confirmed, setConfirmed] = useState(false);
  const [error, setError] = useState("");
  const [result, setResult] = useState(null);

  async function runAnalysis() {
    setError("");
    setRunning(true);
    try {
      const file = vcfRef.current.files[0];
      if (!file) {
        throw new Error("Choose a VCF file.");
      }
      if (!confirmed) {
        throw new Error("Confirm the research-use and privacy conditions first.");
      }
      const formData = new FormData();
      formData.append("vcf", file);
      formData.append("research_confirmation", "true");
      const response = await post("/api/variants/score", formData);
      setResult(response);
      logActivity(
        "Variants",
        "Variant scoring finished",
        `${file.name}: ${response.n_variants} variants scored`
      );
    } catch (caught) {
      setError(caught.message);
    } finally {
      setRunning(false);
    }
  }

  return (
    <section id="var">
      <h1>Variant scoring</h1>
      <p className="lead">
        Score each variant in a VCF file with the ClinVar-trained model.
      </p>
      <div className="card">
        <h2>Score variants</h2>
        <p className="note">{modelInfoText(modelInfo, modelError)}</p>
        <label htmlFor="vcf">VCF file (plain or .gz)</label>
        <input
          id="vcf"
          type="file"
          accept=".vcf,.gz"
          ref={vcfRef}
        />
        <p className="hint">
          The model reads the MC consequence tag and the AF_ESP, AF_EXAC and
          AF_TGP frequency tags from the INFO column, as ClinVar VCFs provide.
          VEP (CSQ) and SnpEff (ANN) output is also read. Variants without a
          consequence are still scored but less reliably, and are flagged.
        </p>
        <label className="consent">
          <input
            type="checkbox"
            checked={confirmed}
            onChange={(event) => setConfirmed(event.target.checked)}
          />{" "}
          I confirm this is for research only, is not medical advice, and this
          file contains no identifiable personal data.
        </label>
        <button className="run" disabled={running || !confirmed} onClick={runAnalysis}>
          {running ? "Running" : "Score variants"}
        </button>
        {error && <div className="err">{error}</div>}
      </div>
      {result && (
        <VariantResults
          result={result}
          reportEnabled={reportEnabled}
          logActivity={logActivity}
        />
      )}
    </section>
  );
}

function App() {
  const [tab, setTab] = useState("home");
  const [modelInfo, setModelInfo] = useState(null);
  const [modelError, setModelError] = useState("");
  const [reportEnabled, setReportEnabled] = useState(false);
  const [activities, setActivities] = useState([]);

  const logActivity = useCallback((tag, title, detail) => {
    setActivities((current) => [
      { tag, title, detail, time: new Date() },
      ...current,
    ].slice(0, 8));
  }, []);

  const navigate = useCallback((nextTab) => {
    const selected = TABS.includes(nextTab) ? nextTab : "home";
    setTab(selected);
    if (window.location.hash !== `#${selected}`) {
      window.history.replaceState(null, "", `#${selected}`);
    }
    window.scrollTo(0, 0);
  }, []);

  useEffect(() => {
    const onHashChange = () => {
      const selected = window.location.hash.slice(1);
      navigate(TABS.includes(selected) ? selected : "home");
    };
    const initial = window.location.hash.slice(1);
    navigate(initial || "home");
    window.addEventListener("hashchange", onHashChange);
    return () => window.removeEventListener("hashchange", onHashChange);
  }, [navigate]);

  useEffect(() => {
    fetch("/api/variants/model-info")
      .then((response) => response.json())
      .then((info) => {
        setModelInfo(info);
        setReportEnabled(!!info.report_enabled);
      })
      .catch(() => {
        setModelError("Could not reach the server to check for a model.");
      });
  }, []);

  function handleTabClick(event, nextTab) {
    event.preventDefault();
    navigate(nextTab);
  }

  return (
    <div className="app">
      <aside className="side">
        <a
          className="brand"
          href="#home"
          onClick={(event) => handleTabClick(event, "home")}
        >
          <svg
            viewBox="0 0 24 28"
            fill="none"
            stroke="#e6d4cd"
            strokeWidth="2"
            strokeLinecap="round"
            aria-hidden="true"
          >
            <path d="M5 2c0 8 14 8 14 12S5 18 5 26" />
            <path d="M19 2c0 8-14 8-14 12s14 4 14 12" />
          </svg>
          <span>
            Genomics
            <br />
            Workbench
          </span>
        </a>
        <nav role="tablist" aria-label="Sections">
          <button
            role="tab"
            aria-selected={tab === "home"}
            onClick={() => navigate("home")}
          >
            <svg
              viewBox="0 0 24 24"
              fill="none"
              stroke="currentColor"
              strokeWidth="1.8"
              strokeLinecap="round"
              strokeLinejoin="round"
              aria-hidden="true"
            >
              <path d="M3 11l9-8 9 8" />
              <path d="M5 10v10h14V10" />
            </svg>
            Home
          </button>
          <button
            role="tab"
            aria-selected={tab === "bio"}
            onClick={() => navigate("bio")}
          >
            <svg
              viewBox="0 0 24 24"
              fill="none"
              stroke="currentColor"
              strokeWidth="1.8"
              strokeLinecap="round"
              strokeLinejoin="round"
              aria-hidden="true"
            >
              <path d="M5 20V10M12 20V4M19 20v-7" />
            </svg>
            Biomarker discovery
          </button>
          <button
            role="tab"
            aria-selected={tab === "var"}
            onClick={() => navigate("var")}
          >
            <svg
              viewBox="0 0 24 24"
              fill="none"
              stroke="currentColor"
              strokeWidth="1.8"
              strokeLinecap="round"
              strokeLinejoin="round"
              aria-hidden="true"
            >
              <circle cx="6" cy="6" r="2.5" />
              <circle cx="18" cy="7" r="2.5" />
              <circle cx="12" cy="18" r="2.5" />
              <path d="M8.5 6.3l7 .5M7.3 8.3l3.6 7.4M16.7 9.3l-3.6 6.4" />
            </svg>
            Variant scoring
          </button>
        </nav>
        <div className="side-foot">
          <div className="box">
            <strong>Research use only</strong>
            <p>
              Not validated for diagnosis. Do not upload identifiable patient
              data.
            </p>
          </div>
          <a href="/privacy">Privacy policy</a>
          <a href="/terms">Terms of use</a>
        </div>
      </aside>

      <main>
        <section id="home" hidden={tab !== "home"}>
          <h1>Genomics Workbench</h1>
          <p className="lead">
            Differential expression, biomarker classifiers and variant scoring
            for research datasets.
          </p>

          <div className="grid3">
            <div className="card">
              <div className="icon-chip">
                <svg
                  viewBox="0 0 24 24"
                  fill="none"
                  stroke="currentColor"
                  strokeWidth="1.8"
                  strokeLinecap="round"
                  aria-hidden="true"
                >
                  <path d="M5 20V10M12 20V4M19 20v-7" />
                </svg>
              </div>
              <h2>Biomarker discovery</h2>
              <p>
                Upload an expression matrix and two-class labels. Get the genes
                that differ between groups and a cross-validated classifier.
              </p>
              <button
                className="link-btn"
                onClick={() => navigate("bio")}
              >
                Open
              </button>
            </div>
            <div className="card">
              <div className="icon-chip">
                <svg
                  viewBox="0 0 24 24"
                  fill="none"
                  stroke="currentColor"
                  strokeWidth="1.8"
                  strokeLinecap="round"
                  aria-hidden="true"
                >
                  <circle cx="6" cy="6" r="2.5" />
                  <circle cx="18" cy="7" r="2.5" />
                  <circle cx="12" cy="18" r="2.5" />
                  <path d="M8.5 6.3l7 .5M7.3 8.3l3.6 7.4M16.7 9.3l-3.6 6.4" />
                </svg>
              </div>
              <h2>Variant scoring</h2>
              <p>
                Upload a VCF file. Get a pathogenicity score for each variant
                from a model trained on ClinVar.
              </p>
              <button
                className="link-btn"
                onClick={() => navigate("var")}
              >
                Open
              </button>
            </div>
            <div className="card">
              <div className="icon-chip">
                <svg
                  viewBox="0 0 24 24"
                  fill="none"
                  stroke="currentColor"
                  strokeWidth="1.8"
                  strokeLinecap="round"
                  strokeLinejoin="round"
                  aria-hidden="true"
                >
                  <path d="M4 6l5 5-5 5" />
                  <path d="M12 18h8" />
                </svg>
              </div>
              <h2>Prepare data</h2>
              <p>
                Fetch a GEO cohort or call variants from FASTQ files with the
                scripts in the project folder, then upload the result here.
              </p>
              <code>python run_real_data.py --geo GSE2034</code>
            </div>
          </div>

          <div className="cols">
            <div className="card">
              <h2>Variant model, held-out test</h2>
              <ModelCard info={modelInfo} error={modelError} />
            </div>
            <div className="card">
              <h2>This session</h2>
              <ul className="act">
                {activities.length === 0 ? (
                  <li className="empty">
                    Nothing run yet. Results are not saved, so this list clears
                    when you close the page.
                  </li>
                ) : (
                  activities.map((activity, index) => (
                    <li key={index}>
                      <span className="dot" />
                      <div>
                        <div className="act-title">{activity.title}</div>
                        <div className="note">
                          {activity.detail} (at{" "}
                          {activity.time.toLocaleTimeString([], {
                            hour: "2-digit",
                            minute: "2-digit",
                          })}
                          )
                        </div>
                      </div>
                      <span className="tag">{activity.tag}</span>
                    </li>
                  ))
                )}
              </ul>
            </div>
          </div>
        </section>

        <div hidden={tab !== "bio"}>
          <BiomarkerSection logActivity={logActivity} />
        </div>
        <div hidden={tab !== "var"}>
          <VariantSection
            modelInfo={modelInfo}
            modelError={modelError}
            reportEnabled={reportEnabled}
            logActivity={logActivity}
          />
        </div>

        <div className="page-foot">
          <a href="/privacy">Privacy policy</a>
          <a href="/terms">Terms of use</a>
          <br />
          Research use only. Not validated for diagnosis. Do not upload
          identifiable patient data.
        </div>
      </main>
    </div>
  );
}

export default App;
