import os
from fastapi import FastAPI, File, HTTPException, UploadFile
from fastapi.staticfiles import StaticFiles
from typing import Optional
from pydantic import BaseModel, Field
import biomarker, report, variants

app = FastAPI(title="Genomics Workbench")
MAX_BYTES = 200 * 1024 * 1024


def read(u):
    data = u.file.read(MAX_BYTES + 1)
    if len(data) > MAX_BYTES:
        raise HTTPException(413, "File is larger than 200 MB.")
    return data


@app.get("/api/health")
def health():
    return {"ok": True}


@app.post("/api/biomarkers")
def run_biomarkers(expression: UploadFile = File(...), labels: UploadFile = File(...)):
    try:
        return biomarker.analyze(read(expression), read(labels))
    except biomarker.InputError as e:
        raise HTTPException(400, str(e))


@app.get("/api/variants/model-info")
def model_info():
    info = variants.model_info()
    info["report_enabled"] = report.enabled()
    return info


class VariantIn(BaseModel):
    chrom: str = Field(max_length=40)
    pos: str = Field(max_length=15)
    ref: str = Field(max_length=300)
    alt: str = Field(max_length=300)
    gene: Optional[str] = Field(default=None, max_length=100)
    conseq: Optional[str] = Field(default=None, max_length=100)
    score: float = Field(ge=0, le=1)
    call: Optional[str] = Field(default=None, max_length=40)
    annotated: bool = False


class ReportIn(BaseModel):
    variants: list[VariantIn] = Field(min_length=1, max_length=25)


@app.post("/api/variants/report")
def variant_report(body: ReportIn):
    try:
        return report.generate([v.model_dump() for v in body.variants], variants.model_info().get("metrics"))
    except report.ReportDisabled as e:
        raise HTTPException(503, str(e))
    except report.ReportError as e:
        raise HTTPException(502, str(e))


@app.post("/api/variants/score")
def score_variants(vcf: UploadFile = File(...)):
    try:
        return variants.score(read(vcf))
    except variants.ModelMissing as e:
        raise HTTPException(503, str(e))
    except ValueError as e:
        raise HTTPException(400, str(e))
    except Exception as e:
        raise HTTPException(400, f"Could not read the VCF: {e}")


app.mount("/", StaticFiles(directory=os.path.join(os.path.dirname(os.path.abspath(__file__)), "static"), html=True))
