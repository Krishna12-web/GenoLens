import math
import mimetypes
import os
import threading
import time
from collections import OrderedDict, deque
from contextlib import contextmanager
from fastapi import FastAPI, File, Form, HTTPException, Request, UploadFile
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from typing import Optional
from pydantic import BaseModel, Field
import biomarker, report, variants


def positive_int_env(name, default):
    try:
        value = int(os.environ.get(name, default))
    except ValueError as exc:
        raise RuntimeError(f"{name} must be a positive integer.") from exc
    if value < 1:
        raise RuntimeError(f"{name} must be a positive integer.")
    return value


RATE_LIMIT_REQUESTS = positive_int_env("RATE_LIMIT_REQUESTS", 20)
RATE_LIMIT_WINDOW_SECONDS = positive_int_env("RATE_LIMIT_WINDOW_SECONDS", 3600)
MAX_CONCURRENT_ANALYSES = positive_int_env("MAX_CONCURRENT_ANALYSES", 2)
MAX_UPLOAD_MB = positive_int_env("MAX_UPLOAD_MB", 50)
MAX_BYTES = MAX_UPLOAD_MB * 1024 * 1024
RATE_LIMITED_PATHS = frozenset({
    "/api/biomarkers",
    "/api/variants/score",
    "/api/variants/report",
})
ANALYSIS_PATHS = RATE_LIMITED_PATHS
STATIC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "static")
SECURITY_POLICY = (
    "default-src 'self'; script-src 'self'; style-src 'self'; "
    "img-src 'self'; font-src 'self'; connect-src 'self'; "
    "object-src 'none'; base-uri 'self'; form-action 'self'; frame-ancestors 'none'"
)

mimetypes.add_type("text/javascript", ".js", strict=True)
mimetypes.add_type("text/css", ".css", strict=True)

app = FastAPI(
    title="Genomics Workbench",
    docs_url=None,
    redoc_url=None,
    openapi_url=None,
)


class AnalysisRateLimiter:
    def __init__(self, requests, window_seconds, max_addresses=10000, clock=time.monotonic):
        self.requests = requests
        self.window_seconds = window_seconds
        self.max_addresses = max_addresses
        self.clock = clock
        self._events = OrderedDict()
        self._lock = threading.Lock()

    def check(self, address):
        now = self.clock()
        cutoff = now - self.window_seconds
        with self._lock:
            events = self._events.pop(address, deque())
            while events and events[0] <= cutoff:
                events.popleft()
            if len(events) >= self.requests:
                retry_after = max(1, math.ceil(self.window_seconds - (now - events[0])))
                self._events[address] = events
                raise HTTPException(
                    429,
                    "Analysis limit reached. Try again after the rate-limit window.",
                    headers={"Retry-After": str(retry_after)},
                )
            events.append(now)
            self._events[address] = events
            while len(self._events) > self.max_addresses:
                self._events.popitem(last=False)


rate_limiter = AnalysisRateLimiter(RATE_LIMIT_REQUESTS, RATE_LIMIT_WINDOW_SECONDS)
analysis_slots = threading.BoundedSemaphore(MAX_CONCURRENT_ANALYSES)


def client_address(request):
    return request.client.host if request.client else "unknown"


@contextmanager
def analysis_slot():
    if not analysis_slots.acquire(blocking=False):
        raise HTTPException(
            503,
            "The maximum number of concurrent analyses is running. Please retry shortly.",
            headers={"Retry-After": "30"},
        )
    try:
        yield
    finally:
        analysis_slots.release()


def read(u):
    data = u.file.read(MAX_BYTES + 1)
    if len(data) > MAX_BYTES:
        raise HTTPException(413, f"File is larger than {MAX_UPLOAD_MB} MB.")
    return data


@app.middleware("http")
async def add_security_headers(request, call_next):
    response = None
    if request.method == "POST" and request.url.path in RATE_LIMITED_PATHS:
        try:
            rate_limiter.check(client_address(request))
        except HTTPException as error:
            response = JSONResponse(
                {"detail": error.detail},
                status_code=error.status_code,
                headers=error.headers,
            )

    content_length = request.headers.get("content-length")
    request_limit = None
    if request.url.path == "/api/variants/score":
        request_limit = MAX_BYTES + 1024 * 1024
    elif request.url.path == "/api/biomarkers":
        request_limit = 2 * MAX_BYTES + 1024 * 1024
    elif request.url.path == "/api/variants/report":
        request_limit = MAX_BYTES

    if response is None and request_limit is not None and content_length:
        try:
            declared_length = int(content_length)
            if declared_length < 0:
                raise ValueError
        except ValueError:
            response = JSONResponse({"detail": "Invalid Content-Length."}, status_code=400)
        else:
            response = (
                JSONResponse(
                    {"detail": f"Request exceeds the configured {MAX_UPLOAD_MB} MB size limit."},
                    status_code=413,
                )
                if declared_length > request_limit
                else None
            )

    if response is None:
        try:
            if request.method == "POST" and request.url.path in ANALYSIS_PATHS:
                with analysis_slot():
                    response = await call_next(request)
            else:
                response = await call_next(request)
        except HTTPException as error:
            response = JSONResponse(
                {"detail": error.detail},
                status_code=error.status_code,
                headers=error.headers,
            )
    response.headers["Content-Security-Policy"] = SECURITY_POLICY
    response.headers["X-Content-Type-Options"] = "nosniff"
    response.headers["X-Frame-Options"] = "DENY"
    response.headers["Referrer-Policy"] = "no-referrer"
    return response


@app.get("/api/health")
def health():
    return {"ok": True}


@app.post("/api/biomarkers")
def run_biomarkers(
    expression: UploadFile = File(...),
    labels: UploadFile = File(...),
    research_confirmation: bool = Form(...),
):
    if not research_confirmation:
        raise HTTPException(
            400,
            "Confirm research-only use, no medical advice, and no identifiable personal data.",
        )
    try:
        return biomarker.analyze(
            read(expression),
            read(labels),
            max_samples=biomarker.MAX_SAMPLES,
            max_genes=biomarker.MAX_GENES,
        )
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
    research_confirmation: bool


@app.post("/api/variants/report")
def variant_report(body: ReportIn, request: Request):
    if not body.research_confirmation:
        raise HTTPException(
            400,
            "Confirm research-only use, no medical advice, and no identifiable personal data.",
        )
    try:
        return report.generate([v.model_dump() for v in body.variants], variants.model_info().get("metrics"))
    except report.ReportDisabled as e:
        raise HTTPException(503, str(e))
    except report.ReportError as e:
        raise HTTPException(502, str(e))


@app.post("/api/variants/score")
def score_variants(
    vcf: UploadFile = File(...),
    research_confirmation: bool = Form(...),
):
    if not research_confirmation:
        raise HTTPException(
            400,
            "Confirm research-only use, no medical advice, and no identifiable personal data.",
        )
    try:
        return variants.score(read(vcf))
    except variants.ModelMissing as e:
        raise HTTPException(503, str(e))
    except ValueError as e:
        raise HTTPException(400, str(e))
    except Exception as e:
        raise HTTPException(400, f"Could not read the VCF: {e}")

@app.get("/privacy", include_in_schema=False)
def privacy():
    return FileResponse(os.path.join(STATIC, "privacy.html"))


@app.get("/terms", include_in_schema=False)
def terms():
    return FileResponse(os.path.join(STATIC, "terms.html"))


app.mount("/", StaticFiles(directory=STATIC, html=True))
