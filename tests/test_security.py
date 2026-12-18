import io
import threading
import unittest
from types import SimpleNamespace
from unittest.mock import patch

from fastapi import HTTPException
from fastapi.testclient import TestClient

import app as app_module
import biomarker


class AnalysisRateLimiterTests(unittest.TestCase):
    def test_limit_is_per_address_and_expires(self):
        now = [100.0]
        limiter = app_module.AnalysisRateLimiter(2, 60, clock=lambda: now[0])

        limiter.check("192.0.2.1")
        limiter.check("192.0.2.1")
        limiter.check("192.0.2.2")
        with self.assertRaises(HTTPException) as caught:
            limiter.check("192.0.2.1")
        self.assertEqual(caught.exception.status_code, 429)
        self.assertEqual(caught.exception.headers["Retry-After"], "60")

        now[0] = 161.0
        limiter.check("192.0.2.1")

    def test_concurrent_analysis_slots_are_bounded(self):
        slots = threading.BoundedSemaphore(1)
        with patch.object(app_module, "analysis_slots", slots):
            with app_module.analysis_slot():
                with self.assertRaises(HTTPException) as caught:
                    with app_module.analysis_slot():
                        pass
                self.assertEqual(caught.exception.status_code, 503)


class AnalysisInputLimitTests(unittest.TestCase):
    def inputs(self, sample_count=6, gene_count=10):
        samples = [f"S{i}" for i in range(sample_count)]
        header = "gene," + ",".join(samples)
        rows = [
            f"G{i}," + ",".join(str(i + j) for j in range(sample_count))
            for i in range(gene_count)
        ]
        expression = ("\n".join([header] + rows)).encode()
        labels = (
            "sample,label\n"
            + "\n".join(
                f"{sample},{'case' if i < sample_count // 2 else 'control'}"
                for i, sample in enumerate(samples)
            )
        ).encode()
        return expression, labels

    def test_sample_limit(self):
        expression, labels = self.inputs(sample_count=6)
        with self.assertRaisesRegex(biomarker.InputError, "limit of 5 samples"):
            biomarker.load_inputs(expression, labels, max_samples=5)

    def test_gene_limit(self):
        expression, labels = self.inputs(gene_count=11)
        with self.assertRaisesRegex(biomarker.InputError, "limit of 10 genes"):
            biomarker.load_inputs(expression, labels, max_genes=10)


class SecurityEndpointTests(unittest.TestCase):
    def setUp(self):
        self.client = TestClient(app_module.app)

    def test_security_headers_and_static_mime_types(self):
        response = self.client.get("/")
        self.assertEqual(response.status_code, 200)
        self.assertIn("script-src 'self'", response.headers["content-security-policy"])
        self.assertIn("style-src 'self'", response.headers["content-security-policy"])
        self.assertNotIn("unsafe-inline", response.headers["content-security-policy"])
        self.assertEqual(response.headers["x-content-type-options"], "nosniff")
        self.assertEqual(response.headers["x-frame-options"], "DENY")
        self.assertEqual(response.headers["referrer-policy"], "no-referrer")
        self.assertEqual(
            self.client.get("/app.js").headers["content-type"].split(";", 1)[0],
            "text/javascript",
        )
        self.assertEqual(
            self.client.get("/app.css").headers["content-type"].split(";", 1)[0],
            "text/css",
        )

    def test_interactive_api_docs_are_hidden(self):
        for path in ("/docs", "/redoc", "/openapi.json"):
            with self.subTest(path=path):
                self.assertEqual(self.client.get(path).status_code, 404)

    def test_short_privacy_and_terms_paths(self):
        self.assertEqual(self.client.get("/privacy").status_code, 200)
        self.assertEqual(self.client.get("/terms").status_code, 200)

    def test_analysis_endpoints_reject_missing_confirmation(self):
        biomarker_response = self.client.post(
            "/api/biomarkers",
            data={"research_confirmation": "false"},
            files={
                "expression": ("expression.csv", b"gene,S1\nG1,1\n", "text/csv"),
                "labels": ("labels.csv", b"sample,label\nS1,case\n", "text/csv"),
            },
        )
        variant_response = self.client.post(
            "/api/variants/score",
            data={"research_confirmation": "false"},
            files={"vcf": ("variants.vcf", b"##fileformat=VCFv4.2\n", "text/plain")},
        )
        report_response = self.client.post(
            "/api/variants/report",
            json={
                "variants": [{"chrom": "1", "pos": "1", "ref": "A", "alt": "T", "score": 0.5}],
                "research_confirmation": False,
            },
        )
        self.assertEqual(biomarker_response.status_code, 400)
        self.assertEqual(variant_response.status_code, 400)
        self.assertEqual(report_response.status_code, 400)

    def test_confirmed_biomarker_request_is_accepted(self):
        samples = [f"S{i}" for i in range(8)]
        expression = "gene," + ",".join(samples) + "\n"
        expression += "\n".join(
            f"G{gene}," + ",".join(str(gene + sample * (gene % 3 + 1)) for sample in range(8))
            for gene in range(12)
        )
        labels = "sample,label\n" + "\n".join(
            f"{sample},{'case' if i < 4 else 'control'}"
            for i, sample in enumerate(samples)
        )
        response = self.client.post(
            "/api/biomarkers",
            data={"research_confirmation": "true"},
            files={
                "expression": ("expression.csv", expression.encode(), "text/csv"),
                "labels": ("labels.csv", labels.encode(), "text/csv"),
            },
        )
        self.assertEqual(response.status_code, 200, response.text)
        self.assertEqual(response.json()["summary"]["n_samples"], 8)

    def test_confirmed_report_request_is_accepted(self):
        body = {
            "variants": [{"chrom": "1", "pos": "1", "ref": "A", "alt": "T", "score": 0.5}],
            "research_confirmation": True,
        }
        with patch.object(app_module.variants, "model_info", return_value={"metrics": {}}), patch.object(
            app_module.report,
            "generate",
            return_value={"report": "Research summary", "warnings": []},
        ):
            response = self.client.post("/api/variants/report", json=body)
        self.assertEqual(response.status_code, 200, response.text)
        self.assertEqual(response.json()["report"], "Research summary")

    def test_upload_read_limit(self):
        with patch.object(app_module, "MAX_BYTES", 3), patch.object(app_module, "MAX_UPLOAD_MB", 1):
            with self.assertRaises(HTTPException) as caught:
                app_module.read(SimpleNamespace(file=io.BytesIO(b"1234")))
        self.assertEqual(caught.exception.status_code, 413)

    def test_large_declared_upload_is_rejected_before_parsing(self):
        response = self.client.post(
            "/api/variants/score",
            content=b"",
            headers={"content-length": str(app_module.MAX_BYTES + 1024 * 1024 + 1)},
        )
        self.assertEqual(response.status_code, 413)
        self.assertIn("content-security-policy", response.headers)

    def test_large_declared_report_body_is_rejected_before_parsing(self):
        response = self.client.post(
            "/api/variants/report",
            content=b"",
            headers={"content-length": str(app_module.MAX_BYTES + 1)},
        )
        self.assertEqual(response.status_code, 413)

    def test_analysis_rate_limit_is_applied_before_body_parsing(self):
        limiter = app_module.AnalysisRateLimiter(1, 3600)
        with patch.object(app_module, "rate_limiter", limiter):
            first = self.client.post("/api/variants/score", content=b"")
            second = self.client.post(
                "/api/variants/score",
                content=b"",
                headers={"content-type": "multipart/form-data; boundary=unused"},
            )
        self.assertEqual(first.status_code, 422)
        self.assertEqual(second.status_code, 429)
        self.assertEqual(second.headers["retry-after"], "3600")

    def test_analysis_concurrency_limit_is_applied_before_body_parsing(self):
        slots = threading.BoundedSemaphore(1)
        slots.acquire()
        try:
            with patch.object(app_module, "analysis_slots", slots):
                response = self.client.post("/api/variants/score", content=b"")
        finally:
            slots.release()
        self.assertEqual(response.status_code, 503)
        self.assertEqual(response.headers["retry-after"], "30")


if __name__ == "__main__":
    unittest.main()
