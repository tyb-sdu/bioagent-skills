import base64
import http.client
import json
import threading
import unittest
from unittest.mock import Mock, patch

from scripts import webapp


JOB_ID = "1" * 32
TEST_TOKEN = "z" * 43


class BrowserBoundaryTests(unittest.TestCase):
    def start(self, *, compute_host=False):
        store = Mock(spec=webapp.JobStore)
        store.create.return_value = {"id": JOB_ID, "status": "pending"}
        store.submit.return_value = {"id": JOB_ID, "status": "queued"}
        server = webapp.make_server(0, store, compute_host=compute_host, access_token=TEST_TOKEN if compute_host else None)
        thread = threading.Thread(target=server.serve_forever, kwargs={"poll_interval": 0.01})
        thread.start()
        self.addCleanup(server.server_close)
        self.addCleanup(thread.join)
        self.addCleanup(server.shutdown)
        return server, store

    def request(self, server, method, path, *, payload=None, headers=None):
        conn = http.client.HTTPConnection(webapp.HOST, server.server_port, timeout=3)
        try:
            conn.request(method, path, None if payload is None else json.dumps(payload), headers=headers or {})
            response = conn.getresponse()
            return response.status, response.headers, response.read().decode("utf-8")
        finally:
            conn.close()

    def write_headers(self, server):
        headers = {
            "Origin": server.origin,
            "X-BioAgent-CSRF": server.csrf_token,
            "Content-Type": "application/json",
        }
        if server.compute_host:
            headers["Authorization"] = "Basic " + base64.b64encode(f"bioagent:{TEST_TOKEN}".encode("ascii")).decode("ascii")
        return headers

    def test_compute_host_protects_reads_and_downloads(self):
        server, store = self.start(compute_host=True)
        status, headers, body = self.request(server, "GET", "/")
        self.assertEqual(status, 401)
        self.assertIn("Basic", headers["WWW-Authenticate"])
        self.assertNotIn(server.csrf_token, body)
        status, _, _ = self.request(server, "GET", "/fonts/SourceSans3-Regular.ttf")
        self.assertEqual(status, 401)
        status, _, _ = self.request(server, "GET", f"/api/jobs/{JOB_ID}/artifacts/run.json")
        self.assertEqual(status, 401)
        store.artifact.assert_not_called()

    def test_redocking_panel_does_not_accept_files_or_overrides(self):
        server, store = self.start(compute_host=True)
        headers = self.write_headers(server)
        payload = {"workflow": "protein-ligand-docking-benchmark", "request": "公开共晶复核"}
        for field in ("protein_pdb", "ligand_sdf", "seed", "cases", "pdb_url", "threshold_angstrom"):
            status, _, _ = self.request(server, "POST", "/api/jobs", payload={**payload, field: "extra"},
                                        headers=headers)
            self.assertEqual(status, 400, field)
        store.create.assert_not_called()
        status, _, _ = self.request(server, "POST", "/api/jobs", payload=payload, headers=headers)
        self.assertEqual(status, 201)
        store.create.assert_called_once_with(payload["request"], workflow_id=payload["workflow"])
        store.submit.assert_not_called()

    def test_loopback_binding_and_page_headers(self):
        server, _ = self.start()
        self.assertEqual(server.server_address[0], "127.0.0.1")
        status, headers, body = self.request(server, "GET", "/")
        self.assertEqual(status, 200)
        self.assertEqual(headers["X-Frame-Options"], "DENY")
        self.assertIn("script-src 'nonce-", headers["Content-Security-Policy"])
        self.assertIn(server.csrf_token, body)
        self.assertIn('name="bioagent-compute-host" content="false"', body)
        status, _, body = self.request(server, "GET", "/", headers={"Host": "foreign.invalid"})
        self.assertEqual(status, 403)
        self.assertNotIn(server.csrf_token, body)

    def test_writes_require_same_origin_and_server_token(self):
        server, store = self.start(compute_host=True)
        route = f"/api/jobs/{JOB_ID}/submit"
        headers = self.write_headers(server)
        overrides = (
            {"Origin": "https://foreign.invalid"},
            {"X-BioAgent-CSRF": "made-up"},
            {"Host": "localhost"},
        )
        for override in overrides:
            status, _, _ = self.request(server, "POST", route, payload={}, headers={**headers, **override})
            self.assertEqual(status, 403)
        store.submit.assert_not_called()
        status, _, _ = self.request(server, "POST", route, payload={}, headers=headers)
        self.assertEqual(status, 200)
        store.submit.assert_called_once_with(JOB_ID)

    def test_preview_is_allowed_but_submission_is_disabled_by_default(self):
        server, store = self.start()
        headers = self.write_headers(server)
        status, _, body = self.request(server, "POST", "/api/jobs", payload={"request": "分析示例轨迹"}, headers=headers)
        self.assertEqual(status, 201)
        self.assertEqual(json.loads(body)["status"], "pending")
        status, _, _ = self.request(server, "POST", f"/api/jobs/{JOB_ID}/submit", payload={}, headers=headers)
        self.assertEqual(status, 403)
        store.create.assert_called_once_with("分析示例轨迹")
        store.submit.assert_not_called()

    def test_geo_discovery_requires_compute_host_and_leaves_job_store_untouched(self):
        options = {"topic": "exercise", "assay": "rna-seq", "min_samples": 6, "max_samples": 32}
        url = "/api/geo/search"
        preview, _ = self.start()
        live, store = self.start(compute_host=True)
        result = {"ncbi_matches": 0, "checked": 0, "studies": []}
        with patch.object(webapp, "search_studies", return_value=result) as search:
            self.assertEqual(self.request(preview, "POST", url, payload=options, headers=self.write_headers(preview))[0], 403)
            unauthorized = self.write_headers(live)
            unauthorized.pop("Authorization")
            self.assertEqual(self.request(live, "POST", url, payload=options, headers=unauthorized)[0], 401)
            search.assert_not_called()
            status, _, body = self.request(live, "POST", url, payload=options, headers=self.write_headers(live))
            self.assertEqual((status, json.loads(body)), (200, result))
            search.assert_called_once_with(options)
        store.create.assert_not_called()

    def test_unknown_artifact_and_invalid_upload_do_not_reach_store(self):
        server, store = self.start()
        status, _, _ = self.request(server, "GET", f"/api/jobs/{JOB_ID}/artifacts/input.pdb")
        self.assertEqual(status, 404)
        status, _, _ = self.request(server, "POST", "/api/jobs", payload={
            "request": "分析这条轨迹", "topology": "not base 64", "trajectory": "QQ==",
        }, headers=self.write_headers(server))
        self.assertEqual(status, 400)
        store.artifact.assert_not_called()
        store.create.assert_not_called()

    def test_expression_upload_routes_only_fixed_tsv_input(self):
        server, store = self.start()
        tsv = b"feature_id\tA\tB\nx\t1\t3\ny\t2\t4\n"
        body = {"workflow": "expression-matrix-qc", "request": "质控表达计数矩阵",
                "matrix": base64.b64encode(tsv).decode("ascii")}
        status, _, _ = self.request(server, "POST", "/api/jobs", payload=body, headers=self.write_headers(server))
        self.assertEqual(status, 201)
        store.create.assert_called_once_with(body["request"], workflow_id="expression-matrix-qc", matrix=tsv)
        status, _, _ = self.request(server, "POST", "/api/jobs", payload={**body, "trajectory": "MQ=="}, headers=self.write_headers(server))
        self.assertEqual(status, 400)
        store.create.assert_called_once()

    def test_bulk_upload_requires_explicit_contrast(self):
        server, store = self.start()
        body = {"workflow": "bulk-rnaseq-de", "request": "进行差异表达分析", "matrix": "bQ==", "groups": "Zw=="}
        headers = self.write_headers(server)
        status, _, _ = self.request(server, "POST", "/api/jobs", payload=body, headers=headers)
        self.assertEqual(status, 400)
        store.create.assert_not_called()
        body.update(comparison="treatment", reference="control")
        status, _, _ = self.request(server, "POST", "/api/jobs", payload=body, headers=headers)
        self.assertEqual(status, 201)
        store.create.assert_called_once_with(body["request"], workflow_id="bulk-rnaseq-de", matrix=b"m", groups=b"g",
                                            comparison="treatment", reference="control")
