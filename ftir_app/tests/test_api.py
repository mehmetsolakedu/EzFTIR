"""HTTP API, security header, local/public mode, and privacy-log tests for EZFTIR."""
import base64
import http.client
import io
import json
import os
import struct
import threading
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from ftir_app.formats.spa import SPA_MAGIC
from ftir_app.server import create_server


class _ServerMixin:
    def _start_server(self, env_overrides=None):
        self._old_env = {}
        for key in ("FTIR_PUBLIC_ORIGIN", "FTIR_BIND", "FTIR_SOURCE_IDS"):
            self._old_env[key] = os.environ.get(key)
            if env_overrides and key in env_overrides:
                if env_overrides[key] is None:
                    os.environ.pop(key, None)
                else:
                    os.environ[key] = env_overrides[key]
            else:
                os.environ.pop(key, None)
        self.server = create_server(port=0, bind="127.0.0.1")
        self.port = self.server.server_port
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()

    def _stop_server(self):
        self.server.shutdown()
        self.server.server_close()
        self.thread.join(timeout=3)
        for key, val in self._old_env.items():
            if val is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = val

    def _req(self, method, path, body=None, headers=None):
        conn = http.client.HTTPConnection("127.0.0.1", self.port, timeout=5)
        hdrs = dict(headers or {})
        if "Host" not in hdrs:
            hdrs["Host"] = f"127.0.0.1:{self.port}"
        if body is not None and isinstance(body, (dict, list)):
            body = json.dumps(body).encode("utf-8")
            hdrs.setdefault("Content-Type", "application/json")
        conn.request(method, path, body=body, headers=hdrs)
        resp = conn.getresponse()
        raw = resp.read()
        resp_headers = {k.lower(): v for k, v in resp.getheaders()}
        conn.close()
        return resp.status, resp_headers, raw


class TestLocalAPIMode(unittest.TestCase, _ServerMixin):
    def setUp(self):
        self._start_server()

    def tearDown(self):
        self._stop_server()

    def test_health_sources_and_security_headers(self):
        status, headers, raw = self._req("GET", "/api/health")
        self.assertEqual(status, 200)
        data = json.loads(raw)
        self.assertEqual(data["status"], "ok")
        self.assertEqual(data["mode"], "local")
        self.assertEqual(headers["x-content-type-options"], "nosniff")
        self.assertEqual(headers["referrer-policy"], "no-referrer")
        self.assertIn("default-src 'self'", headers["content-security-policy"])
        self.assertEqual(headers["cache-control"], "no-store")

        st2, _, raw2 = self._req("GET", "/api/sources")
        self.assertEqual(st2, 200)
        sources = json.loads(raw2)
        self.assertEqual(len(sources), 3)
        source_ids = [s["id"] for s in sources]
        self.assertIn("ref_wood_kbr_transmittance", source_ids)
        self.assertNotIn("ref_polymer_transmittance", source_ids)

    def test_kb_meta_catalog_bibtex_and_analyze_kb_params(self):
        # GET /api/kb/meta
        st_m, hdrs_m, raw_m = self._req("GET", "/api/kb/meta")
        self.assertEqual(st_m, 200)
        self.assertIn("style-src 'self'", hdrs_m["content-security-policy"])
        meta = json.loads(raw_m)
        self.assertGreaterEqual(meta["stats"]["source_count"], 450)
        self.assertEqual(meta["stats"]["band_count"], 103)
        self.assertEqual(len(meta["profiles"]), 21)
        self.assertGreaterEqual(meta["stats"]["empirical_observation_count"], 8500)
        self.assertGreaterEqual(meta["stats"]["misassignment_audit_count"], 60)

        # GET /api/kb/catalog (full + filtered + invalid filter)
        st_c, _, raw_c = self._req("GET", "/api/kb/catalog?q=calcite")
        self.assertEqual(st_c, 200)
        cat = json.loads(raw_c)
        self.assertTrue(any(b["id"] == "BIO25" for b in cat["bands"]))
        self.assertGreaterEqual(len(cat["misassignment_audit"]), 60)

        st_wn, _, raw_wn = self._req("GET", "/api/kb/catalog?wn=1509&tol=5")
        self.assertEqual(st_wn, 200)
        self.assertTrue(any(b["id"] == "BIO22" for b in json.loads(raw_wn)["bands"]))

        st_bad_wn, _, _ = self._req("GET", "/api/kb/catalog?wn=99999")
        self.assertEqual(st_bad_wn, 400)

        # POST /api/kb/bibtex (scoped, all, unknown rejected)
        st_b, _, raw_b = self._req("POST", "/api/kb/bibtex", body={"source_ids": ["salem2023", "faix1991"]})
        self.assertEqual(st_b, 200)
        bib = json.loads(raw_b)
        self.assertEqual(bib["count"], 2)
        self.assertIn("@article{Sal23,", bib["bibtex"])
        self.assertIn("@article{Fai91,", bib["bibtex"])

        st_ba, _, raw_ba = self._req("POST", "/api/kb/bibtex", body={"all": True})
        self.assertEqual(st_ba, 200)
        self.assertEqual(json.loads(raw_ba)["count"], meta["stats"]["source_count"])

        st_bb, _, _ = self._req("POST", "/api/kb/bibtex", body={"source_ids": ["fake_id"]})
        self.assertEqual(st_bb, 400)

        # POST /api/analyze with bundled hardwood %T source converted to absorbance + hardwood profile
        st_src, _, raw_src = self._req("GET", "/api/source?id=ref_wood_kbr_transmittance")
        self.assertEqual(st_src, 200)
        series = json.loads(raw_src)["series"][0]

        st_a, _, raw_a = self._req(
            "POST",
            "/api/analyze",
            body={
                "series": series,
                "target_y_mode": "absorbance",
                "kb_enabled": True,
                "kb_profile": "wood_hardwood_GS",
                "kb_tolerance_cm1": 10.0,
                "sampling_mode_hint": "kbr_transmission",
                "detect_d2_shoulders": False,
            },
        )
        self.assertEqual(st_a, 200)
        res = json.loads(raw_a)
        self.assertTrue(res["biomass_kb"]["enabled"])
        self.assertEqual(res["biomass_kb"]["profile"]["id"], "wood_hardwood_GS")
        self.assertEqual(res["biomass_kb"]["summary"]["matched_peaks_0th"], 16)
        corr_s = next(c for c in res["biomass_kb"]["corroborations"] if c["id"] == "CORR_S_LIGNIN")
        self.assertEqual(corr_s["status"], "corroborated")

    def test_upload_describe_map_analyze_and_project_flow_with_no_filename_in_logs(self):
        csv_bytes = (
            b"wavenumber,absorbance\n"
            b"4000,0.05\n3500,0.10\n3000,0.55\n2500,0.12\n2000,0.08\n1720,0.72\n1500,0.09\n1000,0.06\n"
        )
        log_buf = io.StringIO()
        with redirect_stdout(log_buf):
            st, _, raw = self._req(
                "POST",
                "/api/import?name=CONFIDENTIAL_PATIENT_SAMPLE_999.csv&delimiter=auto",
                body=csv_bytes,
                headers={"Content-Type": "application/octet-stream"},
            )
        self.assertEqual(st, 200)
        self.assertNotIn("CONFIDENTIAL_PATIENT_SAMPLE_999", log_buf.getvalue())

        imp = json.loads(raw)
        self.assertEqual(imp["kind"], "mapping")
        wid = imp["workbook_id"]

        # Pre-inspection describe
        st_d, _, raw_d = self._req(
            "POST",
            "/api/map/describe",
            body={
                "workbook_id": wid,
                "mapping": {
                    "sheet": "CSV",
                    "start_row": 2,
                    "end_row": 9,
                    "wavenumber_column": "A",
                    "intensity_column": "B",
                },
            },
        )
        self.assertEqual(st_d, 200)
        desc = json.loads(raw_d)
        self.assertEqual(desc["x_order"], "strictly_decreasing")
        self.assertEqual(desc["point_count"], 8)

        # Map with explicit units
        st_m, _, raw_m = self._req(
            "POST",
            "/api/map",
            body={
                "workbook_id": wid,
                "mapping": {
                    "sheet": "CSV",
                    "start_row": 2,
                    "end_row": 9,
                    "wavenumber_column": "A",
                    "intensity_column": "B",
                    "x_unit": "cm-1",
                    "y_mode": "absorbance",
                },
            },
        )
        self.assertEqual(st_m, 200)
        series = json.loads(raw_m)["series"][0]

        # Analyze with AsLS baseline + band window
        st_a, _, raw_a = self._req(
            "POST",
            "/api/analyze",
            body={
                "series": series,
                "baseline_method": "asls",
                "asls_lambda": 1e4,
                "band_window": [1500.0, 2000.0],
            },
        )
        self.assertEqual(st_a, 200)
        res = json.loads(raw_a)
        self.assertEqual(res["metrics"]["peak_count"], 2)
        self.assertIsNotNone(res["band_integration"])

        # Project export & validate roundtrip
        st_pe, _, raw_pe = self._req(
            "POST",
            "/api/project/export",
            body={"series_list": [series], "settings": {"baseline_method": "rubberband"}},
        )
        self.assertEqual(st_pe, 200)
        project_obj = json.loads(raw_pe)
        st_pv, _, raw_pv = self._req("POST", "/api/project/validate", body={"project": project_obj})
        self.assertEqual(st_pv, 200)
        self.assertEqual(json.loads(raw_pv)["settings"]["baseline_method"], "rubberband")

    def test_security_rejects_bad_host_origin_sec_fetch_nan_and_huge_int(self):
        # Bad Host (DNS rebinding guard)
        st, _, _ = self._req("GET", "/api/health", headers={"Host": "evil.example.com"})
        self.assertEqual(st, 403)

        # Bad Origin on POST
        st, _, _ = self._req(
            "POST",
            "/api/analyze",
            body={"series": {}},
            headers={"Origin": "https://evil.example.com"},
        )
        self.assertEqual(st, 403)

        # Cross-site Sec-Fetch-Site on GET /api/*
        st, _, _ = self._req("GET", "/api/sources", headers={"Sec-Fetch-Site": "cross-site"})
        self.assertEqual(st, 403)

        # NaN in JSON rejected
        st, _, raw = self._req("POST", "/api/analyze", body=b'{"series": NaN}', headers={"Content-Type": "application/json"})
        self.assertEqual(st, 400)
        self.assertIn("NaN", json.loads(raw)["error"])

        # >100-digit integer rejected
        huge = ("9" * 105).encode("ascii")
        st, _, raw = self._req("POST", "/api/analyze", body=b'{"x": ' + huge + b"}", headers={"Content-Type": "application/json"})
        self.assertEqual(st, 400)
        self.assertIn("100", json.loads(raw)["error"])


class TestPublicAPIMode(unittest.TestCase, _ServerMixin):
    def setUp(self):
        self._start_server(
            {
                "FTIR_PUBLIC_ORIGIN": "https://ftir.mehmetsolak.cc",
                "FTIR_SOURCE_IDS": "ref_lignocellulosic_atr",
            }
        )

    def tearDown(self):
        self._stop_server()

    def test_public_mode_host_origin_and_source_filtering(self):
        # Localhost Host rejected in public mode
        st_bad, _, _ = self._req("GET", "/api/health", headers={"Host": f"127.0.0.1:{self.port}"})
        self.assertEqual(st_bad, 403)

        # Configured public host accepted
        st_ok, _, raw_ok = self._req("GET", "/api/health", headers={"Host": "ftir.mehmetsolak.cc"})
        self.assertEqual(st_ok, 200)
        self.assertEqual(json.loads(raw_ok)["mode"], "public")

        # Source filtering via FTIR_SOURCE_IDS
        st_src, _, raw_src = self._req("GET", "/api/sources", headers={"Host": "ftir.mehmetsolak.cc"})
        self.assertEqual(st_src, 200)
        items = json.loads(raw_src)
        self.assertEqual([i["id"] for i in items], ["ref_lignocellulosic_atr"])

        # Public HTTPS Origin accepted; HTTP Origin rejected
        st_post_bad, _, _ = self._req(
            "POST",
            "/api/project/validate",
            body={"project": {}},
            headers={"Host": "ftir.mehmetsolak.cc", "Origin": "http://ftir.mehmetsolak.cc"},
        )
        self.assertEqual(st_post_bad, 403)

        st_post_ok, _, _ = self._req(
            "POST",
            "/api/project/validate",
            body={"project": {}},
            headers={"Host": "ftir.mehmetsolak.cc", "Origin": "https://ftir.mehmetsolak.cc"},
        )
        self.assertEqual(st_post_ok, 400)  # Reached validator (not 403)

    def test_v041_public_security_host_origin_rate_limit_and_startup_guard(self):
        # Host: evil.com cannot be bypassed with X-Forwarded-Host
        st_evil, _, _ = self._req(
            "GET",
            "/api/health",
            headers={"Host": "evil.com", "X-Forwarded-Host": "ftir.mehmetsolak.cc"},
        )
        self.assertEqual(st_evil, 403)

        # Port mismatch origin rejected even with X-Forwarded-Proto: https
        st_port, _, _ = self._req(
            "POST",
            "/api/project/validate",
            body={"project": {}},
            headers={
                "Host": "ftir.mehmetsolak.cc",
                "Origin": "https://ftir.mehmetsolak.cc:8443",
                "X-Forwarded-Proto": "https",
            },
        )
        self.assertEqual(st_port, 403)

        # Server header has no trailing space and reports current v0.5.1 + max_upload_mib=8
        st_h, hdrs_h, raw_h = self._req("GET", "/api/health", headers={"Host": "ftir.mehmetsolak.cc"})
        self.assertEqual(st_h, 200)
        self.assertEqual(hdrs_h.get("server"), "EZFTIR/0.5.1")
        health_pub = json.loads(raw_h)
        self.assertEqual(health_pub["version"], "0.5.1")
        self.assertEqual(health_pub["max_upload_mib"], 8)

        # HEAD / and HEAD /api/health return 200 with full CSP/security headers and empty body
        st_hd, hdrs_hd, raw_hd = self._req("HEAD", "/", headers={"Host": "ftir.mehmetsolak.cc"})
        self.assertEqual(st_hd, 200)
        self.assertEqual(raw_hd, b"")
        self.assertIn("default-src 'self'", hdrs_hd.get("content-security-policy", ""))
        self.assertEqual(hdrs_hd.get("x-content-type-options"), "nosniff")

        # Unsupported methods return 405 with security headers + Allow
        for meth in ("PUT", "DELETE", "OPTIONS"):
            st_m, hdrs_m, _ = self._req(meth, "/api/health", headers={"Host": "ftir.mehmetsolak.cc"})
            self.assertEqual(st_m, 405)
            self.assertIn("HEAD", hdrs_m.get("allow", ""))
            self.assertIn("default-src 'self'", hdrs_m.get("content-security-policy", ""))

        # Transfer-Encoding + Content-Length request smuggling attempt rejected with 400
        st_te, _, _ = self._req(
            "POST",
            "/api/audit-table",
            body=b'{"table_text":"1510,lignin"}',
            headers={
                "Host": "ftir.mehmetsolak.cc",
                "Origin": "https://ftir.mehmetsolak.cc",
                "Content-Type": "application/json",
                "Transfer-Encoding": "chunked",
            },
        )
        self.assertEqual(st_te, 400)

        # Rotating leftmost X-Forwarded-For IP cannot bypass rate limiter (rightmost untrusted IP wins)
        got_429 = False
        for i in range(110):
            st_rl, _, _ = self._req(
                "GET",
                "/api/health",
                headers={
                    "Host": "ftir.mehmetsolak.cc",
                    "X-Forwarded-For": f"203.0.113.{i % 250}, 198.51.100.77",
                },
            )
            if st_rl == 429:
                got_429 = True
                break
        self.assertTrue(got_429, "Rate limiter must trigger 429 despite spoofed leftmost X-Forwarded-For")

        # Startup guard: public_mode on non-loopback without FTIR_PUBLIC_ORIGIN must fail fast
        old_orig = os.environ.pop("FTIR_PUBLIC_ORIGIN", None)
        try:
            with self.assertRaises(ValueError):
                create_server(port=0, bind="0.0.0.0", public_mode=True)
        finally:
            if old_orig is not None:
                os.environ["FTIR_PUBLIC_ORIGIN"] = old_orig


class TestV04QuickInterpretAndDatabaseAPI(unittest.TestCase, _ServerMixin):
    def setUp(self):
        self._start_server()

    def tearDown(self):
        self._stop_server()

    def test_presets_quick_interpret_spa_jdx_eu_csv_and_exports(self):
        st_pr, _, raw_pr = self._req("GET", "/api/presets")
        self.assertEqual(st_pr, 200)
        presets = json.loads(raw_pr)["presets"]
        self.assertGreaterEqual(len(presets), 5)

        # 1. Preset SPEC0001 (Avicel ATR)
        st_q1, _, raw_q1 = self._req("POST", "/api/quick-interpret", body={"spectrum_id": "SPEC0001"})
        self.assertEqual(st_q1, 200)
        q1 = json.loads(raw_q1)
        self.assertEqual(q1["modality_hint"]["likely_mode"], "ATR_likely")
        self.assertTrue(q1["fresnel_kk"]["available"])
        self.assertGreater(q1["fresnel_kk"]["co_shift_cm1"], 10.0)
        self.assertEqual(q1["matches"]["items"][0]["spectrum_id"], "SPEC0001")
        self.assertTrue(len(q1["matches"]["items"][0]["overlay_points"]) >= 50)
        bib = q1["exports"]["bibtex_ascii"]
        self.assertTrue(len(bib) > 40 and all(ord(c) < 128 for c in bib))
        self.assertIn("wavenumber_cm1", q1["exports"]["peaks_csv"])

        # 2. Preset SPEC0073 (Decayed pine -> LOI* warning)
        st_q2, _, raw_q2 = self._req("POST", "/api/quick-interpret", body={"spectrum_id": "SPEC0073"})
        self.assertEqual(st_q2, 200)
        q2 = json.loads(raw_q2)
        self.assertTrue(q2["loi_star"]["loi_inversion_warning"])
        self.assertLess(q2["loi_star"]["loi_star"], q2["loi_star"]["loi_classic"])

        # 3. Synthetic .SPA binary upload via content_base64
        npts = 180
        buf = bytearray(512 + npts * 4)
        buf[0 : len(SPA_MAGIC)] = SPA_MAGIC
        buf[30:44] = b"Upload SPA OK "
        struct.pack_into("<H", buf, 294, 2)
        struct.pack_into("<HII", buf, 304, 2, 352, 140)
        struct.pack_into("<HII", buf, 320, 3, 512, npts * 4)
        struct.pack_into("<I", buf, 356, npts)
        struct.pack_into("<B", buf, 360, 1)
        struct.pack_into("<B", buf, 364, 17)
        struct.pack_into("<ff", buf, 368, 4000.0, 420.0)
        for i in range(npts):
            wn = 4000.0 - 20.0 * i
            val = 0.04 + 0.35 * (1.0 / (1.0 + ((wn - 1030.0) / 35.0) ** 2)) + 0.15 * (1.0 / (1.0 + ((wn - 3340.0) / 90.0) ** 2))
            struct.pack_into("<f", buf, 512 + i * 4, val)
        st_spa, _, raw_spa = self._req(
            "POST",
            "/api/quick-interpret",
            body={"filename": "sample_atr.SPA", "content_base64": base64.b64encode(bytes(buf)).decode("ascii")},
        )
        self.assertEqual(st_spa, 200)
        q_spa = json.loads(raw_spa)
        self.assertEqual(q_spa["input_summary"]["format"], "thermo_spa")
        self.assertGreaterEqual(q_spa["input_summary"]["n_points"], 100)

        # 4. JCAMP-DX upload via content_base64
        jdx_lines = [
            "##TITLE=Upload JCAMP Test",
            "##JCAMP-DX=4.24",
            "##XUNITS=1/CM",
            "##YUNITS=ABSORBANCE",
            "##FIRSTX=4000.0",
            "##LASTX=600.0",
            "##NPOINTS=171",
            "##XFACTOR=1.0",
            "##YFACTOR=0.001",
            "##XYDATA=(X++(Y..Y))",
        ]
        for i in range(171):
            wn = 4000.0 - 20.0 * i
            y_int = int(round(50 + 300 / (1.0 + ((wn - 1055.0) / 40.0) ** 2)))
            jdx_lines.append("%.1f %d" % (wn, y_int))
        jdx_lines.append("##END=")
        jdx_bytes = ("\n".join(jdx_lines) + "\n").encode("ascii")
        st_jdx, _, raw_jdx = self._req(
            "POST",
            "/api/quick-interpret",
            body={"filename": "cellulose.jdx", "content_base64": base64.b64encode(jdx_bytes).decode("ascii")},
        )
        self.assertEqual(st_jdx, 200)
        self.assertEqual(json.loads(raw_jdx)["input_summary"]["format"], "jcamp_dx")

        # 5. European semicolon + decimal-comma CSV text upload
        eu_rows = ["Wavenumber;Absorbance"] + [
            "%.1f;%.4f" % (4000.0 - 20.0 * i, 0.05 + 0.4 / (1.0 + ((4000.0 - 20.0 * i - 1030.0) / 40.0) ** 2))
            for i in range(170)
        ]
        eu_text = "\n".join(r.replace(".", ",") for r in eu_rows)
        st_eu, _, raw_eu = self._req("POST", "/api/quick-interpret", body={"filename": "eu_test.csv", "text": eu_text})
        self.assertEqual(st_eu, 200)
        self.assertEqual(json.loads(raw_eu)["input_summary"]["format"], "delimited_text")

    def test_db_explorer_endpoints_table_auditor_and_export_security(self):
        st_s, _, raw_s = self._req("GET", "/api/db/summary")
        self.assertEqual(st_s, 200)
        summ = json.loads(raw_s)
        self.assertGreaterEqual(summ["counts"]["spectra"], 2200)
        self.assertIn("facets", summ)

        st_sp, _, raw_sp = self._req("GET", "/api/db/spectra?q=pine&limit=5")
        self.assertEqual(st_sp, 200)
        self.assertGreaterEqual(json.loads(raw_sp)["total"], 10)

        st_one, _, raw_one = self._req("GET", "/api/db/spectra/SPEC0001?points=1&max_points=200")
        self.assertEqual(st_one, 200)
        one = json.loads(raw_one)
        self.assertLessEqual(len(one["points"]), 205)

        st_m, _, raw_m = self._req("POST", "/api/db/match", body={"points": one["points"], "y_mode": one["y_mode_orig"], "sampling_mode": "ATR-Diamond", "top_k": 3})
        self.assertEqual(st_m, 200)
        self.assertEqual(len(json.loads(raw_m)["matches"]), 3)

        st_ob, _, raw_ob = self._req("GET", "/api/db/observations?wn_min=1505&wn_max=1515&limit=10")
        self.assertEqual(st_ob, 200)
        self.assertGreaterEqual(json.loads(raw_ob)["total"], 50)

        st_b, _, raw_b = self._req("GET", "/api/db/bands")
        self.assertEqual(st_b, 200)
        self.assertEqual(json.loads(raw_b)["total"], 103)

        st_mis, _, raw_mis = self._req("GET", "/api/db/misassignments?limit=20")
        self.assertEqual(st_mis, 200)
        self.assertGreaterEqual(json.loads(raw_mis)["total"], 60)

        st_cl, _, raw_cl = self._req("GET", "/api/db/simplex-cloud")
        self.assertEqual(st_cl, 200)
        self.assertGreaterEqual(json.loads(raw_cl)["count"], 2200)

        # Table Auditor
        st_au, _, raw_au = self._req(
            "POST",
            "/api/audit-table",
            body={"table_text": "2360,Alkyne C#C stretching\n1325,Syringyl ring", "feedstock_hint": "softwood", "sampling_mode": "ATR-Diamond"},
        )
        self.assertEqual(st_au, 200)
        au = json.loads(raw_au)
        self.assertFalse(au["passed"])
        self.assertGreaterEqual(au["error_count"], 2)

        # Open CSV export allowed; path traversal blocked
        st_ex, hdrs_ex, raw_ex = self._req("GET", "/api/db/export/biomass_ftir_spectra_manifest.csv")
        self.assertEqual(st_ex, 200)
        self.assertIn("attachment", hdrs_ex.get("content-disposition", ""))
        self.assertIn(b"spectrum_id", raw_ex[:200])

        st_trav, _, _ = self._req("GET", "/api/db/export/..%2Fftir_app%2Fserver.py")
        self.assertEqual(st_trav, 404)

    def test_v041_hardening_fts5_bad_inputs_quick_parse_and_full_bridge(self):
        # Adversarial FTS5 queries & huge offset must return 200, never 500
        from urllib.parse import quote as _q
        for q in ("O-H", "C=O", "10.1039/d2cs00569g", "AND", "foo:bar", "***", '"'):
            st, _, raw = self._req("GET", "/api/db/spectra?q=" + _q(q))
            self.assertEqual(st, 200, f"FTS5 query {q!r} failed")
            self.assertIn("items", json.loads(raw))
        st_off, _, raw_off = self._req("GET", "/api/db/spectra?q=pine&offset=" + str(10**30))
        self.assertEqual(st_off, 200)
        self.assertEqual(json.loads(raw_off)["items"], [])

        # Invalid numeric query params return 400
        self.assertEqual(self._req("GET", "/api/db/spectra?temp_min=NaN")[0], 400)
        self.assertEqual(self._req("GET", "/api/db/spectra/SPEC0001?points=1&max_points=-5")[0], 400)

        # Full lossless bridge endpoint for DB spectra (SPEC0001 = 7468 pts; SPEC2236 DRIFTS normalized for Lab)
        st_full, _, raw_full = self._req("GET", "/api/db/spectra/SPEC0001?points=1&full=1")
        self.assertEqual(st_full, 200)
        full_sp = json.loads(raw_full)
        self.assertGreaterEqual(len(full_sp["lab_points"]), 7000)
        self.assertEqual(full_sp["lab_y_mode"], "absorbance")

        st_dr, _, raw_dr = self._req("GET", "/api/db/spectra/SPEC2236?points=1&full=1")
        self.assertEqual(st_dr, 200)
        dr_sp = json.loads(raw_dr)
        self.assertEqual(dr_sp["lab_y_mode"], "absorbance")
        self.assertGreaterEqual(len(dr_sp["lab_points"]), 1000)

        # SPEC2236 DRIFTS must disable Fresnel-KK with applicable=False
        st_qdr, _, raw_qdr = self._req("POST", "/api/quick-interpret", body={"spectrum_id": "SPEC2236"})
        self.assertEqual(st_qdr, 200)
        qdr = json.loads(raw_qdr)
        self.assertFalse(qdr["fresnel_kk"]["applicable"])
        self.assertFalse(qdr["fresnel_kk"]["available"])

        # POST /api/quick-parse returns lossless points for uploaded files
        csv_txt = "Wavenumber,Absorbance\n" + "\n".join(
            f"{4000.0 - 10.0 * i:.1f},{0.05 + 0.3 / (1.0 + ((4000.0 - 10.0 * i - 1030.0) / 40.0) ** 2):.5f}"
            for i in range(360)
        )
        st_qp, _, raw_qp = self._req("POST", "/api/quick-parse", body={"filename": "full_test.csv", "text": csv_txt})
        self.assertEqual(st_qp, 200)
        qp = json.loads(raw_qp)
        self.assertEqual(qp["n_points"], 360)
        self.assertEqual(qp["y_mode"], "absorbance")

        # %T = 0.0 spectrum must succeed without NaN/None JSON crash
        pct_t_pts = [[4000.0 - 20.0 * i, 0.0 if i == 50 else 80.0 - 30.0 / (1.0 + ((4000.0 - 20.0 * i - 1030.0) / 40.0) ** 2)] for i in range(180)]
        st_t0, _, raw_t0 = self._req("POST", "/api/quick-interpret", body={"points": pct_t_pts, "y_mode": "transmittance_pct"})
        self.assertEqual(st_t0, 200)
        self.assertIn("input_summary", json.loads(raw_t0))

        # Malformed payloads rejected cleanly with 400 (never 500 or socket drop)
        self.assertEqual(self._req("POST", "/api/quick-interpret", body=b'{"x": 1e400}', headers={"Content-Type": "application/json"})[0], 400)
        self.assertEqual(self._req("POST", "/api/quick-interpret", body={"points": [[1]] * 25})[0], 400)
        self.assertEqual(self._req("POST", "/api/quick-interpret", body={"spectrum_id": "SPEC0001", "top_k": True})[0], 400)
        self.assertEqual(self._req("POST", "/api/audit-table", body={"table_text": "1510,lignin", "feedstock_hint": 123})[0], 400)

    def test_real_world_quantized_weak_atr_calcite_quick_interpret_and_version(self):
        import math

        def gauss(w, c, amp, fwhm):
            s = fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))
            return amp * math.exp(-0.5 * ((w - c) / s) ** 2)

        # Realistic 3-decimal tab-delimited weak-contact diamond ATR lignocellulosic waste + calcite
        lines = []
        for i in range(3530):
            w = 3998.03 - 1.0196 * i
            a = (
                gauss(w, 3322.0, 0.035, 320.0)
                + gauss(w, 2922.0, 0.016, 75.0)
                + gauss(w, 2057.0, 0.006, 55.0)  # diamond ATR 2-phonon artifact
                + gauss(w, 1632.0, 0.022, 80.0)
                + gauss(w, 1507.0, 0.008, 20.0)
                + gauss(w, 1420.0, 0.036, 95.0)  # CaCO3 v3 + cellulose/lignin
                + gauss(w, 1372.0, 0.003, 18.0)
                + gauss(w, 1245.0, 0.010, 40.0)
                + gauss(w, 1158.0, 0.012, 32.0)  # cellulose C-O-C bridge
                + gauss(w, 1027.0, 0.084, 105.0)
                + gauss(w, 873.0, 0.015, 14.0)  # CaCO3 v2
                + gauss(w, 897.0, 0.0016, 12.0)  # weak cellulose 897 near quantization floor
                + gauss(w, 710.0, 0.0032, 12.0)  # weak CaCO3 v4
                + gauss(w, 556.0, 0.019, 85.0)
            )
            t_val = round(10.0 ** (-a), 3)
            lines.append(f"{w:.5f}\t{t_val:.3f}")
        raw_bytes = ("\r\n".join(lines) + "\r\n").encode("utf-8")

        st, _, raw = self._req(
            "POST",
            "/api/quick-interpret",
            body={
                "filename": "waste_atr.txt",
                "content_base64": base64.b64encode(raw_bytes).decode("ascii"),
            },
        )
        self.assertEqual(st, 200)
        res = json.loads(raw)
        self.assertEqual(res["input_summary"]["y_mode_detected"], "transmittance_frac")
        self.assertEqual(res["input_summary"]["sampling_mode_used"], "ATR-Diamond")
        self.assertEqual(res["input_summary"]["analysis_window"], 11)
        self.assertTrue(res["input_summary"]["signal_quality"]["quantized_export"])
        self.assertTrue(res["input_summary"]["signal_quality"]["weak_signal"])

        # Real peaks detected and assigned; diamond 2057 quarantined
        self.assertGreaterEqual(len(res["peaks"]), 9)
        self.assertGreaterEqual(res["kb_summary"]["matched_peaks_0th"], 8)
        peak_wns = [round(p["wavenumber_cm1"]) for p in res["peaks"]]
        for expected in (3322, 2922, 1632, 1507, 1420, 1245, 1027, 873, 556):
            self.assertTrue(any(abs(w - expected) <= 5 for w in peak_wns), f"Missing {expected} in {peak_wns}")
        diam_peaks = [p for p in res["peaks"] if 2000 <= p["wavenumber_cm1"] <= 2120]
        self.assertTrue(diam_peaks and all(p.get("quarantined_artifact") for p in diam_peaks))

        # Carbonate interference guards suppress unphysical LOI/LOI* blow-up with warning
        loi = res["loi_star"]
        self.assertTrue(loi["carbonate_interference"])
        self.assertTrue(loi["loi_inversion_warning"])
        self.assertEqual(loi["warning_code"], "carbonate_1420_873_interference")
        self.assertIsNone(loi["loi_classic"])
        self.assertIsNone(loi["loi_star"])
        self.assertIsNotNone(loi["tci_classic"])

        # Markdown export headers dynamically report current v0.5.1 (not stale v0.4.0)
        md_en = res["exports"]["report_markdown_en"]
        md_tr = res["exports"]["report_markdown_tr"]
        self.assertIn("# EZFTIR v0.5.1 Quick Interpret Report", md_en)
        self.assertIn("# EZFTIR v0.5.1 Hızlı Yorum Raporu", md_tr)
        self.assertNotIn("v0.4.0", md_en)
        self.assertNotIn("v0.4.0", md_tr)

        # Peak areas strictly non-negative, BIO25/BIO46 calcite bands primary (profile includes calcite), BIO70 not false-positive
        for pk in res["peaks"]:
            if pk.get("area_above_chord") is not None:
                self.assertGreaterEqual(pk["area_above_chord"], 0.0)
        self.assertEqual(res["input_summary"]["profile_used"], "raw_lignocellulosic_general")
        pk1420 = next(p for p in res["peaks"] if 1405 <= p["wavenumber_cm1"] <= 1445)
        pk873 = next(p for p in res["peaks"] if 865 <= p["wavenumber_cm1"] <= 884)
        self.assertEqual((pk1420.get("kb_primary") or {}).get("band_id"), "BIO25")
        self.assertEqual((pk1420.get("kb_secondary") or {}).get("band_id"), "BIO24")
        self.assertEqual((pk873.get("kb_primary") or {}).get("band_id"), "BIO46")
        bio70 = next(b for b in res["dark_matter"]["dark_matter_bands"] if b["band_id"] == "BIO70")
        self.assertFalse(bio70["present"])

        # /api/analyze supports opt-in resolve_tied_plateaus and matches Quick Interpret peaks
        st_qp, _, raw_qp = self._req(
            "POST",
            "/api/quick-parse",
            body={"filename": "waste_atr.txt", "content_base64": base64.b64encode(raw_bytes).decode("ascii")},
        )
        self.assertEqual(st_qp, 200)
        parsed_lab = json.loads(raw_qp)
        st_an, _, raw_an = self._req(
            "POST",
            "/api/analyze",
            body={
                "series": {
                    "id": "lab-handoff",
                    "label": parsed_lab["label"],
                    "source_units": {"x": "cm-1", "y": parsed_lab["y_mode"]},
                    "points": parsed_lab["points"],
                },
                "target_y_mode": "absorbance",
                "window": res["input_summary"]["analysis_window"],
                "peak_min_distance_cm1": 12.0,
                "peak_max_count": 28,
                "kb_profile": res["input_summary"]["profile_used"],
                "sampling_mode_hint": res["input_summary"]["kb_sampling_mode_hint"],
                "resolve_tied_plateaus": True,
            },
        )
        self.assertEqual(st_an, 200)
        an_lab = json.loads(raw_an)
        self.assertEqual(
            [round(p["wavenumber_cm1"], 2) for p in an_lab["peaks"]],
            [round(p["wavenumber_cm1"], 2) for p in res["peaks"]],
        )
        self.assertEqual(
            self._req(
                "POST",
                "/api/analyze",
                body={
                    "series": {"id": "b", "label": "b", "source_units": {"x": "cm-1", "y": "absorbance"}, "points": [[4000, 0.1], [3000, 0.2], [2000, 0.3], [1500, 0.2], [1000, 0.1]]},
                    "resolve_tied_plateaus": "yes",
                },
            )[0],
            400,
        )

        # DB weak-contact spectra (SPEC0083 previously 0 peaks, SPEC0075 previously 1 peak) now detect rich peaks
        for sid, min_peaks in (("SPEC0083", 8), ("SPEC0075", 8)):
            st_db, _, raw_db = self._req("POST", "/api/quick-interpret", body={"spectrum_id": sid})
            self.assertEqual(st_db, 200)
            q_db = json.loads(raw_db)
            self.assertGreaterEqual(len(q_db["peaks"]), min_peaks, f"{sid} expected >={min_peaks} peaks")


if __name__ == "__main__":
    unittest.main()
