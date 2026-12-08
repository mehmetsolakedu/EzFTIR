"""Unit tests for EZFTIR v3.0 Dual-Core SQLite Biomass FTIR Database and Thermo .SPA parser."""

import io
import struct
import threading
import unittest
import zipfile
from pathlib import Path

from ftir_app.db import (
    BiomassFTIRDB,
    DEFAULT_DB_PATH,
    _sampling_family,
    compute_fingerprint_d1,
    decode_xy_blob,
    encode_xy_blob,
)
from ftir_app.formats import parse_jcamp_bytes, parse_spa_bytes
from ftir_app.formats.spa import SPA_MAGIC
from ftir_app.readers import auto_parse_spectrum_bytes


def _make_minimal_spa(npts: int = 16, first_x: float = 4000.0, last_x: float = 400.0, y_code: int = 17) -> bytes:
    buf = bytearray(512 + npts * 4)
    buf[0 : len(SPA_MAGIC)] = SPA_MAGIC
    title = b"Synthetic Test SPA"
    buf[30 : 30 + len(title)] = title
    struct.pack_into("<H", buf, 294, 2)  # 2 key entries
    hdr_off = 352
    data_off = 512
    struct.pack_into("<HII", buf, 304, 2, hdr_off, 140)
    struct.pack_into("<HII", buf, 320, 3, data_off, npts * 4)
    struct.pack_into("<I", buf, hdr_off + 4, npts)
    struct.pack_into("<B", buf, hdr_off + 8, 1)  # cm-1
    struct.pack_into("<B", buf, hdr_off + 12, y_code)
    struct.pack_into("<ff", buf, hdr_off + 16, first_x, last_x)
    for i in range(npts):
        struct.pack_into("<f", buf, data_off + i * 4, 0.05 + 0.01 * i)
    return bytes(buf)


class TestDBv3AndSPA(unittest.TestCase):
    def test_sqlite_db_summary_counts_and_purity(self):
        with BiomassFTIRDB(DEFAULT_DB_PATH) as db:
            summ = db.summary()
            counts = summ["counts"]
            self.assertGreaterEqual(counts["spectra"], 2000)
            self.assertGreaterEqual(counts["band_observations"], 8500)
            self.assertEqual(counts["canonical_bands"], 103)
            self.assertEqual(counts["profiles"], 21)
            self.assertGreaterEqual(counts["misassignment_audit"], 60)
            self.assertEqual(summ["meta"]["db_version"], "4.0.3")
            self.assertEqual(counts["spectra"], 2238)
            self.assertEqual(summ["meta"]["scope"], "strictly_lignocellulosic_biomass")
            self.assertEqual(_sampling_family("mixed_ATR_KBr"), "mixed")
            self.assertEqual(_sampling_family("Gas-Phase-Transmission"), "gas")
            self.assertEqual(_sampling_family("ATR-Diamond"), "atr")
            self.assertEqual(_sampling_family("KBr"), "kbr")
            self.assertEqual(_sampling_family("DRIFTS"), "drifts")
            # Coblentz-copyrighted SPEC2239 excluded; SPEC2237/SPEC2238 tagged Gas-Phase-Transmission
            self.assertIsNone(db.get_spectrum("SPEC2239", include_points=False))
            sp2237 = db.get_spectrum("SPEC2237", include_points=False)
            sp2238 = db.get_spectrum("SPEC2238", include_points=False)
            self.assertEqual(sp2237["sampling_mode"], "Gas-Phase-Transmission")
            self.assertEqual(sp2238["sampling_mode"], "Gas-Phase-Transmission")
            self.assertEqual(sp2238["license"], "NIST-SRD-69")
            cloud = db.get_simplex_cloud()
            self.assertEqual(len(cloud), counts["spectra"])
            self.assertEqual(len(db.get_band_summary()), 103)
            self.assertGreaterEqual(db.get_misassignments()["total"], 60)

    def test_blob_roundtrip_and_fingerprint_determinism(self):
        pts = [[4000.0 - 2.0 * i, 0.1 + 0.4 * ((i % 25) / 25.0)] for i in range(1801)]
        blob = encode_xy_blob(pts)
        dec = decode_xy_blob(blob)
        self.assertEqual(len(dec), len(pts))
        self.assertAlmostEqual(dec[0][0], 4000.0, places=3)
        self.assertAlmostEqual(dec[-1][0], 400.0, places=3)
        self.assertAlmostEqual(dec[10][1], pts[10][1], places=5)
        fp1, lo1, hi1 = compute_fingerprint_d1(pts, "absorbance")
        fp2, lo2, hi2 = compute_fingerprint_d1(list(reversed(pts)), "absorbance")
        self.assertEqual(fp1, fp2)
        self.assertEqual((lo1, hi1), (650.0, 1800.0))

    def test_fts5_multiaxis_search_and_observations(self):
        with BiomassFTIRDB(DEFAULT_DB_PATH) as db:
            res_pine = db.search_spectra(q="pine", feedstock_class="softwood", limit=10)
            self.assertGreaterEqual(res_pine["total"], 10)
            res_htc = db.search_spectra(treatment_class="hydrochar_htc", temp_min=200.0, temp_max=260.0)
            self.assertGreaterEqual(res_htc["total"], 10)
            for it in res_htc["items"]:
                self.assertGreaterEqual(it["temp_c"], 200.0)
                self.assertEqual(it["license"], "CC-BY-4.0")
            obs_lignin = db.search_observations(canonical_band_id="BIO22", wn_min=1500, wn_max=1520, limit=15)
            self.assertGreaterEqual(obs_lignin["total"], 100)

    def test_fingerprint_matching_self_and_cross_mode_guard(self):
        with BiomassFTIRDB(DEFAULT_DB_PATH) as db:
            sp = db.get_spectrum("SPEC0001", include_points=True)
            self.assertIsNotNone(sp)
            # Same-mode query
            m_same = db.match_spectrum(sp["points"], sp["y_mode_orig"], "ATR-Diamond", top_k=5)
            self.assertEqual(m_same["matches"][0]["spectrum_id"], "SPEC0001")
            self.assertGreaterEqual(m_same["matches"][0]["similarity_d1"], 0.999)
            self.assertEqual(m_same["matches"][0]["optical_mode_match"], "exact")
            # Cross-mode query must flag caution explicitly
            m_cross = db.match_spectrum(sp["points"], sp["y_mode_orig"], "KBr", top_k=5)
            self.assertEqual(m_cross["matches"][0]["optical_mode_match"], "cross_mode_caution")
            # Source-diversified match ensures distinct sources
            m_div = db.match_spectrum(sp["points"], sp["y_mode_orig"], "ATR-Diamond", top_k=5, max_per_source=1)
            cites = [m["cite_key"] for m in m_div["matches"]]
            self.assertEqual(len(cites), len(set(cites)))

    def test_jcamp_dx_parser_affn_asdf_and_ntuples_rejection(self):
        affn = (
            "##TITLE=Synthetic Cellulose Test\n"
            "##JCAMP-DX=4.24\n"
            "##DATA TYPE=INFRARED SPECTRUM\n"
            "##XUNITS=1/CM\n"
            "##YUNITS=ABSORBANCE\n"
            "##FIRSTX=4000.0\n"
            "##LASTX=3982.0\n"
            "##NPOINTS=10\n"
            "##XFACTOR=1.0\n"
            "##YFACTOR=0.001\n"
            "##XYDATA=(X++(Y..Y))\n"
            "4000.0 100 120 150 180 160\n"
            "3990.0 140 130 120 115 110\n"
            "##END=\n"
        ).encode("ascii")
        parsed = parse_jcamp_bytes(affn, "synth.jdx")
        self.assertEqual(parsed["n_points"], 10)
        self.assertEqual(parsed["y_mode"], "absorbance")
        self.assertAlmostEqual(parsed["points"][0][0], 4000.0, places=3)
        self.assertAlmostEqual(parsed["points"][0][1], 0.1, places=5)
        self.assertAlmostEqual(parsed["points"][-1][0], 3982.0, places=3)
        self.assertAlmostEqual(parsed["points"][-1][1], 0.11, places=5)

        # ASDF SQZ + DIF + DUP test (100, +10 repeated 8x => 100..180, -5 => 175)
        asdf = (
            "##TITLE=ASDF Test\n"
            "##JCAMP-DX=4.24\n"
            "##XUNITS=1/CM\n"
            "##YUNITS=TRANSMITTANCE\n"
            "##FIRSTX=1000\n"
            "##LASTX=1018\n"
            "##NPOINTS=10\n"
            "##XFACTOR=1.0\n"
            "##YFACTOR=0.01\n"
            "##XYDATA=(X++(Y..Y))\n"
            "1000 A00J0Zn\n"
            "##END=\n"
        ).encode("ascii")
        p_asdf = parse_jcamp_bytes(asdf, "asdf.jdx")
        self.assertEqual(p_asdf["n_points"], 10)
        self.assertAlmostEqual(p_asdf["points"][0][1], 1.00, places=4)
        self.assertAlmostEqual(p_asdf["points"][1][1], 1.10, places=4)
        self.assertAlmostEqual(p_asdf["points"][8][1], 1.80, places=4)
        self.assertAlmostEqual(p_asdf["points"][9][1], 1.75, places=4)

        # Reject multi-dimensional ##NTUPLES
        ntuples = b"##TITLE=Bad\n##JCAMP-DX=5.0\n##NTUPLES=2D\n##END=\n"
        with self.assertRaises(ValueError):
            parse_jcamp_bytes(ntuples, "ntup.jdx")

    def test_spa_parser_valid_and_malformed_rejection(self):
        raw = _make_minimal_spa(npts=20, first_x=4000.0, last_x=400.0, y_code=17)
        parsed = parse_spa_bytes(raw, "test.spa")
        self.assertEqual(parsed["n_points"], 20)
        self.assertEqual(parsed["x_unit"], "cm-1")
        self.assertEqual(parsed["y_mode"], "absorbance")
        self.assertEqual(parsed["title"], "Synthetic Test SPA")
        self.assertAlmostEqual(parsed["points"][0][0], 4000.0, places=3)
        self.assertAlmostEqual(parsed["points"][-1][0], 400.0, places=3)

        with self.assertRaises(ValueError):
            parse_spa_bytes(b"Not an OMNIC file" * 30, "bad.spa")
        with self.assertRaises(ValueError):
            parse_spa_bytes(raw[:100], "trunc.spa")

    def test_v041_bounded_pool_fts5_quoting_and_offset_clamping(self):
        with BiomassFTIRDB(DEFAULT_DB_PATH) as db:
            # Concurrent queries must stay strictly within bounded pool size
            errors = []

            def worker():
                try:
                    db.search_spectra(q="pine", limit=3)
                    db.search_observations(q="lignin", limit=3)
                except Exception as exc:
                    errors.append(exc)

            threads = [threading.Thread(target=worker) for _ in range(24)]
            for t in threads:
                t.start()
            for t in threads:
                t.join(timeout=10)
            self.assertEqual(errors, [])
            self.assertLessEqual(db._pool.qsize(), db._pool.maxsize)

            # Adversarial FTS5 queries (punctuation, operators, DOIs, unbalanced quotes)
            adversarial = [
                "O-H", "C-H", "C=O", "10.1039/d2cs00569g", "AND", "OR", "NOT",
                "foo:bar", "***", "(pine", "cell'ulose", '"', '""', "a-b-c",
                "guaiacyl/syringyl", "1510+1600", "^lignin", "NEAR/3", "   ",
            ]
            for q in adversarial:
                r1 = db.search_spectra(q=q, limit=3)
                r2 = db.search_observations(q=q, limit=3)
                r3 = db.get_misassignments(q=q, limit=3)
                self.assertIn("items", r1)
                self.assertIn("items", r2)
                self.assertIn("items", r3)

            # Huge offset must clamp safely without sqlite3.OverflowError
            r_huge = db.search_spectra(q="pine", limit=5, offset=10**30)
            self.assertEqual(r_huge["items"], [])

    def test_v041_jcamp_dos_post_block_ldr_and_reader_hardening(self):
        # ASDF DUP amplification bomb must be rejected before allocating huge list
        dup_bomb = (
            "##TITLE=DUP Bomb\n##JCAMP-DX=4.24\n##XUNITS=1/CM\n##YUNITS=ABSORBANCE\n"
            "##FIRSTX=4000\n##LASTX=400\n##NPOINTS=10\n##XFACTOR=1\n##YFACTOR=1\n"
            "##XYDATA=(X++(Y..Y))\n4000 A00S999999\n##END=\n"
        ).encode("ascii")
        with self.assertRaises(ValueError):
            parse_jcamp_bytes(dup_bomb, "bomb.jdx")

        # Non-finite header value rejected
        inf_hdr = (
            "##TITLE=Inf\n##JCAMP-DX=4.24\n##FIRSTX=Inf\n##LASTX=400\n##NPOINTS=10\n"
            "##XYDATA=(X++(Y..Y))\n4000 1 2 3 4 5 6 7 8 9 10\n##END=\n"
        ).encode("ascii")
        with self.assertRaises(ValueError):
            parse_jcamp_bytes(inf_hdr, "inf.jdx")

        # Post-block ##$CUSTOM LDR must not clobber ##XYPOINTS parsing
        xypts_post = (
            "##TITLE=PostBlock\n##JCAMP-DX=4.24\n##XUNITS=1/CM\n##YUNITS=ABSORBANCE\n"
            "##XYPOINTS=(XY..XY)\n"
            + "\n".join("%.1f, %.4f" % (4000.0 - 20.0 * i, 0.1 + 0.002 * i) for i in range(25))
            + "\n##$CUSTOM=trailing_meta\n##END=\n"
        ).encode("ascii")
        parsed_post = parse_jcamp_bytes(xypts_post, "post.jdx")
        self.assertEqual(parsed_post["n_points"], 25)
        self.assertAlmostEqual(parsed_post["points"][0][0], 4000.0, places=2)

        # Quoted CSV + date header auto-parse succeeds; unquoted comma-in-comma rejected
        quoted_csv = (
            '"Date","2026-04-12"\n"Wavenumber","Absorbance"\n'
            + "\n".join('"%.1f","%.4f"' % (4000.0 - 20.0 * i, 0.05 + 0.01 * (i % 10)) for i in range(30))
        ).encode("utf-8")
        p_csv = auto_parse_spectrum_bytes(quoted_csv, "quoted.csv")
        self.assertEqual(p_csv["format"], "delimited_text")
        self.assertEqual(p_csv["n_points"], 30)

        ambig_comma = "\n".join("4000,5,0,12" for _ in range(30)).encode("utf-8")
        with self.assertRaises(ValueError):
            auto_parse_spectrum_bytes(ambig_comma, "bad_eu.csv")

        # .SPA reflectance mode (code 11) preserved and nm (code 4) converted to cm-1
        spa_refl = bytearray(_make_minimal_spa(npts=25, first_x=2500.0, last_x=15000.0, y_code=11))
        struct.pack_into("<B", spa_refl, 352 + 8, 4)  # nm
        p_spa = auto_parse_spectrum_bytes(bytes(spa_refl), "refl_nm.SPA")
        self.assertEqual(p_spa["y_mode"], "reflectance")
        self.assertAlmostEqual(p_spa["points"][0][0], 4000.0, places=1)

        # Spoofed-file_size ZIP bomb inside .xlsx must be caught by bounded streaming read
        zbuf = io.BytesIO()
        with zipfile.ZipFile(zbuf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("xl/workbook.xml", b"0" * (33 * 1024 * 1024))
        with self.assertRaises(ValueError):
            auto_parse_spectrum_bytes(zbuf.getvalue(), "bomb.xlsx")

    def test_v042_xlsx_zlib_utf16_dtd_negative_ss_sparse_and_utf16_csv(self):
        import time

        # 1. Corrupt DEFLATE stream in .xlsx must raise ValueError (never uncaught zlib.error)
        zbuf = io.BytesIO()
        with zipfile.ZipFile(zbuf, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("xl/workbook.xml", b"<workbook/>" * 40)
        corrupt = bytearray(zbuf.getvalue())
        corrupt[len(corrupt) // 2] ^= 0xFF
        corrupt[len(corrupt) // 2 + 1] ^= 0xAA
        with self.assertRaises(ValueError):
            auto_parse_spectrum_bytes(bytes(corrupt), "corrupt.xlsx")

        # 2. UTF-16LE XML DTD inside xl/sharedStrings.xml must be blocked structurally
        utf16_dtd = (
            '<?xml version="1.0" encoding="UTF-16"?>'
            '<!DOCTYPE sst [<!ENTITY e1 "EXPANDED">]>'
            '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><si><t>&e1;</t></si></sst>'
        ).encode("utf-16")
        z_dtd = io.BytesIO()
        with zipfile.ZipFile(z_dtd, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("xl/sharedStrings.xml", utf16_dtd)
            zf.writestr("xl/_rels/workbook.xml.rels", b'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"/>')
            zf.writestr("xl/workbook.xml", b'<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheets/></workbook>')
        with self.assertRaises(ValueError):
            auto_parse_spectrum_bytes(z_dtd.getvalue(), "utf16_dtd.xlsx")

        # 3. Negative sharedStrings index <v>-1</v> must raise ValueError (not read shared[-1])
        z_neg = io.BytesIO()
        with zipfile.ZipFile(z_neg, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("xl/sharedStrings.xml", b'<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><si><t>SAFE</t></si><si><t>LAST</t></si></sst>')
            zf.writestr("xl/_rels/workbook.xml.rels", b'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Target="worksheets/sheet1.xml"/></Relationships>')
            zf.writestr("xl/workbook.xml", b'<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets><sheet name="S1" sheetId="1" r:id="rId1"/></sheets></workbook>')
            zf.writestr("xl/worksheets/sheet1.xml", b'<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData><row r="1"><c r="A1" t="s"><v>-1</v></c></row></sheetData></worksheet>')
        with self.assertRaises(ValueError):
            auto_parse_spectrum_bytes(z_neg.getvalue(), "neg_ss.xlsx")

        # 4. Sparse .xlsx with cell at row 200000 must finish in <0.10 s (no O(MAX_ROWS) empty scan)
        z_sp = io.BytesIO()
        with zipfile.ZipFile(z_sp, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            zf.writestr("xl/_rels/workbook.xml.rels", b'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Target="worksheets/sheet1.xml"/></Relationships>')
            zf.writestr("xl/workbook.xml", b'<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets><sheet name="S1" sheetId="1" r:id="rId1"/></sheets></workbook>')
            zf.writestr("xl/worksheets/sheet1.xml", b'<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData><row r="200000"><c r="A200000"><v>1000</v></c><c r="H200000"><v>0.5</v></c></row></sheetData></worksheet>')
        t0 = time.perf_counter()
        with self.assertRaises(ValueError):
            auto_parse_spectrum_bytes(z_sp.getvalue(), "sparse.xlsx")
        self.assertLess(time.perf_counter() - t0, 0.10)

        # 5. UTF-16LE BOM CSV must parse cleanly
        utf16_csv = (
            "Wavenumber,Absorbance\n"
            + "\n".join("%.1f,%.4f" % (4000.0 - 20.0 * i, 0.05 + 0.01 * (i % 10)) for i in range(30))
        ).encode("utf-16")
        p_u16 = auto_parse_spectrum_bytes(utf16_csv, "u16.csv")
        self.assertEqual(p_u16["n_points"], 30)


if __name__ == "__main__":
    unittest.main()
