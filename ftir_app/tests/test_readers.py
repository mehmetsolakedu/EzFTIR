"""Unit tests for strict FTIR file readers (CSV/TSV/TXT/XLSX, security, delimiters, units)."""
import io
import unittest
import zipfile

from ftir_app.readers import (
    auto_parse_spectrum_bytes,
    column_name,
    column_number,
    describe_mapping,
    extract_spectrum,
    number,
    read_workbook,
)


def _make_minimal_xlsx(sheet_xml: str, shared_strings_xml: str = None) -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(
            "xl/workbook.xml",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            '<sheets><sheet name="Spec1" sheetId="1" r:id="rId1"/></sheets></workbook>',
        )
        zf.writestr(
            "xl/_rels/workbook.xml.rels",
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
            "</Relationships>",
        )
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)
        if shared_strings_xml is not None:
            zf.writestr("xl/sharedStrings.xml", shared_strings_xml)
    return buf.getvalue()


class TestReaders(unittest.TestCase):
    def test_strict_ascii_number_rules(self):
        self.assertEqual(number("4000.0"), 4000.0)
        self.assertEqual(number("-1.25e-3"), -0.00125)
        self.assertEqual(number(".5"), 0.5)
        for bad in ("1,23", "1 000", "1_000", "NaN", "inf", "١٢٣", True, None, ""):
            with self.assertRaises(ValueError, msg=f"Should reject {bad!r}"):
                number(bad)

    def test_column_roundtrip(self):
        for idx, letter in [(1, "A"), (26, "Z"), (27, "AA"), (702, "ZZ")]:
            self.assertEqual(column_name(idx), letter)
            self.assertEqual(column_number(letter), idx)
        with self.assertRaises(ValueError):
            column_number("a")

    def test_csv_strict_delimiter_auto_and_ambiguity(self):
        csv_data = b"wn,abs\n4000,0.1\n3998,0.12\n3996,0.14\n3994,0.13\n3992,0.11\n"
        wb = read_workbook(csv_data, "sample.csv")
        self.assertEqual(wb["delimiter"], ",")

        # Semicolon-delimited decimal-dot CSV
        semi = b"wn;abs\n4000;0.1\n3998;0.12\n3996;0.14\n3994;0.13\n3992;0.11\n"
        wb2 = read_workbook(semi, "sample.txt")
        self.assertEqual(wb2["delimiter"], ";")

        # Ambiguous file where BOTH comma and semicolon yield >=3 equal-width rows with >=2 numeric cols
        ambig = b"100,200,300;400;500\n101,201,301;401;501\n102,202,302;402;502\n103,203,303;403;503\n104,204,304;404;504\n"
        with self.assertRaises(ValueError) as ctx:
            read_workbook(ambig, "ambig.txt")
        self.assertIn("Ambiguous", str(ctx.exception))

        # Explicit delimiter resolves ambiguity cleanly
        wb_explicit = read_workbook(ambig, "ambig.txt", delimiter_choice="semicolon")
        self.assertEqual(wb_explicit["delimiter"], ";")

    def test_csv_rejects_decimal_comma_with_cell_address(self):
        raw = b"wn;abs\n4000;0,10\n3998;0,12\n3996;0,14\n3994;0,13\n3992;0,11\n"
        wb = read_workbook(raw, "comma_dec.csv", delimiter_choice="semicolon")
        with self.assertRaises(ValueError) as ctx:
            extract_spectrum(
                wb,
                {
                    "sheet": "CSV",
                    "start_row": 2,
                    "end_row": 6,
                    "wavenumber_column": "A",
                    "intensity_column": "B",
                    "x_unit": "cm-1",
                    "y_mode": "absorbance",
                },
            )
        self.assertIn("CSV!B2", str(ctx.exception))

    def test_requires_explicit_units(self):
        csv_data = b"wn,abs\n4000,0.1\n3998,0.12\n3996,0.14\n3994,0.13\n3992,0.11\n"
        wb = read_workbook(csv_data, "u.csv")
        with self.assertRaises(ValueError):
            extract_spectrum(
                wb,
                {
                    "sheet": "CSV",
                    "start_row": 2,
                    "end_row": 6,
                    "wavenumber_column": "A",
                    "intensity_column": "B",
                },
            )

    def test_describe_mapping_reports_order_and_um_conversion_preview(self):
        csv_data = b"um,T\n2.5,95.0\n5.0,80.0\n10.0,60.0\n15.0,0.0\n20.0,90.0\n"
        wb = read_workbook(csv_data, "wl.csv")
        desc = describe_mapping(
            wb,
            {
                "sheet": "CSV",
                "start_row": 2,
                "end_row": 6,
                "wavenumber_column": "A",
                "intensity_column": "B",
            },
        )
        self.assertEqual(desc["x_order"], "strictly_increasing")
        self.assertEqual(desc["nonpositive_y_count"], 1)
        self.assertAlmostEqual(desc["x_as_um_to_cm1_range"][0], 500.0)
        self.assertAlmostEqual(desc["x_as_um_to_cm1_range"][1], 4000.0)

    def test_xlsx_rejects_formula_and_dtd_and_ignores_phonetic(self):
        # Formula cell rejection
        ws_formula = (
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
            '<row r="1"><c r="A1" t="s"><v>0</v></c><c r="B1" t="inlineStr"><is><t>Abs</t><rPh sb="0" eb="1"><t>PHONETIC</t></rPh></is></c></row>'
            '<row r="2"><c r="A2"><v>4000</v></c><c r="B2"><v>0.1</v></c></row>'
            '<row r="3"><c r="A3"><v>3990</v></c><c r="B3"><f>B2*2</f><v>0.2</v></c></row>'
            '<row r="4"><c r="A4"><v>3980</v></c><c r="B4"><v>0.3</v></c></row>'
            '<row r="5"><c r="A5"><v>3970</v></c><c r="B5"><v>0.2</v></c></row>'
            '<row r="6"><c r="A6"><v>3960</v></c><c r="B6"><v>0.1</v></c></row>'
            "</sheetData></worksheet>"
        )
        ss_xml = (
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<sst xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">'
            "<si><t>Wavenumber</t><rPh sb=\"0\" eb=\"2\"><t>KANA</t></rPh></si></sst>"
        )
        raw_xlsx = _make_minimal_xlsx(ws_formula, ss_xml)
        wb = read_workbook(raw_xlsx, "spec.xlsx")
        self.assertEqual(wb["sheets"]["Spec1"]["cells"][(1, "A")], "Wavenumber")
        self.assertEqual(wb["sheets"]["Spec1"]["cells"][(1, "B")], "Abs")

        with self.assertRaises(ValueError) as ctx:
            extract_spectrum(
                wb,
                {
                    "sheet": "Spec1",
                    "start_row": 2,
                    "end_row": 6,
                    "wavenumber_column": "A",
                    "intensity_column": "B",
                    "x_unit": "cm-1",
                    "y_mode": "absorbance",
                },
            )
        self.assertIn("Spec1!B3", str(ctx.exception))
        self.assertIn("formula", str(ctx.exception).lower())

        # DTD / XXE rejection
        dtd_ws = '<?xml version="1.0"?><!DOCTYPE foo [<!ENTITY xxe "bad">]><worksheet/>'
        bad_xlsx = _make_minimal_xlsx(dtd_ws)
        with self.assertRaises(ValueError) as dtd_ctx:
            read_workbook(bad_xlsx, "xxe.xlsx")
        self.assertIn("DTD", str(dtd_ctx.exception))

    def test_auto_parse_headerless_pct_t_and_weak_fractional_t(self):
        import math

        # Headerless %T export (previously crashed on unescaped %T in format string)
        pct_txt = "\n".join(
            f"{4000.0 - 2.0 * i:.2f}\t{99.8 - 18.0 * math.exp(-0.5 * ((4000.0 - 2.0 * i - 1030.0) / 35.0) ** 2):.2f}"
            for i in range(1801)
        ).encode("utf-8")
        p_pct = auto_parse_spectrum_bytes(pct_txt, "headerless_pct.txt")
        self.assertEqual(p_pct["y_mode"], "transmittance_pct")
        self.assertEqual(p_pct["n_points"], 1801)
        self.assertTrue(any("%T" in n for n in p_pct["notes"]))

        # Headerless ultra-weak fractional transmittance (0.95..1.003, span = 0.053 < 0.08)
        frac_txt = "\n".join(
            f"{4000.0 - 2.0 * i:.2f}\t{round(1.002 - 0.052 * math.exp(-0.5 * ((4000.0 - 2.0 * i - 1028.0) / 35.0) ** 2), 3):.3f}"
            for i in range(1801)
        ).encode("utf-8")
        p_frac = auto_parse_spectrum_bytes(frac_txt, "weak_frac.txt")
        self.assertEqual(p_frac["y_mode"], "transmittance_frac")
        self.assertEqual(p_frac["n_points"], 1801)

        # Headerless high-baseline upward-peaking absorbance (0.85..1.00) must NOT flip to transmittance_frac
        abs_off_txt = "\n".join(
            f"{4000.0 - 2.0 * i:.2f}\t{0.85 + 0.15 * math.exp(-0.5 * ((4000.0 - 2.0 * i - 1030.0) / 35.0) ** 2):.4f}"
            for i in range(1801)
        ).encode("utf-8")
        p_abs_off = auto_parse_spectrum_bytes(abs_off_txt, "offset_abs.txt")
        self.assertEqual(p_abs_off["y_mode"], "absorbance")

        # Headerless fractional transmittance with +9% baseline drift (0.92..1.09) must still detect transmittance_frac
        drift_t_txt = "\n".join(
            f"{4000.0 - 2.0 * i:.2f}\t{1.09 - 0.17 * math.exp(-0.5 * ((4000.0 - 2.0 * i - 1030.0) / 35.0) ** 2):.3f}"
            for i in range(1801)
        ).encode("utf-8")
        p_drift_t = auto_parse_spectrum_bytes(drift_t_txt, "drift_frac.txt")
        self.assertEqual(p_drift_t["y_mode"], "transmittance_frac")


if __name__ == "__main__":
    unittest.main()
