# EZFTIR v0.4.0 + DB v4.0.1 Release Verification Ledger

- **Release:** `EZFTIR v0.4.0` (Engine) + `EZFTIR DB v4.0.1` (`biomass_ftir_db.sqlite`, `41.76 MiB`)
- **Scope:** Strictly lignocellulosic biomass (`0` microalgae profiles, `0` `BIO31` bands, `0` non-SCIE Layer-2 observations, `0` botanical genus/feedstock mismatches)
- **External Python Dependencies:** `0` (Pure Python `3.9.6` & `3.11.15` standard library)
- **Strict CSP:** `default-src 'self'; script-src 'self'; style-src 'self'` — `0` inline `style=` attributes, `0` inline `<script>` tags

## 1. Database & Corpus Metrics (`DB v4.0.1`)

| Metric | Verified Value |
| --- | --- |
| Layer-1 Open-Access Experimental Spectra (`CC-BY-4.0 / CC0-1.0 / Public-Domain`) | `2,239` (all with precomputed 3-axis Phase Simplex + `LOI*`) |
| Layer-2 Active-SCIE Verbatim Observations | `10,029` |
| Active Sources / Unique SCIE Journals | `680` / `121` |
| Canonical Bands (`N_obs >= 5`) | `103 / 103` |
| Biomass Profiles | `21` |
| Quarantined Published Misassignments | `112` |
| Unspecified `sampling_mode` Share (Layer 2) | `17.13%` |
| Botanical Genus Mismatches (`softwood`/`hardwood`) | `0` |

## 2. Measured Endpoint Latencies & RSS (`Python 3.11`, `benchmark_v04.json`)

- **Peak RSS (warmed 2,239-spectrum fingerprint & simplex caches):** `134.19 MiB`
- `POST /api/quick-interpret` (Preset `SPEC0001`, 7,468 pts): `141.66 ms` median (`Fresnel-KK C-O: +28.2 cm⁻¹`, `1027 → 1055 cm⁻¹`)
- `POST /api/quick-interpret` (Real Thermo `.SPA` `SP - ATR.SPA`, 7,468 pts): `134.41 ms` median (`top1 = SPEC0005`, `r = 1.000`, `ATR_likely`, `C-O: +7.1 cm⁻¹`)
- `POST /api/quick-interpret` (Real NIST `.jdx` `cellulose_nist_C9004346.jdx`, 7,153 pts): `160.14 ms` median (`top1 = SPEC2236`, `r = 1.000`, `DRIFTS`)
- `POST /api/quick-interpret` (Real `.csv`, 1,801 pts): `99.25 ms` median
- `POST /api/db/match` (against all 2,239 spectra): `48.22 ms` median
- `GET /api/db/simplex-cloud` (2,239 points): `16.08 ms` median
- `GET /api/db/spectra?q=pine`: `2.34 ms` median
- `GET /api/db/observations?wn_min=1505&wn_max=1515`: `3.95 ms` median
- `POST /api/audit-table`: `1.68 ms` median

## 3. Automated & Live Browser QA Gates

- `scripts/verify_db.py`: **PASS** on Python 3.11 & Python 3.9
- `python -m ftir_app.biomass_kb --verify`: **PASS** on Python 3.11 & Python 3.9
- `unittest discover -s ftir_app/tests`: **53/53 PASS** on Python 3.11 & Python 3.9
- `node ftir_app/tests/test_ui_state.cjs`: **12/12 PASS** (including TR/EN key parity & strict CSP audit)
- **Live Browser QA (`http://127.0.0.1:8789`, `--public` mode):** **11/11 PASS**, `0` console errors, `0` CSP/page errors, `0` HTTP `>= 400` responses; Advanced Lab `.topbar` header wrapping defect caught in Step 9, fixed in `ftir_app/static/style.css`, and re-verified (`height=46px`, `right=1411 <= 1440`, zero clipping).
- **Visual QA Archives:** `qa_v04_quick_interpret_header.png`, `qa_v04_quick_interpret_fresnel.png`

## 4. `EZFTIR v0.4.1` Production Hardening Closure (Two-Track Adversarial Audit)

Following two independent adversarial audits (Backend Security & Reliability + Physics, Numerical & Frontend), all **5 P0 (Critical) + 8 P1 (High) + 5 P2 (Medium) + P3 (Low)** defects were closed and regression-tested:

| Severity | Closed Defects | Primary Files |
| --- | --- | --- |
| **P0 (5/5)** | SQLite per-thread FD leak → bounded `LifoQueue(maxsize=16)` pool; FTS5 punctuation/operator crash & `offset` overflow; JCAMP ASDF `DUP` / `##XYPOINTS` pre-allocation DoS; `#qi-open-adv` crash & 92% downsampling → lossless `?points=1&full=1` + `POST /api/quick-parse` + `app.js:572` guard; `%T <= 0` `None`/`NaN` crash in `quick_interpret.py` | `db.py`, `formats/jcamp.py`, `quick_interpret.py`, `server.py`, `static/v04_ui.js`, `static/app.js` |
| **P1 (8/8)** | Phase Simplex Y-axis label (`Φ_cond = A₁₆₀₀ / (A₁₆₀₀ + A₁₅₁₀ + A₁₁₅₈)`); Fresnel–KK cosine-tapered padding, negative-baseline preservation, `SPEC0056` edge-artifact removal & KBr/DRIFTS applicability guard (backend + UI); optical modality hint recalibration (`ATR-Diamond` recall `23.6% → 36.2%`, `ATR → KBr_likely` FP `33 → 9`, `SPEC0080` biochar → `inconclusive`, never silences ATR guards); trusted-proxy `X-Forwarded-*` / rightmost `X-Forwarded-For` rate-limit & strict `Origin` matching; non-finite JSON (`1e400`), malformed `points` / `top_k` / `feedstock_hint`, global `500` & public-mode `stderr` IP privacy; bounded streaming ZIP reader (`32 MiB`); async request-ID race guards & `try/catch` in `v04_ui.js`; CSV formula-injection neutralization (`0` unescaped formula cells across all 7 `data/*.csv` + `_build_peaks_csv`) | `physics.py`, `quick_interpret.py`, `readers.py`, `server.py`, `scripts/build_sqlite_db.py`, `static/v04_ui.js` |
| **P2 (5/5)** | Peak Table Auditor multi-column Markdown/CSV, 3+ decimals, single-row range parsing, `kbr_transmission`, `"not in OMe"` false positive, and Turkish spectroscopic keywords; RFC-4180 CSV / date header / multi-sheet XLSX / `.SPA` `nm` & reflectance preservation; full UTF-8 Turkish diacritics + TR↔EN dropdown reactivity; `MAX_CACHED_WORKBOOKS = 24` & public `8 MiB` project export limit; non-loopback `--public` startup guard + `PORT` env + hardened `Dockerfile`/`Caddyfile`/`nginx`/`.dockerignore` | `physics.py`, `readers.py`, `formats/jcamp.py`, `server.py`, `static/{index.html,i18n.js,v04_ui.js}`, `deploy/*`, `.dockerignore` |
| **P3** | Thread-locked `_KB_CACHE` in `biomass_kb.py`; `Server: EZFTIR/0.4.1` without trailing space; `max_points <= 0` & `temp_min=NaN` validation; `aria-controls`, 15 `aria-label`s, keyboard tablist navigation, `textarea:focus-visible`, empty preview guard | `biomass_kb.py`, `server.py`, `static/{index.html,style.css,v04_ui.js}` |

### `v0.4.1` Final Verification Gates
- `scripts/verify_db.py`: **PASS** on Python `3.11.15` & `3.9.6` (`41.76 MiB`, `2,239` spectra, `10,029` obs, `103/103` bands, `0` errors)
- `python -m ftir_app.biomass_kb --verify`: **PASS** on Python `3.11.15` & `3.9.6`
- `unittest discover -s ftir_app/tests`: **59/59 PASS** on Python `3.11.15` & `3.9.6` (`+6` new regression test methods covering every P0/P1/P2/P3 closure)
- `node ftir_app/tests/test_ui_state.cjs`: **13/13 PASS** (including Phase Simplex formula, lossless bridge endpoints, Fresnel–KK guard, a11y attributes, TR/EN parity, zero inline `style=`)
- **Live Browser QA (`http://127.0.0.1:8790`, `--public` mode):** **6/6 PASS** (`SPEC0001` lossless 7,468-pt Lab bridge + `#project-save` enabled, `SPEC2236` DRIFTS Fresnel–KK disabled, European decimal-comma `.txt` 360-pt upload + Lab bridge, FTS5 `O-H` & `C=O` searches, Turkish table linter + TR↔EN dropdowns), `0` console errors, `0` page errors, `0` CSP violations, `0` HTTP `>= 400` responses.

