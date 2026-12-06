# EZFTIR — Free, Zero-Dependency, Traceable Biomass FTIR Research Software

**EZFTIR** (`v0.4.1` + `EZFTIR DB v4.0.1`) is a free, open-source (**MIT**), zero-external-dependency research software package for **lignocellulosic biomass Fourier-Transform Infrared (FTIR)** spectral analysis, built in the same reproducible scientific-software family as **OneShot TGA** and **Activation Energy Studio**.

- **Live Demo:** https://ftir.mehmetsolak.cc (listed on https://mehmetsolak.cc)
- **Repository:** https://github.com/mehmetsolakedu/EzFTIR
- **Runtime & License:** Python `>= 3.9` / `3.11` standard library only (`0` external Python dependencies, `0` `pip install`, `0` external CDNs, `0` user accounts or analytics) · Code under **MIT License** · Experimental reference spectra under **CC-BY-4.0 / CC0-1.0 / Public-Domain**.

---

## Dual-Core Open Biomass FTIR Database (`EZFTIR DB v4.0.1`)

All database assets are bundled locally in a single **`41.76 MiB`** read-only SQLite database (`ftir_app/data/biomass_ftir_db.sqlite`) alongside canonical JSON/CSV/BibTeX exports (`ftir_app/data/biomass_ftir_kb.json`, `data/*.csv`, `data/scie_biomass_ftir_sources.bib`):

- **Layer 1 — Open-Access Experimental Spectra:** **`2,239`** raw experimental lignocellulosic biomass FTIR spectra (`2,230` `CC-BY-4.0`, `5` `CC0-1.0`, `4` `Public-Domain`; strictly lignocellulosic scope with **`0` microalgae**), each with precomputed 3-axis Phase Simplex coordinates and `LOI*`.
- **Layer 2 — Verbatim Active-SCIE Literature Corpus:** **`10,029`** verbatim paper-extracted band observations across **`680`** database sources (**`659`** active-SCIE literature sources spanning **`121`** unique active-SCIE journals — `567` full-text verified from `76` Undermind PDFs + `491` PMC Open-Access JATS XML tables and `92` metadata/cross-cited classics — plus `21` open-access spectral data/SI sources; `0` orphan or non-SCIE literature citations).
- **Canonical Coverage & Profiles:** **`103 / 103`** canonical lignocellulosic bands (`4000–400 cm⁻¹`) with **`N_obs >= 5`** on every band, empirical median/IQR (`Q25–Q75`) and `ATR − KBr` shift statistics, **`21`** strict lignocellulosic feedstock/treatment profiles (`0` microalgae), **`12`** co-occurrence corroboration rules, **`11`** dual-convention semi-quantitative indices, and **`6`** instrumental/atmospheric artifact guards.
- **Quarantined Published Misassignments:** **`112`** audited misassignments (`data/scie_biomass_ftir_misassignment_audit.csv`), flagging unsubtracted atmospheric $\text{CO}_2$ (`2380–2310 cm⁻¹`), diamond ATR two-phonon bands (`2600–1850 cm⁻¹`), chemically impossible functional-group assignments, and transcription typos.

---

## Core Capabilities (`v0.4.1`)

- **1–2 Click Multi-Format Spectral Ingestion:** Native pure-Python readers for `.SPA` (Thermo Nicolet), `.jdx` / `.dx` (JCAMP-DX), `.txt`, `.dpt`, `.asc`, `.csv`, `.tsv`, and `.xlsx` (with DTD/ENTITY, formula-cell, and ZIP-bomb guards, RFC-4180 handling, decimal-comma detection, and adaptive peak detection + QR fallback for 3-decimal weak-contact ATR spectra).
- **Inverse Fresnel–KK ATR Preview:** Interactive Kramers–Kronig / Fresnel dispersion preview with cosine-tapered padding, negative-baseline preservation, and an explicit backend + UI applicability guard that disables ATR correction on KBr transmission and DRIFTS spectra.
- **Lignin- & Calcite-Guarded `LOI*` and 3-Axis Phase Simplex:** Lateral Order Index (`LOI*`) guarded against lignin (`~1425 cm⁻¹`) and calcite/carbonate ($\text{CaCO}_3$, `1425 + 876 + 712 cm⁻¹`) interference, alongside an interactive 3-axis lignocellulosic Phase Simplex ($\Phi_{\text{cond}} = A_{1600} / (A_{1600} + A_{1510} + A_{1158})$) projected over the `2,239`-spectrum empirical cloud.
- **Pre-Reviewer Peak Table Auditor (EN / TR):** Parses pasted Markdown, CSV, TSV, or plain-text peak tables (including multi-column tables, 3+ decimals, ranges, and Turkish/English spectroscopic keywords) to flag $\text{CO}_2$, diamond ATR, sampling-mode (`ATR` vs `KBr`), and known literature misassignment hazards prior to peer review.
- **Full Advanced Lab & Reproducible Export:** Lossless Quick-Interpret → Advanced Lab transfer, exact `%T ↔ A` conversion, `none` / `linear` / `rubberband` / $O(N)$ pentadiagonal $LDL^\top$ `AsLS` baseline correction, coordinate-aware `MGS-QR` smoothing and 1st/2nd derivatives, topographic peak prominence, linear-interpolated FWHM, band integration, bilingual **EN / TR** interface, CSV (formula-injection neutralized) & pure 7-bit ASCII BibTeX exports, printable HTML reports, and SHA-256 verified portable `.ezftir.json` project files.
- **Privacy & Security Hardening:** RAM-only file processing (uploads are never written to disk), bounded SQLite `LifoQueue` connection pool, per-IP token-bucket rate limiting with trusted-proxy support, privacy-preserving public logs (no filenames or client IPs), and strict CSP (`default-src 'self'; script-src 'self'; style-src 'self'`; zero inline scripts or inline `style=` attributes).

---

## Quick Start

### Local Execution (Python `>= 3.9` / `3.11`)

```bash
python3 -m ftir_app.server
```

Open `http://127.0.0.1:8766` in a modern browser. Use `--port <PORT>` to select a custom port.

### Public Deployment (Docker Compose + Caddy)

```bash
docker compose -f deploy/docker-compose.yml up -d --build
```

For manual `systemd` + reverse-proxy deployment (Caddy or Nginx) and DNS/TLS verification steps, see [`deploy/DEPLOY_MEHMETSOLAK_CC.md`](deploy/DEPLOY_MEHMETSOLAK_CC.md).

---

## Verification & Automated Tests

```bash
# 1. Verify SQLite dual-core DB integrity (2,239 spectra, 10,029 obs, 103/103 bands)
python3 scripts/verify_db.py

# 2. Verify bundled reference benchmarks (SHA-256 + point integrity)
python3 -m ftir_app.verify_sources

# 3. Verify SCIE Biomass KB schema, SHA-256, active-SCIE, zero orphans, and BibTeX
python3 -m ftir_app.verify_kb

# 4. Run Python unit, DB, physics, parser, and API test suite (64/64 PASS on Python 3.9 & 3.11)
python3 -m unittest discover -s ftir_app/tests

# 5. Run Node VM UI state-machine, i18n parity, and strict CSP suite (15/15 PASS)
node ftir_app/tests/test_ui_state.cjs
```

> **Scientific boundary statement:** EZFTIR is a descriptive numerical FTIR analysis and peer-reviewed biomass literature reading tool for transparent, reproducible reporting. Literature matches rank documented candidates only and do not constitute automated chemical identification, instrument calibration, or independent experimental validation.

---

## License

- **Code & Bundled Synthetic Benchmarks (`data/ref_*.csv`):** MIT License — Copyright (c) 2026 Mehmet Solak (see [`LICENSE`](LICENSE)).
- **Layer-1 Experimental Reference Spectra:** Redistributed with source provenance and original open licenses (`CC-BY-4.0`, `CC0-1.0`, `Public-Domain`; see `data/biomass_ftir_spectra_manifest.csv`).
