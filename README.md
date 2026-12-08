# EZFTIR — Free, Zero-Dependency, Traceable Biomass FTIR Research Software

**EZFTIR** (`v0.4.5` + `EZFTIR DB v4.0.4`) is a free, open-source (**MIT**), zero-external-dependency research software package for **lignocellulosic biomass Fourier-Transform Infrared (FTIR)** spectral analysis, built in the same reproducible scientific-software family as **OneShot TGA** and **Activation Energy Studio**.

- **Live Demo:** https://ftir.mehmetsolak.cc (listed on https://mehmetsolak.cc)
- **Repository:** https://github.com/mehmetsolakedu/EzFTIR
- **Runtime & License:** Python `>= 3.9` / `3.11` standard library only (`0` external Python dependencies, `0` `pip install`, `0` external CDNs, `0` user accounts or analytics) · Code under **MIT License** · Experimental reference spectra under **CC-BY-4.0 / CC0-1.0 / Public-Domain / NIST-SRD-69** (`0` Coblentz Society copyrighted spectra).

---

## Dual-Core Open Biomass FTIR Database (`EZFTIR DB v4.0.4`)

All database assets are bundled locally in a single **`41.2 MiB`** read-only SQLite database (`ftir_app/data/biomass_ftir_db.sqlite`) alongside canonical JSON/CSV/BibTeX exports (`ftir_app/data/biomass_ftir_kb.json`, `data/*.csv`, `data/scie_biomass_ftir_sources.bib`):

- **Layer 1 — Open-Access Experimental Spectra:** **`2,238`** raw experimental lignocellulosic biomass FTIR spectra (`2,230` `CC-BY-4.0`, `5` `CC0-1.0`, `1` `Public-Domain` PNNL DRIFTS, `2` `NIST-SRD-69` US-EPA gas-phase monomer references; strictly lignocellulosic scope with **`0` microalgae** and **`0` Coblentz Society copyrighted records**), each with float32-synchronized precomputed bounded 3-axis phase-space (unit cube `[0,1]^3`) coordinates and `LOI*` (`0` float32 drift).
- **Layer 2 — Verbatim Active-SCIE Literature Corpus:** **`9,068`** cleaned, linter-verified verbatim paper-extracted band observations across **`644`** database sources (**`623`** active-SCIE literature sources spanning **`121`** unique active-SCIE journals — `531` full-text verified from `75` Undermind PDFs + `456` PMC Open-Access JATS XML tables and `92` metadata/cross-cited classics — plus `21` open-access spectral data/SI sources; `0` orphan or non-SCIE literature citations, `0` linter leaks, and `0` unescaped LaTeX characters in BibTeX).
- **Canonical Coverage & Profiles:** **`103`** canonical lignocellulosic bands (`4000–400 cm⁻¹`; **`102 / 103`** with `N_obs >= 5`, `BIO56` Portlandite `Ca(OH)2` with `N_obs = 4`), row-level and article-weighted (`1` vote per source) empirical median/IQR (`Q25–Q75`) and `ATR − KBr` shift statistics, **`21`** strict lignocellulosic feedstock/treatment profiles (`0` microalgae), **`12`** co-occurrence corroboration rules, **`11`** dual-convention semi-quantitative indices, and **`6`** instrumental/atmospheric artifact guards.
- **Quarantined Published Misassignments:** **`65`** deduplicated, reverse-audited misassignments (`data/scie_biomass_ftir_misassignment_audit.csv`, `0` false positives, `0` clean-table collisions), flagging unsubtracted atmospheric CO₂ (`2380–2310 cm⁻¹`), diamond ATR two-phonon bands (`2300–1900 cm⁻¹` core window within `2600–1850 cm⁻¹`), chemically impossible functional-group assignments, and transcription typos.

---

## Core Capabilities (`v0.4.5`)

- **1–2 Click Multi-Format Spectral Ingestion:** Native pure-Python readers for `.SPA` (Thermo Nicolet), `.jdx` / `.dx` (JCAMP-DX, with ASDF SQZ `'E'`/`'e'`-safe tokenization and live Kubelka–Munk DRIFTS metadata preservation), `.txt`, `.dpt`, `.asc`, `.csv`, `.tsv`, and `.xlsx` (encoding-agnostic Expat DTD/ENTITY block, negative `sharedStrings` & zlib corruption guards, formula-cell and ZIP-bomb caps, UTF-8/UTF-16 BOM support, RFC-4180 handling, decimal-comma detection, `%R` 0–100 scaling, and adaptive peak detection + QR fallback for weak-contact ATR spectra).
- **Bertie–Eysel / Yamamoto–Ishida Inverse Fresnel–KK ATR Preview:** Complex-reflectivity Kramers–Kronig ATR inversion on a 2,048-point uniform grid (`~1.76 cm⁻¹` step) exploiting Abelès' exact $\theta=45^\circ$ optical identity ($r_p \equiv r_s^2$, single-pass exact solution at $45^\circ$ and iterative $s/p$ re-partitioning for $\theta \ne 45^\circ$), crystal-specific refractive indices (`ATR-Diamond n₁=2.40`, `ATR-ZnSe n₁=2.42`, `ATR-Ge n₁=4.00`), robust 2nd-percentile floor and non-TIR geometry guards, cosine-tapered FFT Hilbert transform, parabolic vertex interpolation, high-absorption warning (`A > 0.60`), and opt-in applicability guard disabling ATR correction on KBr, DRIFTS, gas-phase, and unspecified/inconclusive inputs.
- **Lignin-, Calcite-, Noise- & Domain-Guarded `LOI*` and Bounded 3-Axis Phase Space (`[0,1]^3`):** Lateral Order Index (`LOI*`) guarded in strict G1→G4 priority with explicit diagnostic warning codes against non-cellulosic matrices (isolated lignin / aromatic monomers `Phi_L/C >= 0.85` and condensed biochars `Phi_cond >= 0.70`), calcite/dolomite (`1420 + 873 + 712 cm⁻¹`), `%T <= 0` saturation (non-clamped), isolated cosmic-ray spikes, high-frequency noise (adaptive quadratic Savitzky–Golay smoothing when `SNR < 500`), and lignin (`~1425 cm⁻¹`), alongside an interactive bounded 3-axis phase space (`[0,1]^3`) projected over the `2,238`-spectrum empirical cloud.
- **Pre-Reviewer Peak Table Auditor (EN / TR):** Parses pasted Markdown, CSV, TSV, semicolon-delimited, or plain-text peak tables with column-aware assignment/mode separation and 10 deterministic spectroscopic rules (including CO₂, diamond ATR, lignin `~1510 cm⁻¹`, carbohydrate `1050 cm⁻¹` C–O vs C=O, and chemically modified cellulose exemptions) prior to peer review.
- **Full Advanced Lab & Reproducible Export:** Lossless Quick-Interpret → Advanced Lab transfer, exact `%T ↔ A` conversion, `none` / `linear` / `rubberband` / $O(N)$ pentadiagonal $LDL^\top$ `AsLS` baseline correction, coordinate-aware `MGS-QR` smoothing and 1st/2nd derivatives, topographic peak prominence, linear-interpolated FWHM, band integration, bilingual **EN / TR** interface, CSV (formula-injection neutralized) & pure 7-bit ASCII LaTeX-escaped BibTeX exports, printable HTML reports, and SHA-256 verified portable `.ezftir.json` project files.
- **Privacy & Security Hardening:** RAM-only file processing with cell-budget & TTL bounded `WORKBOOKS` cache, `request_queue_size = 128`, full `HEAD` / `405` security-header support, `Transfer-Encoding` request-smuggling rejection, bounded SQLite `LifoQueue` connection pool, per-IP token-bucket rate limiting with trusted-proxy support, privacy-preserving public logs (no filenames, raw error tokens, or client IPs), and strict CSP (`default-src 'self'; script-src 'self'; style-src 'self'`; zero inline scripts or inline `style=` attributes).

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

## Reproducing Manuscript Benchmarks (Reviewer Quick Verification)

All checks run offline from the repository root with zero `pip install` or virtual environment (Python `>= 3.9` standard library only; Node.js is optional and only required for step 5):

```bash
# 1. Verify SQLite dual-core DB integrity (2,238 spectra, 9,068 obs, 103 bands, 65 audits)
python3 scripts/verify_db.py

# 2. Verify bundled reference benchmarks (SHA-256 + point integrity)
python3 -m ftir_app.verify_sources

# 3. Verify SCIE Biomass KB schema, SHA-256, active-SCIE, zero orphans, and BibTeX
python3 -m ftir_app.verify_kb

# 4. Run full Python unit, DB, physics, parser, and API test suite (68/68 PASS on Python 3.9 & 3.11)
python3 -m unittest discover -s ftir_app/tests

# 5. Run Node VM UI state-machine, EN/TR i18n parity, and strict CSP suite (15/15 PASS)
node ftir_app/tests/test_ui_state.cjs

# 6. Launch the local web workspace on http://127.0.0.1:8766 (Quick Interpret, DB Explorer, Table Auditor)
python3 -m ftir_app.server
```

All verification commands exit `0` deterministically against the bundled `EZFTIR DB v4.0.4` (`ftir_app/data/biomass_ftir_db.sqlite`) and `KB v4.0.4` (`ftir_app/data/biomass_ftir_kb.json`).

> **Scientific boundary statement:** EZFTIR is a descriptive numerical FTIR analysis and peer-reviewed biomass literature reading tool for transparent, reproducible reporting. Literature matches rank documented candidates only and do not constitute automated chemical identification, instrument calibration, or independent experimental validation.

---

## License

- **Code & Bundled Synthetic Benchmarks (`data/ref_*.csv`):** MIT License — Copyright (c) 2026 Mehmet Solak (see [`LICENSE`](LICENSE)).
- **Layer-1 Experimental Reference Spectra:** Redistributed with source provenance and original open licenses (`CC-BY-4.0`, `CC0-1.0`, `Public-Domain`, `NIST-SRD-69`; see `data/biomass_ftir_spectra_manifest.csv`).
