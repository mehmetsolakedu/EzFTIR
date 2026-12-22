# EZFTIR — Free, Zero-Dependency, Traceable Biomass FTIR Research Software

**EZFTIR** (`v0.5.1` + `EZFTIR DB v4.0.4`) is a free, open-source (**MIT**), zero-external-dependency research software package for **lignocellulosic biomass Fourier-Transform Infrared (FTIR)** spectral analysis, built in the same reproducible scientific-software family as **OneShot TGA** and **Activation Energy Studio**.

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

## Core Capabilities (`v0.5.1`)

- **1–2 Click Multi-Format Spectral Ingestion & `.jdx` Export:** Native pure-Python readers for `.SPA` (Thermo Nicolet), `.jdx` / `.dx` (JCAMP-DX, with ASDF SQZ `'E'`/`'e'`-safe tokenization, `##SAMPLING PROCEDURE` / `##YUNITS` parsing, live Kubelka–Munk & $\log_{10}(1/R)$ provenance retention with $R>0.9999$ flagging, and standard `.jdx` provenance-preserving export), `.txt`, `.dpt`, `.asc`, `.csv`, `.tsv`, and `.xlsx` (encoding-agnostic Expat DTD/ENTITY block, negative `sharedStrings` & zlib corruption guards, formula-cell and ZIP-bomb caps).
- **Sellmeier Odd-$u$ Fresnel–KK ATR Engine & Safeguarded `AA(3)`:** Pointwise mid-IR Sellmeier IRE dispersion (Peter 1923 Diamond, Tatian 1984 ZnSe $\ge 650\text{ cm}^{-1}$, Barnes & Piltch 1979 / Li 1980 Ge $\ge 650\text{ cm}^{-1}$), odd-$u$ packed real FFT Kramers–Kronig retrieval ($M=16{,}384$, zero `2050 cm⁻¹` pinning, mandatory $\operatorname{Re}(\hat{n}_2)\ge 0$ principal branch, explicit `clipped_points` and `passivity_violations` telemetry), five-channel optical export ($n_2, k_2, \alpha, \varepsilon', \varepsilon''$, concentration-linear $\tilde{\nu}\varepsilon''(\tilde{\nu})$, $\tilde{\nu}k_2$, Clausius–Mossotti), Residual-Monotone Safeguarded Type-II Anderson Acceleration (`AA(3)` via Tikhonov-regularized normal equations and partial-pivoted Gaussian elimination, $L_2^2$ residual acceptance, `[1e-8, 1.0]` clipping, default 30 / max 40 iterations) for $|\theta-45^\circ|\ge 10^{-6\,\circ}$ (with explicit near-critical non-convergence flagging), pre-KK transparent-window scattering baseline screening, and dimensionless converging-cone TIR spillover screening ($\Pi_7 = \Delta\theta / (\theta - \theta_c)$).
- **Sobolev-$H^2$ Non-Uniform AsLS, Six Coupled Spectral Applicability Guards (`G1–G6`), Analytic JCGM GUM & ASTM E1421:** Continuous divided-difference Sobolev-$H^2$ $O(N)$ pentadiagonal $LDL^\top$ AsLS ($\lambda=10^6$, 15 max iters), unified MGS-QR non-uniform smoothing, six coupled spectral applicability guards (`G1–G6`) with 3-tier TCI interlocking (`VALID`/`DEGRADED`/`SUPPRESSED`) across the bounded `[0,1]^3` phase cube (`0` coupled-corner escapes across `2,238` DB spectra, `52/60` [`86.7%`] acetylated by G5 / `53/60` [`88.3%`] with G1 via $\Phi_{\mathrm{C=O}} > 0.55 \wedge A_{1235}/A_{1055} > 0.12$, and `1,067/1,067` waxy needles via $h_{2920}/h_{2900} > 1.18 \wedge h_{2850}/h_{2900} > 0.65$), closed-form analytic JCGM 100:2008 GUM uncertainty ($U_{95}$), and ASTM E1421-99(2021) passive $\mathrm{CO_2}$ + active `NIST SRM 1921b` (Table 4 vacuum band minima) self-checking.
- **Pre-Reviewer Peak Table Auditor (EN / TR) & Live Provenance Contract (`P-01..P-10`):** Parses pasted Markdown, CSV, TSV, semicolon-delimited, or plain-text peak tables strictly over `[380, 4050] cm⁻¹` (`P-03`) with 10 deterministic spectroscopic rules (including Rule 10 `[1020, 1070] cm⁻¹`, `P-04`, and chemically modified biomass exemptions), plus programmatic `PROVENANCE_CONTRACT` served live via `GET /api/provenance`.
- **Privacy, Reproducibility & Security Hardening:** RAM-only file processing with cell-budget & TTL bounded `WORKBOOKS` cache, `request_queue_size = 128`, full `HEAD` / `405` security headers, `Transfer-Encoding` request-smuggling rejection, bounded SQLite `LifoQueue` pool, per-IP token-bucket rate limiting, privacy-preserving public logs, strict CSP, formula-safe CSV, pure 7-bit ASCII BibTeX, `.jdx` export, and SHA-256 verified `.ezftir.json` project archives (`~55 ms` pure-Python core benchmark runtime, cross-Python $\max|\Delta|=0.0$).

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

All checks run offline from the repository root with zero `pip install` or virtual environment (Python `>= 3.9` standard library only; Node.js is optional and only required for step 6):

```bash
# 1. Verify SQLite dual-core DB integrity (2,238 spectra, 9,068 obs, 103 bands, 65 audits)
python3 scripts/verify_db.py

# 2. Verify bundled reference benchmarks (SHA-256 + point integrity)
python3 -m ftir_app.verify_sources

# 3. Verify SCIE Biomass KB schema, SHA-256, active-SCIE, zero orphans, and BibTeX
python3 -m ftir_app.verify_kb

# 4. Run full Python unit, DB, physics, metrology, parser, and API test suite (122/122 PASS on Python 3.9 & 3.11)
python3 -m unittest discover -s ftir_app/tests

# 5. Reproduce all manuscript Study A-C benchmarks & verification manifest from scratch (pure Python)
python3 scripts/reproduce_saa_studies.py

# 6. Run Node VM UI state-machine, EN/TR i18n parity, and strict CSP suite
node ftir_app/tests/test_ui_state.cjs

# 7. Launch the local web workspace on http://127.0.0.1:8766 (Quick Interpret, DB Explorer, Table Auditor, /api/provenance)
python3 -m ftir_app.server
```

All verification commands exit `0` deterministically against the bundled `EZFTIR DB v4.0.4` (`ftir_app/data/biomass_ftir_db.sqlite`) and `KB v4.0.4` (`ftir_app/data/biomass_ftir_kb.json`).

> **Scientific boundary statement:** EZFTIR is a descriptive numerical FTIR analysis and peer-reviewed biomass literature reading tool for transparent, reproducible reporting. Literature matches rank documented candidates only and do not constitute automated chemical identification, instrument calibration, or independent experimental validation.

---

## License

- **Code & Bundled Synthetic Benchmarks (`data/ref_*.csv`):** MIT License — Copyright (c) 2026 Mehmet Solak (see [`LICENSE`](LICENSE)).
- **Layer-1 Experimental Reference Spectra:** Redistributed with source provenance and original open licenses (`CC-BY-4.0`, `CC0-1.0`, `Public-Domain`, `NIST-SRD-69`; see `data/biomass_ftir_spectra_manifest.csv`).
