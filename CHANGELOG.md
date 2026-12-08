# Changelog

All notable changes to **EZFTIR** and **EZFTIR DB** are documented in this file.

## [0.4.5] - 2026-12-09 (DB v4.0.4 / KB v4.0.4)

### UI, Documentation & Release Hygiene (Zero DB/Physics Changes)
- **Synced SCIE observation count (`9,068`):** Replaced stale pre-deduplication `9,076` / `9.076` / `9076` UI fallbacks and documentation counts across `index.html`, `i18n.js`, `app.js`, `README.md`, and `deploy/DEPLOY_MEHMETSOLAK_CC.md` to match the verified `EZFTIR DB v4.0.4` count (`9,068`).
- **Residual docstring cleanup:** Replaced remaining `Phase Simplex` docstring phrases in `ftir_app/physics.py` and `ftir_app/quick_interpret.py` with `Bounded 3-Axis Phase Space ([0,1]^3)` while preserving full JSON key and API backward compatibility.
- **Reviewer quick verification docs:** Added a `Reproducing Manuscript Benchmarks (Reviewer Quick Verification)` section to `README.md` covering DB integrity, source/KB SHA-256 checks, full Python (`68/68`) and Node UI (`15/15`) test suites, and local web workspace launch.

## [0.4.4] - 2026-12-08 (DB v4.0.4 / KB v4.0.4)

### Physics & Numerical Engine
- **Exact Abelès identity at $\theta = 45^\circ$:** Exploited $r_p \equiv r_s^2$ ($R_p \equiv R_s^2$) in `inverse_fresnel_kk_atr()` to compute the exact single-pass Fresnel–Kramers–Kronig solution at $\theta = 45^\circ$ (~6× speedup with `0.0` bit-identical output), while retaining iterative unpolarized $s/p$ re-partitioning for $\theta \ne 45^\circ$.
- **Robust floor & non-TIR guard:** Replaced raw `min(a_obs)` floor subtraction with a 2nd-percentile floor so isolated negative edge glitches cannot lift the baseline, and added an explicit guard rejecting non-TIR geometries ($n_\infty \ge n_1\sin\theta$).
- **Bounded 3-axis phase space (`[0, 1]^3`) terminology:** Renamed human-readable "Phase Simplex" labels to "bounded 3-axis phase space (unit cube `[0, 1]^3`)" with `compute_phase_cube` alias alongside backward-compatible `compute_phase_simplex`.
- **Explicit Guard 3 warning codes:** Added explicit `weak_897_denominator` and `weak_1429_band` warning codes and `weak_1429_band` boolean in `compute_loi_star()` so suppressed spectra never exit silently with `warning_code=""`.
- **Opt-in Fresnel–KK on unlabeled spectra:** Disabled automatic ATR Fresnel–KK preview on `unspecified` / `inconclusive` sampling modes so unlabeled KBr, DRIFTS, or gas-phase uploads cannot receive artificial blue-shifts; added `Gas-Phase-Transmission` to the Quick Interpret mode selector.

### Pre-Review Peak-Table Auditor (10 Rules)
- **Column-aware multi-column separation:** Isolated the assignment column from `Mode`, `Correction`, and metadata columns so a `Mode = ATR-Diamond` column or correction notes never silence artifact detectors.
- **Expanded rules & reduced false positives:** Added Rule 9 (`LIGNIN_1510_WRONG_BOND`) and Rule 10 (`CARB_CO_AS_CARBONYL`), and exempted modified/oxidized celluloses (acetate, nitrate, benzoylated, dialdehyde, ketone), S/G-unit lignin methoxyls, intentional CO₂ capture/adsorption, cyanoethyl/PAN nitriles, and comparative O–H notes.

### Security, Parsers, Database & Packaging
- Rejected duplicate `Content-Length` headers in `server.py`; omitted `y <= 0` channels in `_normalize_for_lab()` reflectance KM transform; aligned cubic window check (`window < 11`) with error text; supported unsigned scientific decimal floats (`1.23E5`) in JCAMP-DX AFFN lines without breaking integer SQZ `E`/`e` tokens.
- Synced `AUD053` (`Zha24`) publication year to `2025` in `scie_biomass_ftir_misassignment_audit.csv` and `DB v4.0.4`; cleaned remaining UI/deployment version strings.
- Added `pyproject.toml`, `CITATION.cff`, `CHANGELOG.md`, and `ftir_app/__main__.py` (`python3 -m ftir_app`).

## [0.4.3] - 2026-12-08 (DB v4.0.3 / KB v4.0.3)
- Removed copyrighted Coblentz Society spectrum (`SPEC2239`); re-tagged NIST SRD 69 US-EPA vapor-phase monomers (`SPEC2237`, `SPEC2238`) to `Gas-Phase-Transmission` (`2,238` open spectra total).
- Split crystal-specific ATR Fresnel–KK routing (`ATR-Diamond n₁=2.40`, `ATR-ZnSe n₁=2.42`, `ATR-Ge n₁=4.00`); fixed JCAMP-DX ASDF SQZ `'E'`/`'e'` regex collision, Kubelka–Munk DRIFTS metadata retention, `%R > 1.5` scaling, quote-aware CSV/semicolon splitting, and strict `G1 → G2` guard priority.

## [0.4.2] - 2026-12-07 (DB v4.0.2 / KB v4.0.2)
- Initial dual-core open biomass FTIR database (`9,076` active-SCIE band observations, `103` bands, `65` verified quarantined traps) paired with zero-dependency browser deployment.
