# Changelog

All notable changes to **EZFTIR** and **EZFTIR DB** are documented in this file.

## [0.5.1] - 2026-12-22 (DB v4.0.4 / KB v4.0.4)

### Spectroscopic Terminology Alignment, Metrology Simplification, UI Integration & Self-Contained Reproducibility
- **Spectroscopic Terminology, Metrology & Contract Alignment (`ftir_app/physics.py`, `ftir_app/metrology.py`, `ftir_app/quick_interpret.py`, `ftir_app/server.py`):** Replaced non-spectroscopic control-engineering labels with standard vibrational spectroscopy terms (`spectral_guard_thresholds`, `guard_margins`, `baseline_screening`, `safeguarded_anderson_m3_residual_monotone`), locked explicit AA(3) solver metadata (`regularized_normal_equations_partial_pivot_gaussian`, `l2_squared_residual_monotone`, `[1e-8, 1.0]` clipping, default 30 / max 40 iterations) in `PROVENANCE_CONTRACT`, aligned NIST SRM 1921b reference band centers to official Certificate Table 4 vacuum minima (`3025.99`–`906.63 cm^-1`, requiring `>= 4` matched bands for `PASS`), attributed the Ge Sellmeier coefficients accurately to Barnes & Piltch (1979, consistent with Li 1980), enforced `G1–G6` suppression consistently across `kb_indices`, Top-K match `precomputed_indices`, and `/api/presets`, fixed analytic GUM scale invariance, truncated-spectrum (`<= 1680 cm^-1`) `A_1510` fallback, and zero-clamped `LOI*` boundary handling, added Fresnel–KK corrected `.jdx` export (`exports["jcamp_dx_corrected"]`), and consolidated the v0.5 test suite into `ftir_app/tests/test_v05_spectroscopy.py` (`122/122` unit tests).
- **Metrology Simplification (`ftir_app/metrology.py`, `ftir_app/quick_interpret.py`, `ftir_app/server.py`):** Removed the approximate 1-pass optical perturbation helper and unused FFT helper; runtime uncertainty reporting now focuses strictly on closed-form analytic JCGM 100:2008 GUM (`analytic_gum_propagate`), complemented offline by full Study B/C Monte Carlo ($M=1{,}000$) and Saltelli–Sobol ($N=1{,}024$) sensitivity analysis.
- **Web UI Integration (`ftir_app/static/`):** Surfaced analytic GUM $\pm U_{95}$ intervals, 3-tier TCI interlock status (`VALID`/`DEGRADED`/`SUPPRESSED`), ASTM E1421 passive $\mathrm{CO}_2$ diagnostics, and JCAMP-DX (`.jdx`) export directly in the strict-CSP Quick Interpret workspace.
- **Self-Contained Study A–C Reproducer (`scripts/reproduce_saa_studies.py`):** Replaced the legacy local-path verification script with a portable, zero-external-dependency pure-Python reproducer computing all Study A–C manuscript benchmarks (including iterative dispersive Harrick $d_e$, high-NA Gauss–Legendre converging-cone sensitivity, and Monte Carlo / Saltelli–Sobol variance decomposition) live from `EZFTIR` + `DB v4.0.4`.

## [0.5.0] - 2026-12-21 (DB v4.0.4 / KB v4.0.4)

### Optical Physics, Metrology & Numerical Solvers
- **Published Mid-IR Sellmeier IRE Dispersion (`ftir_app/physics.py`):** Replaced constant crystal indices with pointwise Sellmeier dispersion equations for diamond (Peter 1923 UV–Vis extrapolated to mid-IR; $\tilde{\nu}\ge 400\text{ cm}^{-1}$, $n_c = 1.6832$), ZnSe (Tatian 1984, $\tilde{\nu}\ge 650\text{ cm}^{-1}$), and Ge (Barnes & Piltch 1979 / Li 1980, $\tilde{\nu}\ge 650\text{ cm}^{-1}$), flagging out-of-window cutoff queries.
- **Anti-Hermitian Odd-$u$ Kramers–Kronig & Five-Channel Optical Export:** Implemented anti-symmetric odd-$u$ ($u(-\tilde{\nu})=-u(\tilde{\nu})$) packed real FFT Hilbert retrieval ($M=16{,}384$, zero arbitrary `2050 cm⁻¹` pinning) with mandatory principal-branch $\operatorname{Re}(\hat{n}_2)\ge 0$ sign enforcement, zero silent $k_2<0$ clamping (`clipped_points` telemetry, `P-07`), and full 5-channel optical export ($n_2$, $k_2$, $\alpha$, $\varepsilon'$, $\varepsilon''$, concentration-linear $\tilde{\nu}\varepsilon''(\tilde{\nu})$, $\tilde{\nu}k_2$, and Clausius–Mossotti).
- **Safeguarded Off-$45^\circ$ Anderson Acceleration (`AA(3)`), Pre-KK Baseline Screening & Cone $\Pi_7$:** Added residual-monotone Type-II Anderson acceleration (`m=3`, Tikhonov-regularized normal equations solved via partial-pivoted Gaussian elimination, $L_2^2$ residual acceptance, `[1e-8, 1.0]` clipping, default 30 / max 40 iterations) for $|\theta - 45^\circ|\ge 10^{-6\,\circ}$ (`P-02`), honest `converged=False` flagging on Blaschke sub-critical breakdown, band-free transparent-window pre-KK scattering screening, and dimensionless converging-cone $\Pi_7 = \Delta\theta / (\theta - \theta_c)$ spillover screening.
- **Continuous Sobolev-$H^2$ Non-Uniform AsLS (`P-01`):** Replaced uniform discrete differences with divided-difference Sobolev-$H^2$ $O(N)$ pentadiagonal $LDL^\top$ AsLS ($\lambda=10^6$, $p=0.01$, max 15 iterations, canonical ascending orientation; $0.0\text{ AU}$ uniform parity, $0.0054\text{ AU}$ peak-window / $0.0070\text{ AU}$ full-spectrum max error on $100\times$ non-uniform grid).
- **Six Coupled Spectral Applicability Guards (`G1–G6`) & 3-Tier TCI Interlock (`ftir_app/physics.py`):** Added coupled char-corner guard ($h_{\mathrm{G1,char}}$: $0$ coupled-corner escapes across `2,238` DB spectra, $21$ carbohydrate-bearing woods/foliage spared), acetylation guard `G5` ($\Phi_{\mathrm{C=O}} > 0.55 \wedge A_{1235}/A_{1055} > 0.12$: `52/60` = `86.7%` by G5, `53/60` = `88.3%` with G1), aliphatic wax/lipid guard `G6` ($h_{2920}/h_{2900} > 1.18 \wedge h_{2850}/h_{2900} > 0.65$), and deterministic `VALID`/`DEGRADED`/`SUPPRESSED` TCI interlocking.
- **JCGM 100:2008 Analytic GUM Uncertainty & ASTM E1421 Self-Checking (`ftir_app/metrology.py`):** Added first-order analytic GUM (`u_c`, `U_95`, variance shares), passive atmospheric $\mathrm{CO_2}$ drift detection, and active `NIST SRM 1921b` 7-band polystyrene verification.

### Interoperability, Provenance Contract (`P-01..P-10`) & Verification
- **Programmatic Provenance & JCAMP-DX Export (`P-01..P-10`):** Locked all 10 code-to-paper invariants in `PROVENANCE_CONTRACT` served live via `GET /api/provenance`, exposed optical parameters on `POST /api/quick-interpret`, preserved `kubelka_munk`/`log_1_over_r` provenance with $R>0.9999$ flagging (`P-05`), unified MGS QR smoothing (`P-08`), and added standard `.jdx` export with optical provenance (`P-09`).
- **Expanded Verification Suite:** Pure-Python stdlib unit tests, Node UI tests, and cross-Python determinism $\max|\Delta|=0.0$.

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
