"use strict";

const $ = (id) => document.getElementById(id);

const state = {
  lang: "tr",
  sources: [],
  source: null,
  series: null,
  result: null,
  mapping: null,
  kbMeta: null,
  kbCatalog: null,
  request: 0,
  tab: "peaks",
  viewMode: "spectrum",
  zoom: null,
  bandWindow: null,
  selectedPeakIndex: null,
  resolveTiedPlateaus: false,
  busy: false,
  healthMode: "local",
  maxUploadMib: 24,
  dbVersion: "4.0.2",
  spectraCount: 2239,
  observationsCount: 9076,
  engineVersion: "0.4.2",
  advLoaded: false,
};

const t = (key) => window.EZFTIR_I18N ? window.EZFTIR_I18N.t(state.lang, key) : key;

const fmt = (value, digits = 2) => {
  if (value == null || !Number.isFinite(value)) return "—";
  const locale = state.lang === "tr" ? "tr-TR" : "en-US";
  return value.toLocaleString(locale, {
    maximumFractionDigits: digits,
    minimumFractionDigits: digits,
  });
};

const fmtInt = (value) => {
  if (value == null || !Number.isFinite(value)) return "—";
  const locale = state.lang === "tr" ? "tr-TR" : "en-US";
  return Math.round(value).toLocaleString(locale);
};

const escapeHTML = (v) =>
  String(v ?? "").replace(/[&<>"']/g, (c) => ({
    "&": "&amp;",
    "<": "&lt;",
    ">": "&gt;",
    '"': "&quot;",
    "'": "&#39;",
  }[c]));

// CSV formula-injection neutralization for text cells; numbers are never altered.
function csvCell(value) {
  if (value == null) return "";
  if (typeof value === "number") return Number.isFinite(value) ? String(value) : "";
  let text = String(value);
  if (/^[=+\-@\t\r]/.test(text)) {
    text = "'" + text;
  }
  if (/[",\r\n]/.test(text)) {
    return '"' + text.replace(/"/g, '""') + '"';
  }
  return text;
}

function extent(values) {
  let lo = Infinity;
  let hi = -Infinity;
  for (const v of values) {
    if (v != null && Number.isFinite(v)) {
      if (v < lo) lo = v;
      if (v > hi) hi = v;
    }
  }
  return [lo, hi];
}

function status(message = "", error = false) {
  const el = $("status");
  if (!el) return;
  el.textContent = message;
  el.className = error ? "error" : "";
}

function busy(on) {
  state.busy = on;
  document.body.classList.toggle("busy", on);
  [
    "report-export",
    "json-export",
    "csv-export",
    "peaks-csv-export",
    "svg-export",
    "project-save",
    "apply-params",
  ].forEach((id) => {
    const el = $(id);
    if (el) el.disabled = on || !state.result;
  });
  const bibBtn = $("kb-bibtex-export");
  if (bibBtn) {
    const hasRefs = Boolean(state.result?.biomass_kb?.enabled && state.result?.biomass_kb?.matched_source_ids?.length);
    bibBtn.disabled = on || !hasRefs;
  }
}

async function api(path, options = {}) {
  const res = await fetch(path, options);
  const data = await res.json();
  if (!res.ok) throw Error(data.error || "Operation failed.");
  return data;
}

const post = (path, data) =>
  api(path, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify(data),
  });

function download(content, name, type) {
  const url = URL.createObjectURL(new Blob([content], { type }));
  const a = document.createElement("a");
  a.href = url;
  a.download = name;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 5000);
}

function safeName() {
  return (state.series?.label || "ezftir").replace(/[^a-zA-Z0-9_-]/g, "_").slice(0, 65);
}

function scaleLabel(mode) {
  if (mode === "absorbance") return t("unit.absorbance");
  if (mode === "transmittance_pct") return t("unit.transPct");
  if (mode === "transmittance_frac") return t("unit.transFrac");
  return mode || "—";
}

function applyLanguage(lang) {
  state.lang = lang === "en" ? "en" : "tr";
  if (document.documentElement) document.documentElement.lang = state.lang;
  $("lang-tr")?.setAttribute("aria-pressed", String(state.lang === "tr"));
  $("lang-en")?.setAttribute("aria-pressed", String(state.lang === "en"));
  document.querySelectorAll("[data-i18n]").forEach((el) => {
    el.textContent = t(el.dataset.i18n);
  });
  document.querySelectorAll("[data-i18n-placeholder]").forEach((el) => {
    el.placeholder = t(el.dataset.i18nPlaceholder);
  });
  $("file-input")?.setAttribute("aria-label", t("sidebar.openFile"));
  $("project-input")?.setAttribute("aria-label", t("topbar.openProject"));
  $("kb-enc-profile")?.setAttribute("aria-label", t("kb.filterProfileAria"));
  $("kb-enc-constituent")?.setAttribute("aria-label", t("kb.filterConstituentAria"));
  const modeEl = $("mode-indicator");
  if (modeEl) {
    modeEl.textContent = t(state.healthMode === "public" ? "sidebar.publicMode" : "sidebar.localMode");
  }
  const limEl = $("drop-zone-limit");
  if (limEl) {
    const mib = state.maxUploadMib || 24;
    limEl.textContent = state.lang === "tr"
      ? `Sürükle veya seç · en çok ${mib} MiB`
      : `Drop or browse · up to ${mib} MiB`;
  }
  const pillEl = $("qi-db-pill");
  if (pillEl) {
    const spTxt = fmtInt(state.spectraCount || 2239);
    const obTxt = fmtInt(state.observationsCount || 9076);
    pillEl.textContent = state.lang === "tr"
      ? `DB v${state.dbVersion || "4.0.2"} · ${spTxt} Spektrum · ${obTxt} SCIE Gözlem`
      : `DB v${state.dbVersion || "4.0.2"} · ${spTxt} Spectra · ${obTxt} SCIE Obs`;
  }
  renderSourceButtons();
  updateRunIdentity();
  populateKBSelectors();
  if (state.result) render();
  else {
    renderEncyclopedia();
    renderMisassignmentAudit();
    resetChartCursor();
  }
  if (typeof window !== "undefined" && window.EZFTIR_V04 && typeof window.EZFTIR_V04.onLanguageChange === "function") {
    window.EZFTIR_V04.onLanguageChange(state.lang);
  }
}

function resetChartCursor() {
  const readout = $("cursor-readout");
  if (readout) readout.textContent = t("chart.cursorIdle");
  $("hover-line")?.setAttribute("visibility", "hidden");
  $("hover-callout")?.setAttribute("visibility", "hidden");
}

function updateRunIdentity() {
  const series = state.mapping ? null : state.series;
  const identity = $("run-identity");
  const sourceEl = $("run-source");
  if (identity) identity.textContent = series?.label || "—";
  if (sourceEl) {
    sourceEl.textContent = series
      ? [
          series.source_label,
          series.filename,
          series.sheet ? (state.lang === "tr" ? "Sayfa: " : "Sheet: ") + series.sheet : null,
          Array.isArray(series.row_range)
            ? (state.lang === "tr" ? "Satır: " : "Rows: ") + series.row_range.join("–")
            : null,
        ]
          .filter(Boolean)
          .join(" · ")
      : "";
  }
}

function renderSourceButtons() {
  const container = $("sources");
  if (!container) return;
  container.replaceChildren(
    ...state.sources.map((source) => {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "source-button";
      btn.dataset.source = source.id;
      const active = state.source?.id === source.id;
      btn.classList.toggle("active", active);
      btn.setAttribute("aria-pressed", String(active));
      const title = state.lang === "tr" ? source.short_name_tr || source.short_name : source.short_name;
      const sub = state.lang === "tr" ? source.subtitle_tr || source.subtitle : source.subtitle;
      const strong = document.createElement("strong");
      strong.textContent = title || source.label;
      const small = document.createElement("small");
      small.textContent = `${sub} · ${fmtInt(source.point_count)} pts`;
      btn.replaceChildren(strong, small);
      btn.addEventListener("click", () => loadSource(source.id));
      return btn;
    })
  );
}

function renderSeriesBrowser() {
  const browser = $("series-browser");
  if (!browser) return;
  const list = state.mapping ? [] : state.source?.series || [];
  if (!list.length) {
    const empty = document.createElement("p");
    empty.className = "quiet";
    empty.textContent = t("sidebar.selectSource");
    browser.replaceChildren(empty);
    return;
  }
  browser.replaceChildren(
    ...list.map((item, idx) => {
      const btn = document.createElement("button");
      btn.type = "button";
      btn.className = "run-entry";
      const isCurrent = item === state.series;
      btn.setAttribute("aria-pressed", String(isCurrent));
      const strong = document.createElement("strong");
      strong.textContent = item.label || "Spectrum " + (idx + 1);
      const small = document.createElement("small");
      small.textContent = `${fmtInt(item.points?.length || 0)} pts · ${item.source_units?.y || ""}`;
      btn.replaceChildren(strong, small);
      btn.addEventListener("click", () => {
        selectSeries(idx);
        runAnalysis();
      });
      return btn;
    })
  );
}

function currentSettings() {
  const promRaw = $("ctrl-prominence")?.value?.trim() ?? "";
  const logLam = Number($("ctrl-asls-loglam")?.value ?? 6);
  const tolRaw = Number($("ctrl-kb-tol")?.value ?? 12);
  return {
    target_y_mode: $("ctrl-target-y")?.value || "source",
    baseline_method: $("ctrl-baseline")?.value || "none",
    asls_lambda: Math.pow(10, Number.isFinite(logLam) ? logLam : 6),
    asls_p: Number($("ctrl-asls-p")?.value ?? 0.01),
    asls_max_iter: Number($("ctrl-asls-iter")?.value ?? 15),
    window: Number($("ctrl-window")?.value ?? 1),
    poly_order: Number($("ctrl-poly-order")?.value ?? 2),
    peak_min_prominence: promRaw === "" ? null : Number(promRaw),
    peak_min_distance_cm1: Number($("ctrl-min-dist")?.value ?? 10),
    peak_max_count: Number($("ctrl-max-peaks")?.value ?? 25),
    band_window: state.bandWindow,
    invert_x: Boolean($("invert-x")?.checked ?? true),
    view_mode: state.viewMode,
    zoom: state.zoom,
    kb_enabled: Boolean($("ctrl-kb-enabled")?.checked ?? true),
    kb_profile: $("ctrl-kb-profile")?.value || "raw_lignocellulosic_general",
    kb_tolerance_cm1: Number.isFinite(tolRaw) ? tolRaw : 12,
    sampling_mode_hint: $("ctrl-sampling-mode")?.value || "unspecified",
    detect_d2_shoulders: Boolean($("ctrl-kb-d2")?.checked ?? false),
  };
}

function applySettingsToControls(settings) {
  if (!settings) return;
  if ($("ctrl-target-y")) $("ctrl-target-y").value = settings.target_y_mode ?? "source";
  if ($("ctrl-baseline")) $("ctrl-baseline").value = settings.baseline_method ?? "none";
  if ($("ctrl-asls-loglam")) $("ctrl-asls-loglam").value = String(Math.round(Math.log10(settings.asls_lambda || 1e6) * 10) / 10);
  if ($("ctrl-asls-p")) $("ctrl-asls-p").value = String(settings.asls_p ?? 0.01);
  if ($("ctrl-asls-iter")) $("ctrl-asls-iter").value = String(settings.asls_max_iter ?? 15);
  if ($("ctrl-window")) $("ctrl-window").value = String(settings.window ?? 1);
  if ($("ctrl-poly-order")) $("ctrl-poly-order").value = String(settings.poly_order ?? 2);
  if ($("ctrl-prominence")) $("ctrl-prominence").value = settings.peak_min_prominence == null ? "" : String(settings.peak_min_prominence);
  if ($("ctrl-min-dist")) $("ctrl-min-dist").value = String(settings.peak_min_distance_cm1 ?? 10);
  if ($("ctrl-max-peaks")) $("ctrl-max-peaks").value = String(settings.peak_max_count ?? 25);
  if ($("invert-x")) $("invert-x").checked = settings.invert_x !== false;
  if ($("ctrl-kb-enabled")) $("ctrl-kb-enabled").checked = settings.kb_enabled !== false;
  if ($("ctrl-kb-profile")) $("ctrl-kb-profile").value = settings.kb_profile || "raw_lignocellulosic_general";
  if ($("ctrl-kb-tol")) $("ctrl-kb-tol").value = String(settings.kb_tolerance_cm1 ?? 12);
  if ($("ctrl-sampling-mode")) $("ctrl-sampling-mode").value = settings.sampling_mode_hint || "unspecified";
  if ($("ctrl-kb-d2")) $("ctrl-kb-d2").checked = Boolean(settings.detect_d2_shoulders);
  state.viewMode = settings.view_mode || "spectrum";
  state.zoom = settings.zoom || null;
  state.bandWindow = settings.band_window || null;
  syncControlVisibility();
  updateViewButtons();
}

function setResolveTiedPlateaus(enabled) {
  state.resolveTiedPlateaus = Boolean(enabled);
}

function resetControlsToDefaults() {
  state.resolveTiedPlateaus = false;
  applySettingsToControls({
    target_y_mode: "source",
    baseline_method: "none",
    asls_lambda: 1e6,
    asls_p: 0.01,
    asls_max_iter: 15,
    window: 1,
    poly_order: 2,
    peak_min_prominence: null,
    peak_min_distance_cm1: 10,
    peak_max_count: 25,
    band_window: null,
    invert_x: true,
    view_mode: "spectrum",
    zoom: null,
    kb_enabled: true,
    kb_profile: "raw_lignocellulosic_general",
    kb_tolerance_cm1: 12,
    sampling_mode_hint: "unspecified",
    detect_d2_shoulders: false,
  });
  if ($("zoom-low")) $("zoom-low").value = "";
  if ($("zoom-high")) $("zoom-high").value = "";
  if ($("band-low")) $("band-low").value = "";
  if ($("band-high")) $("band-high").value = "";
  if ($("band-result")) $("band-result").textContent = "";
}

function syncControlVisibility() {
  const aslsBox = $("asls-params");
  if (aslsBox) aslsBox.hidden = $("ctrl-baseline")?.value !== "asls";
  const kbSub = $("kb-sub-controls");
  if (kbSub) kbSub.hidden = !Boolean($("ctrl-kb-enabled")?.checked ?? true);
  const win = Number($("ctrl-window")?.value ?? 1);
  const polyEl = $("ctrl-poly-order");
  if (polyEl) {
    polyEl.disabled = win === 1;
    if (win === 5 && polyEl.value === "3") polyEl.value = "2";
  }
}

function updateViewButtons() {
  document.querySelectorAll("[data-view]").forEach((btn) => {
    btn.setAttribute("aria-pressed", String(btn.dataset.view === state.viewMode));
  });
}

async function loadSource(id) {
  const request = ++state.request;
  busy(true);
  status(t("status.readingSource"));
  try {
    const source = await api("/api/source?id=" + encodeURIComponent(id));
    if (request !== state.request) return;
    setSource(source);
    await runAnalysis(request);
  } catch (error) {
    if (request === state.request) status(error.message, true);
  } finally {
    if (request === state.request) busy(false);
  }
}

function setSource(source, keepSettings = false) {
  state.source = source;
  state.result = null;
  state.mapping = null;
  state.selectedPeakIndex = null;
  if (!keepSettings) resetControlsToDefaults();
  $("mapping-panel").hidden = true;
  $("analysis-surface").hidden = false;
  $("series-select").replaceChildren(
    ...source.series.map((s, i) => {
      const opt = document.createElement("option");
      opt.value = String(i);
      opt.textContent = s.label;
      return opt;
    })
  );
  renderSourceButtons();
  selectSeries(0);
}

function selectSeries(index) {
  state.series = state.source.series[index];
  state.selectedPeakIndex = null;
  $("series-select").value = String(index);
  updateRunIdentity();
  renderSeriesBrowser();
  resetChartCursor();
}

async function runAnalysis(request = ++state.request) {
  if (!state.series) return;
  const cfg = currentSettings();
  state.result = null;
  chartGeometry = null;
  updateRunIdentity();
  resetChartCursor();
  busy(true);
  try {
    const result = await post("/api/analyze", {
      series: state.series,
      target_y_mode: cfg.target_y_mode,
      baseline_method: cfg.baseline_method,
      asls_lambda: cfg.asls_lambda,
      asls_p: cfg.asls_p,
      asls_max_iter: cfg.asls_max_iter,
      window: cfg.window,
      poly_order: cfg.poly_order,
      peak_min_prominence: cfg.peak_min_prominence,
      peak_min_distance_cm1: cfg.peak_min_distance_cm1,
      peak_max_count: cfg.peak_max_count,
      band_window: cfg.band_window,
      kb_enabled: cfg.kb_enabled,
      kb_profile: cfg.kb_profile,
      kb_tolerance_cm1: cfg.kb_tolerance_cm1,
      sampling_mode_hint: cfg.sampling_mode_hint,
      detect_d2_shoulders: cfg.detect_d2_shoulders,
      resolve_tied_plateaus: Boolean(state.resolveTiedPlateaus),
    });
    if (request !== state.request) return;
    state.result = result;
    render();
    status("");
  } catch (error) {
    if (request === state.request) {
      state.result = null;
      status(error.message, true);
    }
  } finally {
    if (request === state.request) busy(false);
  }
}

function render() {
  const r = state.result;
  const s = state.series;
  if (!r || !s) return;
  const m = r.metrics;
  const c = s.conditions || {};

  $("point-count").textContent = fmtInt(r.point_count);
  $("meta-scale").textContent = scaleLabel(s.source_units?.y);
  $("meta-mode").textContent = c.sampling_mode || t("meta.unspecified");
  $("run-kind-badge").textContent =
    (r.method.working_y_mode === "absorbance" ? "Absorbance (A)" : r.method.working_y_mode === "transmittance_pct" ? "%T" : "0–1 T") +
    " · " +
    r.method.baseline_method.toUpperCase();

  // Metrics Rail
  const cards = [
    [
      t("metric.range"),
      `${fmt(m.wavenumber_min_cm1, 0)}–${fmt(m.wavenumber_max_cm1, 0)}`,
      "cm⁻¹",
      t("metric.rangeNote"),
    ],
    [
      t("metric.peakCount"),
      fmtInt(m.peak_count),
      "",
      t("metric.peakCountNote"),
    ],
    [
      t("metric.strongest"),
      fmt(m.strongest_peak_cm1, 1),
      m.strongest_peak_cm1 != null ? "cm⁻¹" : "",
      m.strongest_peak_prominence != null
        ? `${t("metric.strongestNote")} (${fmt(m.strongest_peak_prominence, 4)})`
        : t("metric.strongestNote"),
    ],
    [
      t("metric.fwhm"),
      fmt(m.strongest_peak_fwhm_cm1, 2),
      m.strongest_peak_fwhm_cm1 != null ? "cm⁻¹" : "",
      t("metric.fwhmNote"),
    ],
  ];
  $("metrics").innerHTML = cards
    .map(
      ([label, val, unit, note]) =>
        `<div class="metric"><div class="metric-label">${escapeHTML(label)}</div><div class="metric-value">${escapeHTML(val)} <span>${escapeHTML(unit)}</span></div><div class="metric-note">${escapeHTML(note)}</div></div>`
    )
    .join("");

  // Subtitle & non-monotonic notice
  $("chart-title").textContent =
    state.viewMode === "deriv1"
      ? t("chart.titleD1")
      : state.viewMode === "deriv2"
      ? t("chart.titleD2")
      : t("chart.title");
  $("chart-subtitle").textContent = `${scaleLabel(r.method.working_y_mode)} · ${
    r.method.baseline_method === "none" ? t("base.none") : r.method.baseline_method
  } · ${r.method.window === 1 ? t("win.raw") : `${r.method.window}-pt QR deg ${r.method.poly_order}`}`;

  const notice = $("analysis-notice");
  if (r.method.x_order === "non_monotonic") {
    notice.hidden = false;
    notice.textContent =
      state.lang === "tr"
        ? "Dalga sayısı ekseni monoton değildir. Noktalar yeniden sıralanmadı; taban çizgisi, türevler ve tepe tespiti devre dışı bırakıldı."
        : "Wavenumber axis is not strictly monotonic. Points were not reordered; baseline, derivatives, and peak detection are disabled.";
  } else if (r.method.y_conversion_invalid_count > 0) {
    notice.hidden = false;
    notice.textContent =
      state.lang === "tr"
        ? `${r.method.y_conversion_invalid_count} noktada geçirgenlik <= 0 olduğundan absorbans tanımsız (null) bırakıldı; değerler kırpılmadı.`
        : `${r.method.y_conversion_invalid_count} points had transmittance <= 0 and were left null on absorbance conversion without clamping.`;
  } else {
    notice.hidden = true;
    notice.textContent = "";
  }

  // Peaks Tab & Biomass Reading DB Tab
  $("peak-count-badge").textContent = String(r.peaks.length);
  renderPeaksTable();
  renderBiomassKB();
  renderEncyclopedia();

  // Findings Tab
  $("interpretation").replaceChildren(
    ...r.findings.map((item) => {
      const li = document.createElement("li");
      li.textContent = state.lang === "tr" ? item.tr : item.en;
      return li;
    })
  );

  // Band Integration output
  const bandEl = $("band-result");
  if (r.band_integration) {
    const b = r.band_integration;
    bandEl.textContent =
      state.lang === "tr"
        ? `${fmt(b.low_cm1, 2)}–${fmt(b.high_cm1, 2)} cm⁻¹ · Kiriş üstü alan: ${fmt(b.chord_band_area, 4)} · Düzeltilmiş trapez alan: ${fmt(b.corrected_trapezoidal_area, 4)} · Yerel ekstremum: ${fmt(b.extremum_wavenumber_cm1, 2)} cm⁻¹ (${fmt(b.extremum_value, 4)})`
        : `${fmt(b.low_cm1, 2)}–${fmt(b.high_cm1, 2)} cm⁻¹ · Chord band area: ${fmt(b.chord_band_area, 4)} · Corrected trapezoidal area: ${fmt(b.corrected_trapezoidal_area, 4)} · Local extremum: ${fmt(b.extremum_wavenumber_cm1, 2)} cm⁻¹ (${fmt(b.extremum_value, 4)})`;
  } else {
    bandEl.textContent = "";
  }

  // Warnings Tab
  $("warning-count").textContent = String(r.warnings.length);
  const warnItems = r.warnings.length
    ? r.warnings.map((w) => (state.lang === "tr" ? w.tr : w.en))
    : [t("quality.none")];
  $("warnings").replaceChildren(
    ...warnItems.map((msg) => {
      const li = document.createElement("li");
      li.textContent = msg;
      return li;
    })
  );

  // Method & Provenance Tab
  const provRows = [
    [state.lang === "tr" ? "Kaynak" : "Source", s.source_label],
    [state.lang === "tr" ? "Dosya" : "File", s.filename],
    [state.lang === "tr" ? "Lisans" : "License", s.license || "—"],
    [state.lang === "tr" ? "Sayfa / Satırlar" : "Sheet / Rows", `${s.sheet || "—"} · ${Array.isArray(s.row_range) ? s.row_range.join("–") : "—"}`],
    [state.lang === "tr" ? "Kaynak sütunlar" : "Source columns", JSON.stringify(s.source_columns || {})],
    [state.lang === "tr" ? "Kaynak birimler" : "Source units", JSON.stringify(s.source_units)],
    ["File SHA-256", s.sha256 || "—"],
    ["Analysis points SHA-256", r.method.analysis_points_sha256],
    [state.lang === "tr" ? "Y dönüşümü" : "Y conversion", r.method.y_conversion_formula],
    [state.lang === "tr" ? "Taban çizgisi" : "Baseline", `${r.method.baseline_method} · ${JSON.stringify(r.method.baseline_diagnostics)}`],
    [state.lang === "tr" ? "Yumuşatma / QR" : "Smoothing / QR", r.method.smoothing],
    [state.lang === "tr" ? "1. Türev" : "1st Derivative", r.method.derivative_1st],
    [state.lang === "tr" ? "2. Türev" : "2nd Derivative", r.method.derivative_2nd],
    [state.lang === "tr" ? "Tepe kuralı" : "Peak rule", r.method.peak_rule],
    [
      state.lang === "tr" ? "SCIE Biyokütle Okuma DB" : "SCIE Biomass Reading DB",
      r.method.kb_enabled
        ? `${r.method.kb_id} v${r.method.kb_version} · profile=${r.method.kb_profile} · tol=±${r.method.kb_tolerance_cm1} cm⁻¹ · mode=${r.method.sampling_mode_hint}`
        : `${r.method.kb_id} v${r.method.kb_version} (disabled)`,
    ],
    ["Biomass KB SHA-256", r.method.kb_sha256 || "—"],
    [
      state.lang === "tr" ? "Eşleşen SCIE kaynak sayısı" : "Matched SCIE source count",
      r.biomass_kb?.enabled ? String(r.biomass_kb.summary?.matched_source_count ?? 0) : "0",
    ],
    [state.lang === "tr" ? "Motor / Zaman (UTC)" : "Engine / Timestamp (UTC)", `${r.engine_name} ${r.engine_version} · ${r.created_at_utc}`],
  ];
  $("provenance").innerHTML =
    provRows.map(([k, v]) => `<dt>${escapeHTML(k)}</dt><dd>${escapeHTML(v)}</dd>`).join("") +
    (s.doi
      ? `<dt>DOI</dt><dd><a href="${escapeHTML(_doiURL(s.doi))}" target="_blank" rel="noopener">${escapeHTML(s.doi)}</a></dd>`
      : "");
  $("conditions-json").textContent = JSON.stringify(c, null, 2);
  $("method-json").textContent = JSON.stringify(r.method, null, 2);

  // Numerical Data Tab (first 120 points)
  const d = r.data;
  const headers =
    state.lang === "tr"
      ? ["#", "ν̃ (cm⁻¹)", "Ham Y", "Etkin Y", "Taban", "Düzeltilmiş", "Yumuşatılmış", "dY/dν̃", "d²Y/dν̃²"]
      : ["#", "ν̃ (cm⁻¹)", "Raw Y", "Working Y", "Baseline", "Corrected", "Smoothed", "dY/dν̃", "d²Y/dν̃²"];
  $("data-table").innerHTML =
    `<table><thead><tr>${headers.map((h) => `<th>${escapeHTML(h)}</th>`).join("")}</tr></thead><tbody>` +
    d.wavenumber_cm1
      .slice(0, 120)
      .map(
        (wn, i) =>
          `<tr><td>${i + 1}</td><td>${fmt(wn, 2)}</td><td>${fmt(d.original_y[i], 5)}</td><td>${fmt(d.working_y[i], 5)}</td><td>${fmt(d.baseline[i], 5)}</td><td>${fmt(d.corrected_y[i], 5)}</td><td>${fmt(d.smoothed_y[i], 5)}</td><td>${fmt(d.first_derivative[i], 6)}</td><td>${fmt(d.second_derivative[i], 6)}</td></tr>`
      )
      .join("") +
    "</tbody></table>";

  $("source-footer").textContent = `${s.source_label} · ${fmtInt(r.point_count)} pts · ${r.method.x_order}`;
  $("footer-engine").textContent = `${r.engine_name} ${r.engine_version} · MIT License`;

  drawChart();
}

function _peakMatchMap(r) {
  const map = new Map();
  const list = r?.biomass_kb?.enabled ? r.biomass_kb.feature_matches || [] : [];
  for (const fm of list) {
    if (fm.feature_type === "peak_0th" && fm.peak_number != null) {
      map.set(fm.peak_number, fm);
    }
  }
  return map;
}

function renderPeaksTable() {
  const r = state.result;
  const container = $("peaks-table");
  if (!r || !container) return;
  if (!r.peaks.length) {
    const tiedCount = Array.isArray(r.tied_peak_spans) ? r.tied_peak_spans.length : 0;
    if (tiedCount > 0 && r.method?.window === 1) {
      const tr = state.lang === "tr";
      const hint = tr
        ? `${fmtInt(tiedCount)} adet düz/kuantize tepe platosu ham veride (pencere=1) tek bir dalga sayısına indirgenmeden bırakıldı. Pikleri tespit etmek için QR yumuşatma (pencere=11) uygulayabilirsiniz.`
        : `${fmtInt(tiedCount)} flat/quantized peak plateaus were found on raw data (window=1) without forcing a single wavenumber. Apply QR smoothing (window=11) to detect peaks cleanly.`;
      const needAbs = Boolean(state.series?.source_units?.y && state.series.source_units.y !== "absorbance");
      const btnLabel = needAbs
        ? (tr ? "QR pencere=11 + Absorbans uygula" : "Apply QR window=11 + Absorbance")
        : (tr ? "QR pencere=11 uygula" : "Apply QR window=11");
      container.innerHTML = `<div class="qi-warning-banner"><p>${escapeHTML(hint)}</p><button id="peaks-apply-qr11" class="small-button" type="button">${escapeHTML(btnLabel)}</button></div>`;
      $("peaks-apply-qr11")?.addEventListener("click", () => {
        if ($("ctrl-window")) $("ctrl-window").value = "11";
        if ($("ctrl-target-y") && state.series?.source_units?.y && state.series.source_units.y !== "absorbance") {
          $("ctrl-target-y").value = "absorbance";
        }
        setResolveTiedPlateaus(true);
        syncControlVisibility();
        runAnalysis();
      });
    } else {
      container.innerHTML = `<p class="quiet">${escapeHTML(t("peaks.empty"))}</p>`;
    }
    return;
  }
  const kbOn = Boolean(r.biomass_kb?.enabled);
  const matchMap = _peakMatchMap(r);
  const cols =
    state.lang === "tr"
      ? ["#", "ν̃ (cm⁻¹)", "Parabolik ν̃", "Şiddet", "Ham Y", "Belirginlik", "FWHM (cm⁻¹)", "Taban aralığı (cm⁻¹)", "Kiriş üstü alan", "d²Y/dν̃²", ...(kbOn ? ["SCIE Aday Bant"] : [])]
      : ["#", "ν̃ (cm⁻¹)", "Parabolic ν̃", "Intensity", "Raw Y", "Prominence", "FWHM (cm⁻¹)", "Base span (cm⁻¹)", "Area above chord", "d²Y/dν̃²", ...(kbOn ? ["SCIE Candidate Band"] : [])];

  const rows = r.peaks
    .map((p) => {
      let kbCell = "";
      if (kbOn) {
        const fm = matchMap.get(p.peak_number);
        if (fm?.quarantined_artifact) {
          const code = fm.artifact_flags?.[0] || "ARTIFACT";
          kbCell = `<td><button type="button" class="inline-kb-btn" data-jump-kb="1"><span class="kb-badge kb-badge-artifact">⚠ ${escapeHTML(code)}</span></button></td>`;
        } else if (fm?.candidates?.length) {
          const top = fm.candidates[0];
          const extra = fm.candidates.length > 1 ? ` +${fm.candidates.length - 1}` : "";
          const label = state.lang === "tr" ? top.name_tr : top.name_en;
          const badgeCls = top.in_selected_profile ? (top.match_zone === "core" ? "kb-badge-core" : "kb-badge-margin") : "kb-badge-cross";
          const artFlag = fm.artifact_flags?.length ? ` <span class="kb-badge kb-badge-artifact">⚠</span>` : "";
          kbCell = `<td><button type="button" class="inline-kb-btn" data-jump-kb="1"><span class="kb-badge ${badgeCls}">${escapeHTML(top.band_id)}</span> ${escapeHTML(label.slice(0, 34))}${extra ? ` <span class="kb-badge">${escapeHTML(extra)}</span>` : ""}${artFlag}</button></td>`;
        } else {
          kbCell = `<td><span class="quiet">—</span></td>`;
        }
      }
      return `<tr data-peak-idx="${p.index}" class="${state.selectedPeakIndex === p.index ? "selected-peak" : ""}"><td>${p.peak_number}</td><td>${fmt(p.wavenumber_cm1, 2)}</td><td>${fmt(p.parabolic_vertex_cm1, 2)}</td><td>${fmt(p.intensity, 5)}</td><td>${fmt(p.raw_intensity, 5)}</td><td>${fmt(p.prominence, 5)}</td><td>${fmt(p.fwhm_cm1, 2)}</td><td>${fmt(p.base_low_cm1, 1)}–${fmt(p.base_high_cm1, 1)}</td><td>${fmt(p.area_above_chord, 4)}</td><td>${fmt(p.second_derivative, 6)}</td>${kbCell}</tr>`;
    })
    .join("");
  container.innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${escapeHTML(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
  container.querySelectorAll("tbody tr").forEach((tr) => {
    tr.addEventListener("click", (ev) => {
      if (ev.target.closest("[data-jump-kb]")) {
        setTab("kb");
        return;
      }
      const idx = Number(tr.dataset.peakIdx);
      state.selectedPeakIndex = state.selectedPeakIndex === idx ? null : idx;
      renderPeaksTable();
      drawChart();
    });
  });
}

// ---------------------------------------------------------------------------
// Verified Active-SCIE Biomass FTIR Reading Database UI & Encyclopedia
// ---------------------------------------------------------------------------
function populateKBSelectors() {
  const profiles = state.kbMeta?.profiles || state.kbCatalog?.profiles || [];
  const profSel = $("ctrl-kb-profile");
  if (profSel && profiles.length) {
    const cur = profSel.value || "raw_lignocellulosic_general";
    profSel.replaceChildren(
      ...profiles.map((p) => {
        const opt = document.createElement("option");
        opt.value = p.id;
        opt.textContent = state.lang === "tr" ? p.name_tr : p.name_en;
        return opt;
      })
    );
    profSel.value = cur;
  }
  const encProf = $("kb-enc-profile");
  if (encProf && profiles.length) {
    const cur = encProf.value || "all";
    const allOpt = document.createElement("option");
    allOpt.value = "all";
    allOpt.textContent = t("kb.filterAllProfiles");
    encProf.replaceChildren(
      allOpt,
      ...profiles.map((p) => {
        const opt = document.createElement("option");
        opt.value = p.id;
        opt.textContent = state.lang === "tr" ? p.name_tr : p.name_en;
        return opt;
      })
    );
    encProf.value = cur;
  }
  const encConst = $("kb-enc-constituent");
  const constituents = state.kbCatalog?.constituents || [];
  if (encConst && constituents.length) {
    const cur = encConst.value || "all";
    const locale = state.lang === "tr" ? "tr" : "en";
    const sortedConstituents = constituents
      .slice()
      .sort((a, b) => _constituentLabel(a).localeCompare(_constituentLabel(b), locale));
    const allOpt = document.createElement("option");
    allOpt.value = "all";
    allOpt.textContent = t("kb.filterAllConstituents");
    encConst.replaceChildren(
      allOpt,
      ...sortedConstituents.map((c) => {
        const opt = document.createElement("option");
        opt.value = c;
        opt.textContent = _constituentLabel(c);
        return opt;
      })
    );
    encConst.value = cur;
  }
}

function _normSearch(value) {
  return String(value ?? "")
    .normalize("NFKC")
    .replace(/[\u2013\u2014\u2212]/g, "-")
    .toLowerCase()
    .replace(/\u0307/g, "")
    .replace(/ı/g, "i");
}

function _constituentLabel(slug, lang = state.lang) {
  const raw = String(slug ?? "").trim();
  if (!raw) return "—";
  const key = `kb.const.${raw}`;
  const strings = window.EZFTIR_I18N?.STRINGS;
  if (strings?.[lang] && Object.prototype.hasOwnProperty.call(strings[lang], key)) {
    return strings[lang][key];
  }
  if (strings?.en && Object.prototype.hasOwnProperty.call(strings.en, key)) {
    return strings.en[key];
  }
  return raw
    .split("_")
    .filter(Boolean)
    .map((part) =>
      part.length <= 2 && part === part.toUpperCase()
        ? part
        : part.charAt(0).toUpperCase() + part.slice(1).toLowerCase()
    )
    .join(" / ");
}

function _doiURL(doi) {
  return "https://doi.org/" + String(doi || "").split("/").map(encodeURIComponent).join("/");
}

function _indexStatusLabel(status) {
  const tr = state.lang === "tr";
  const labels = {
    computed: tr ? "hesaplandı" : "computed",
    partial_convention: tr ? "kısmi kural" : "partial convention",
    weak_or_missing_band: tr ? "zayıf/eksik bant" : "weak/missing band",
    out_of_measured_range: tr ? "aralık dışı" : "out of range",
    undefined_in_window: tr ? "pencerede tanımsız" : "undefined in window",
    blocked_transmittance_scale: tr ? "%T engelli" : "blocked (%T)",
    blocked_carbonate_interference: tr ? "karbonat engelli" : "blocked (CaCO₃)",
    blocked_non_monotonic: tr ? "monoton değil" : "non-monotonic",
    blocked_undefined_points: tr ? "tanımsız noktalar" : "undefined points",
  };
  return labels[status] || status;
}

function _doiPillHTML(src) {
  const isPdf = src.verification_tier === "full_text_verified";
  const isXml = src.verification_tier === "full_text_pmc_xml_table";
  const shortText = src.short || `${src.short_authors} (${src.year})`;
  const tierLabel = isPdf ? "FT" : isXml ? "XML" : "MC";
  const tierCls = isPdf ? "tier-ft" : isXml ? "tier-pmc" : "tier-mc";
  const tierTitle =
    state.lang === "tr"
      ? isPdf
        ? "Undermind tam metin PDF doğrulandı (Aktif SCIE)"
        : isXml
        ? "PMC Açık Erişim JATS XML tablosundan birebir çıkarıldı (Aktif SCIE)"
        : "Undermind + Crossref DOI/üstveri doğrulandı (Aktif SCIE)"
      : isPdf
      ? "Full-text PDF verified via Undermind (active SCIE)"
      : isXml
      ? "Verbatim JATS XML table extracted from PMC Open Access (active SCIE)"
      : "DOI & metadata verified via Undermind + Crossref (active SCIE)";
  return `<a class="doi-pill" href="${escapeHTML(_doiURL(src.doi))}" target="_blank" rel="noopener" title="${escapeHTML(tierTitle)}"><span class="tier-tag ${tierCls}">${tierLabel}</span>${escapeHTML(shortText)}</a>`;
}

function _empiricalStatsHTML(emp) {
  if (!emp || !emp.n_observations) return "";
  const tr = state.lang === "tr";
  const pills = [];
  pills.push(
    `<span class="emp-pill">${tr ? "Ampirik" : "Empirical"}: N=${fmtInt(emp.n_observations)} ${tr ? "gözlem" : "obs"} (${fmtInt(emp.n_papers_empirical)} SCIE)</span>`
  );
  if (emp.median_cm1 != null) {
    const iqr =
      emp.q25_cm1 != null && emp.q75_cm1 != null
        ? ` · IQR ${fmt(emp.q25_cm1, 1)}–${fmt(emp.q75_cm1, 1)}`
        : "";
    pills.push(`<span class="emp-pill">${tr ? "Medyan" : "Median"} ${fmt(emp.median_cm1, 1)} cm⁻¹${iqr}</span>`);
  }
  if (emp.atr_minus_kbr_cm1 != null) {
    const sign = emp.atr_minus_kbr_cm1 >= 0 ? "+" : "";
    pills.push(
      `<span class="emp-pill emp-pill-shift">ATR−KBr Δ=${sign}${fmt(emp.atr_minus_kbr_cm1, 1)} cm⁻¹ (${emp.atr_n}/${emp.kbr_n})</span>`
    );
  }
  let obsDrawer = "";
  const samples = emp.sample_observations || [];
  if (samples.length) {
    const rowsHtml = samples
      .map((ob) => {
        const modeTag = ob.sampling_mode && ob.sampling_mode !== "unspecified" ? ` · ${ob.sampling_mode.toUpperCase()}` : "";
        return `<div class="emp-obs-row"><a class="doi-pill" href="${escapeHTML(_doiURL(ob.doi))}" target="_blank" rel="noopener">${escapeHTML(ob.cite_key)} (${ob.year})</a> <span class="mono-cell">${fmt(ob.wn_cm1, 1)} cm⁻¹ · ${escapeHTML(ob.table_locator)}${escapeHTML(modeTag)}</span> — “${escapeHTML(ob.assignment_verbatim)}”</div>`;
      })
      .join("");
    obsDrawer = `<details class="emp-obs-details"><summary>${tr ? `Birebir SCIE tablo satırlarını göster (${samples.length}/${emp.n_observations})` : `Show verbatim SCIE table rows (${samples.length}/${emp.n_observations})`}</summary><div class="emp-obs-list">${rowsHtml}</div></details>`;
  }
  return `<div class="emp-strip">${pills.join("")}</div>${obsDrawer}`;
}

function renderBiomassKB() {
  const r = state.result;
  const kb = r?.biomass_kb;
  const badge = $("kb-match-badge");
  const metaPill = $("kb-meta-pill");
  const scopeNote = $("kb-scope-note");
  const disabledNotice = $("kb-disabled-notice");
  const activeContent = $("kb-active-content");
  const bibBtn = $("kb-bibtex-export");

  if (metaPill) {
    const stats = state.kbMeta?.stats || state.kbCatalog?.stats;
    const shaShort = (kb?.kb_sha256 || state.kbMeta?.kb_sha256 || "").slice(0, 12);
    if (stats) {
      const obsPart = stats.empirical_observation_count
        ? ` · ${fmtInt(stats.empirical_observation_count)} ${state.lang === "tr" ? "Tablo Gözlemi" : "Table Obs."}`
        : "";
      const audPart = stats.misassignment_audit_count
        ? ` · ${fmtInt(stats.misassignment_audit_count)} ${state.lang === "tr" ? "Hata Denetimi" : "Audited Errors"}`
        : "";
      metaPill.textContent =
        state.lang === "tr"
          ? `${fmtInt(stats.source_count)} Aktif-SCIE (${fmtInt(stats.full_text_verified_count)} Tam Metin)${obsPart} · ${stats.band_count} Bant · ${stats.profile_count} Profil · ${stats.index_count} İndeks${audPart} · SHA-256 ${shaShort}…`
          : `${fmtInt(stats.source_count)} Active-SCIE (${fmtInt(stats.full_text_verified_count)} Full-Text)${obsPart} · ${stats.band_count} Bands · ${stats.profile_count} Profiles · ${stats.index_count} Indices${audPart} · SHA-256 ${shaShort}…`;
    } else if (kb) {
      metaPill.textContent = `${kb.kb_id} v${kb.kb_version} · SHA-256 ${(kb.kb_sha256 || "").slice(0, 12)}…`;
    }
  }

  if (!kb || !kb.enabled) {
    if (badge) badge.textContent = "OFF";
    if (scopeNote) scopeNote.textContent = state.lang === "tr" ? state.kbMeta?.meta?.editorial_policy_tr || "" : state.kbMeta?.meta?.editorial_policy_en || "";
    if (disabledNotice) disabledNotice.hidden = false;
    if (activeContent) activeContent.hidden = true;
    if (bibBtn) bibBtn.disabled = true;
    return;
  }

  if (disabledNotice) disabledNotice.hidden = true;
  if (activeContent) activeContent.hidden = false;
  const sum = kb.summary || {};
  if (badge) badge.textContent = `${sum.matched_peaks_0th ?? 0}/${sum.total_peaks_0th ?? 0}`;
  if (scopeNote) scopeNote.textContent = state.lang === "tr" ? kb.scope_boundary.tr : kb.scope_boundary.en;
  if (bibBtn) bibBtn.disabled = state.busy || !(kb.matched_source_ids && kb.matched_source_ids.length);

  const sourcesById = new Map((kb.matched_sources || []).map((s) => [s.id, s]));
  for (const s of state.kbCatalog?.sources || []) {
    if (!sourcesById.has(s.id)) sourcesById.set(s.id, s);
  }

  // 1. Artifact Guards
  const artEl = $("kb-artifacts");
  if (artEl) {
    if (!kb.artifact_alerts?.length) {
      artEl.innerHTML = `<div class="kb-alert kb-alert-ok">${escapeHTML(t("kb.noArtifacts"))}</div>`;
    } else {
      artEl.innerHTML = kb.artifact_alerts
        .map((a) => {
          const cls = a.severity === "high" ? "kb-alert-high" : "kb-alert-medium";
          const name = state.lang === "tr" ? a.name_tr : a.name_en;
          const expl = state.lang === "tr" ? a.explanation_tr : a.explanation_en;
          const rem = state.lang === "tr" ? a.remediation_tr : a.remediation_en;
          const det = state.lang === "tr" ? a.detail_tr : a.detail_en;
          const wns = a.affected_wavenumbers_cm1?.length ? ` · ν̃: ${a.affected_wavenumbers_cm1.join(", ")} cm⁻¹` : "";
          const cites = (a.source_ids || [])
            .map((sid) => sourcesById.get(sid))
            .filter(Boolean)
            .map(_doiPillHTML)
            .join(" ");
          return `<div class="kb-alert ${cls}"><div class="kb-alert-title"><span>⚠ ${escapeHTML(a.id)} · ${escapeHTML(name)}${escapeHTML(wns)}</span><span class="kb-badge kb-badge-artifact">${escapeHTML(a.quarantine_matches ? (state.lang === "tr" ? "KARANTİNA" : "QUARANTINED") : (state.lang === "tr" ? "UYARI" : "CAUTION"))}</span></div><div>${escapeHTML(expl)}</div>${det ? `<div class="kb-alert-detail">${escapeHTML(det)}</div>` : ""}<div class="kb-alert-detail">${escapeHTML(rem)}</div><div class="cand-cites">${cites}</div></div>`;
        })
        .join("");
    }
  }

  // 2. Co-occurrence Corroborations
  const corrEl = $("kb-corroborations");
  if (corrEl) {
    corrEl.innerHTML = (kb.corroborations || [])
      .map((c) => {
        const cls = c.status === "corroborated" ? "corr-corroborated" : c.status === "partial" ? "corr-partial" : "corr-none";
        const name = state.lang === "tr" ? c.name_tr : c.name_en;
        const msg = state.lang === "tr" ? c.message_tr : c.message_en;
        const stTxt =
          c.status === "corroborated"
            ? state.lang === "tr"
              ? "Doğrulandı"
              : "Corroborated"
            : c.status === "partial"
            ? state.lang === "tr"
              ? "Kısmi"
              : "Partial"
            : state.lang === "tr"
            ? "Gözlenmedi"
            : "Not observed";
        return `<div class="corr-chip ${cls}"><div class="corr-head"><strong>${escapeHTML(name)}</strong><span class="corr-count">${escapeHTML(stTxt)} (${c.matched_count}/${c.total_bands})</span></div><div class="corr-wns">${escapeHTML(c.target_wns_cm1.join(" + "))} cm⁻¹${c.matched_wavenumbers_cm1?.length ? ` · hit: ${escapeHTML(c.matched_wavenumbers_cm1.join(", "))}` : ""}</div><div>${escapeHTML(msg)}</div></div>`;
      })
      .join("");
  }

  // 3. Peak & Shoulder Multi-Candidate Table
  const matchEl = $("kb-matches-table");
  if (matchEl) {
    const fms = kb.feature_matches || [];
    if (!fms.length) {
      matchEl.innerHTML = `<p class="quiet">${escapeHTML(t("kb.noMatches"))}</p>`;
    } else {
      const cols =
        state.lang === "tr"
          ? ["Özellik", "ν̃ (cm⁻¹)", "Şiddet / d²Y", "SCIE Literatür Aday Bantları (çoklu aday · kimyasal tanımlama değildir)"]
          : ["Feature", "ν̃ (cm⁻¹)", "Intensity / d²Y", "SCIE Literature Candidate Bands (multi-candidate · not chemical identification)"];
      const rows = fms
        .map((fm) => {
          const isD2 = fm.feature_type === "shoulder_d2";
          const typeBadge = isD2
            ? `<span class="kb-badge kb-badge-d2">${escapeHTML(fm.feature_id)} · d²Y</span>`
            : `<span class="kb-badge kb-badge-peak">${escapeHTML(fm.feature_id)} · 0th</span>`;
          const valCol = isD2 ? `d²Y ${fmt(fm.second_derivative, 5)}` : `${fmt(fm.intensity, 4)}${fm.fwhm_cm1 != null ? ` · FWHM ${fmt(fm.fwhm_cm1, 1)}` : ""}`;
          let candHTML = "";
          if (fm.quarantined_artifact) {
            candHTML = `<span class="kb-badge kb-badge-artifact">⚠ ${escapeHTML(fm.artifact_flags.join(", "))} — ${escapeHTML(state.lang === "tr" ? "Biyokütle eşleşmesinden karantinaya alındı" : "Quarantined from biomass matching")}</span>`;
          } else if (!fm.candidates?.length) {
            candHTML = `<span class="quiet">${escapeHTML(state.lang === "tr" ? "Seçilen profil ve tolerans içinde aday bant yok." : "No candidate band within selected profile and tolerance.")}</span>`;
          } else {
            const artWarn = fm.artifact_flags?.length
              ? `<div class="cand-caution">⚠ ${escapeHTML(state.lang === "tr" ? "Artefakt uyarısı:" : "Artifact caution:")} ${escapeHTML(fm.artifact_flags.join(", "))}</div>`
              : "";
            candHTML =
              artWarn +
              fm.candidates
                .map((c) => {
                  const name = state.lang === "tr" ? c.name_tr : c.name_en;
                  const assign = state.lang === "tr" ? c.assignment_tr : c.assignment_en;
                  const caut = state.lang === "tr" ? c.overlap_caution_tr : c.overlap_caution_en;
                  const zBadge = c.in_selected_profile
                    ? c.match_zone === "core"
                      ? `<span class="kb-badge kb-badge-core">${escapeHTML(t("kb.zoneCore"))}</span>`
                      : `<span class="kb-badge kb-badge-margin">${escapeHTML(t("kb.zoneMargin"))} Δ${fmt(c.delta_cm1, 1)}</span>`
                    : `<span class="kb-badge kb-badge-cross">${escapeHTML(state.lang === "tr" ? "çapraz-profil" : "cross-profile")}</span>`;
                  const shownCites = (c.citations || []).slice(0, 8);
                  const moreCount = Math.max(0, (c.total_citation_count || (c.source_ids || []).length) - shownCites.length);
                  const cites =
                    shownCites.map(_doiPillHTML).join(" ") +
                    (moreCount > 0 ? ` <span class="kb-badge">+${fmtInt(moreCount)} SCIE</span>` : "");
                  const empHtml = _empiricalStatsHTML(c.empirical_stats);
                  return `<div class="cand-item"><div class="cand-top"><span class="kb-badge">${escapeHTML(c.band_id)}</span> ${zBadge} <strong>${escapeHTML(name)}</strong> <span class="mono-cell">(${fmt(c.wn_min, 0)}–${fmt(c.wn_max, 0)}, c=${fmt(c.wn_center, 0)}, Δ=${c.delta_cm1 >= 0 ? "+" : ""}${fmt(c.delta_cm1, 1)})</span></div><div class="cand-desc">${escapeHTML(assign)}</div>${empHtml}${caut ? `<div class="cand-caution">ⓘ ${escapeHTML(caut)}</div>` : ""}<div class="cand-cites">${cites}</div></div>`;
                })
                .join("");
          }
          return `<tr><td class="mono-cell">${typeBadge}</td><td class="mono-cell">${fmt(fm.wavenumber_cm1, 2)}</td><td class="mono-cell">${escapeHTML(valCol)}</td><td class="cand-cell">${candHTML}</td></tr>`;
        })
        .join("");
      matchEl.innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${escapeHTML(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
    }
  }

  // 4. Dual-Convention ATR-Guarded Indices
  const idxBanner = $("kb-indices-banner");
  if (idxBanner) {
    if (kb.indices_blocked_reason === "blocked_transmittance_scale") {
      idxBanner.hidden = false;
      idxBanner.className = "trans-guard-banner";
      idxBanner.innerHTML = `<span>⚠ ${escapeHTML(t("kb.transGuardText"))}</span><button id="kb-convert-abs-btn" class="primary-button" type="button">${escapeHTML(t("kb.convertToAbsBtn"))}</button>`;
      $("kb-convert-abs-btn")?.addEventListener("click", () => {
        if ($("ctrl-target-y")) $("ctrl-target-y").value = "absorbance";
        runAnalysis();
      });
    } else if (kb.indices_blocked_reason) {
      idxBanner.hidden = false;
      idxBanner.className = "trans-guard-banner";
      const msg =
        kb.indices_blocked_reason === "blocked_non_monotonic"
          ? state.lang === "tr"
            ? "Dalga sayısı ekseni monoton olmadığı için yarı-nicel biyokütle indeksleri engellendi."
            : "Semi-quantitative biomass indices are blocked because the wavenumber axis is non-monotonic."
          : state.lang === "tr"
          ? "Yeterli sonlu veri noktası bulunmadığından yarı-nicel biyokütle indeksleri hesaplanamadı."
          : "Semi-quantitative biomass indices could not be computed due to undefined spectral values.";
      idxBanner.innerHTML = `<span>⚠ ${escapeHTML(msg)}</span>`;
    } else if (kb.carbonate_guard?.active) {
      idxBanner.hidden = false;
      idxBanner.className = "trans-guard-banner";
      const cgMsg = state.lang === "tr" ? kb.carbonate_guard.warning_tr : kb.carbonate_guard.warning_en;
      idxBanner.innerHTML = `<span>⚠ ${escapeHTML(cgMsg)}</span>`;
    } else {
      idxBanner.hidden = true;
      idxBanner.innerHTML = "";
    }
  }

  const idxTable = $("kb-indices-table");
  if (idxTable) {
    const cols =
      state.lang === "tr"
        ? ["İndeks", "Formül", "Yükseklik", "Alan", "ATR (ν̃d/ν̃n)", "Durum", "Yöntem Notu ve Kaynaklar"]
        : ["Index", "Formula", "Height", "Area", "ATR (ν̃d/ν̃n)", "Status", "Method Caveat & Sources"];
    const orderedIndices = (kb.indices || [])
      .slice()
      .sort((a, b) => Number(Boolean(b.profile_relevant)) - Number(Boolean(a.profile_relevant)));
    const rows = orderedIndices
      .map((ix) => {
        const name = state.lang === "tr" ? ix.name_tr : ix.name_en;
        const cav = state.lang === "tr" ? ix.method_caveat_tr : ix.method_caveat_en;
        const atrCls = ix.atr_bias_severity === "high" ? "atr-high" : ix.atr_bias_severity === "moderate" ? "atr-moderate" : "atr-low";
        const atrTxt = `${fmt(ix.atr_depth_bias_factor, 2)}× (${ix.atr_bias_pct >= 0 ? "+" : ""}${fmt(ix.atr_bias_pct, 0)}%)${ix.atr_warning_active ? " ⚠" : ""}`;
        const relTag = ix.profile_relevant ? ` <span class="kb-badge kb-badge-rel">${escapeHTML(state.lang === "tr" ? "profil" : "profile")}</span>` : "";
        const satTag = ix.saturation_risk || ix.companion?.saturation_risk ? ` <span class="kb-badge kb-badge-artifact">A>1.2</span>` : "";
        const carbTag = ix.carbonate_interference ? ` <span class="kb-badge kb-badge-artifact">CaCO₃ ⚠</span>` : "";
        const carbWarn = ix.carbonate_interference
          ? (state.lang === "tr" ? ix.carbonate_warning_tr || ix.carbonate_warning_en : ix.carbonate_warning_en || ix.carbonate_warning_tr) || ""
          : "";
        const carbNoteHtml = carbWarn ? `<div class="cand-caution">⚠ ${escapeHTML(carbWarn)}</div>` : "";
        const peakPair =
          ix.num_peak_cm1 != null && ix.den_peak_cm1 != null
            ? `<div class="companion-line">@ ${fmt(ix.num_peak_cm1, 0)} / ${fmt(ix.den_peak_cm1, 0)} cm⁻¹</div>`
            : "";
        let compH = "";
        let compA = "";
        if (ix.companion) {
          compH = ix.companion.height_ratio != null ? `<div class="companion-line">${escapeHTML(ix.companion.label)}: ${fmt(ix.companion.height_ratio, 4)}</div>` : "";
          compA = ix.companion.area_ratio != null ? `<div class="companion-line">${escapeHTML(ix.companion.label)}: ${fmt(ix.companion.area_ratio, 4)}</div>` : "";
        }
        const cites = (ix.source_ids || [])
          .map((sid) => sourcesById.get(sid))
          .filter(Boolean)
          .map(_doiPillHTML)
          .join(" ");
        return `<tr class="${ix.profile_relevant ? "" : "row-muted"}"><td class="wrap-cell"><strong>${escapeHTML(ix.code)}</strong>${relTag}<div class="cand-desc">${escapeHTML(name)}</div></td><td class="mono-cell wrap-cell">${escapeHTML(ix.formula_display)}${peakPair}</td><td class="mono-cell">${fmt(ix.height_ratio, 4)}${compH}</td><td class="mono-cell">${fmt(ix.area_ratio, 4)}${compA}</td><td class="mono-cell"><span class="atr-pill ${atrCls}">${escapeHTML(atrTxt)}</span></td><td class="mono-cell wrap-cell">${escapeHTML(_indexStatusLabel(ix.status))}${satTag}${carbTag}</td><td class="caveat-cell">${carbNoteHtml}<div>${escapeHTML(cav)}</div><div class="cand-cites">${cites}</div></td></tr>`;
      })
      .join("");
    idxTable.innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${escapeHTML(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
  }

  // 5. Matched Verified SCIE Sources Drawer
  const refsSummary = $("kb-matched-refs-summary");
  if (refsSummary) {
    refsSummary.textContent = `${t("kb.secMatchedRefs")} (${(kb.matched_sources || []).length})`;
  }
  const refsEl = $("kb-matched-refs");
  if (refsEl) {
    refsEl.innerHTML = (kb.matched_sources || [])
      .map((s) => {
        const scope = state.lang === "tr" ? s.verified_scope_tr : s.verified_scope_en;
        const excl = (s.curator_exclusions || [])
          .map((ex) => `<div class="ref-excl">${escapeHTML(ex)}</div>`)
          .join("");
        const volIss = [s.volume, s.issue ? `(${s.issue})` : "", s.pages ? `:${s.pages}` : ""].join("");
        return `<div class="ref-item"><div>${_doiPillHTML(s)} <strong>${escapeHTML(s.title)}</strong> — <em>${escapeHTML(s.journal)}</em> ${escapeHTML(volIss)} (${s.year}).</div><div class="cand-desc">${escapeHTML(scope)}</div>${excl}</div>`;
      })
      .join("");
  }
}

function renderEncyclopedia() {
  const cat = state.kbCatalog;
  const tableEl = $("kb-enc-table");
  const countEl = $("kb-enc-count");
  if (!cat || !tableEl) return;

  const qRaw = _normSearch(($("kb-enc-search")?.value || "").trim());
  const qNum = qRaw && /^[0-9]+(?:\.[0-9]+)?$/.test(qRaw) ? Number(qRaw) : null;
  const prof = $("kb-enc-profile")?.value || "all";
  const cons = $("kb-enc-constituent")?.value || "all";
  const sourcesById = new Map((cat.sources || []).map((s) => [s.id, s]));

  const items = [];
  for (const b of cat.bands || []) {
    if (prof !== "all" && !b.profiles.includes(prof)) continue;
    if (cons !== "all" && b.constituent !== cons) continue;
    if (qRaw) {
      const wnHit = qNum != null && qNum >= b.wn_min - 15 && qNum <= b.wn_max + 15;
      const hay = _normSearch(
        [
          b.id,
          b.constituent,
          _constituentLabel(b.constituent, "en"),
          _constituentLabel(b.constituent, "tr"),
          b.name_en,
          b.name_tr,
          b.assignment_en,
          b.assignment_tr,
          b.overlap_caution_en,
          b.overlap_caution_tr,
          ...(b.source_ids || []).map((sid) => {
            const s = sourcesById.get(sid);
            return s ? `${s.short_authors} ${s.year} ${s.doi}` : "";
          }),
        ].join(" ")
      );
      if (!wnHit && !hay.includes(qRaw)) continue;
    }
    items.push({ kind: "band", item: b });
  }
  if (prof === "all" && cons === "all") {
    for (const a of cat.artifacts || []) {
      if (qRaw) {
        const wnHit = qNum != null && (a.windows_cm1 || []).some(([lo, hi]) => qNum >= lo && qNum <= hi);
        const hay = _normSearch(
          [
            a.id,
            "artifact",
            _constituentLabel("artifact", "en"),
            _constituentLabel("artifact", "tr"),
            a.name_en,
            a.name_tr,
            a.explanation_en,
            a.explanation_tr,
            a.remediation_en,
            a.remediation_tr,
            ...(a.source_ids || []).map((sid) => {
              const s = sourcesById.get(sid);
              return s ? `${s.short_authors} ${s.year} ${s.doi}` : "";
            }),
          ].join(" ")
        );
        if (!wnHit && !hay.includes(qRaw)) continue;
      }
      items.push({ kind: "artifact", item: a });
    }
  }

  if (countEl) countEl.textContent = String(items.length);
  if (!items.length) {
    tableEl.innerHTML = `<p class="quiet">${escapeHTML(state.lang === "tr" ? "Arama ölçütüne uyan bant bulunmadı." : "No bands matched the current search filter.")}</p>`;
    return;
  }

  const cols =
    state.lang === "tr"
      ? ["ID", "Aralık (cm⁻¹)", "Bileşen", "Atama ve Çakışma Notu", "Doğrulanmış Aktif-SCIE Kaynaklar"]
      : ["ID", "Range (cm⁻¹)", "Constituent", "Assignment & Overlap Caution", "Verified Active-SCIE Sources"];
  const rows = items
    .map(({ kind, item }) => {
      const allSrcs = (item.source_ids || []).map((sid) => sourcesById.get(sid)).filter(Boolean);
      const shownSrcs = allSrcs.slice(0, 8);
      const extraSrcs = Math.max(0, allSrcs.length - shownSrcs.length);
      const cites =
        shownSrcs.map(_doiPillHTML).join(" ") +
        (extraSrcs > 0 ? ` <span class="kb-badge">+${fmtInt(extraSrcs)} SCIE</span>` : "");
      if (kind === "artifact") {
        const name = state.lang === "tr" ? item.name_tr : item.name_en;
        const expl = state.lang === "tr" ? item.explanation_tr : item.explanation_en;
        const wins = (item.windows_cm1 || []).map(([lo, hi]) => `${lo}–${hi}`).join(", ");
        return `<tr><td class="mono-cell"><span class="kb-badge kb-badge-artifact">${escapeHTML(item.id)}</span></td><td class="mono-cell">${escapeHTML(wins)}</td><td class="wrap-cell">${escapeHTML(_constituentLabel("artifact"))}</td><td class="cand-cell"><strong>${escapeHTML(name)}</strong><div class="cand-desc">${escapeHTML(expl)}</div></td><td class="cand-cell"><div class="cand-cites">${cites}</div></td></tr>`;
      }
      const name = state.lang === "tr" ? item.name_tr : item.name_en;
      const assign = state.lang === "tr" ? item.assignment_tr : item.assignment_en;
      const caut = state.lang === "tr" ? item.overlap_caution_tr : item.overlap_caution_en;
      const empHtml = _empiricalStatsHTML(item.empirical_stats);
      return `<tr><td class="mono-cell"><span class="kb-badge">${escapeHTML(item.id)}</span></td><td class="mono-cell">${fmt(item.wn_min, 0)}–${fmt(item.wn_max, 0)} (${fmt(item.wn_center, 0)})</td><td class="wrap-cell">${escapeHTML(_constituentLabel(item.constituent))}</td><td class="cand-cell"><strong>${escapeHTML(name)}</strong><div class="cand-desc">${escapeHTML(assign)}</div>${empHtml}${caut ? `<div class="cand-caution">ⓘ ${escapeHTML(caut)}</div>` : ""}</td><td class="cand-cell"><div class="cand-cites">${cites}</div></td></tr>`;
    })
    .join("");
  tableEl.innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${escapeHTML(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
  renderMisassignmentAudit();
}

function renderMisassignmentAudit() {
  const cat = state.kbCatalog;
  const tableEl = $("kb-audit-table");
  const countEl = $("kb-audit-count");
  const box = $("kb-audit-box");
  if (!tableEl) return;
  const list = cat?.misassignment_audit || [];
  if (box) box.hidden = !list.length;
  if (countEl) countEl.textContent = String(list.length);
  if (!list.length) {
    tableEl.innerHTML = "";
    return;
  }
  const tr = state.lang === "tr";
  const cols = tr
    ? ["ID", "Kaynak (Aktif SCIE)", "Konum / ν̃", "Yayınlanan İddia (Karantina)", "Kategori ve Fiziksel/Kimyasal Düzeltme"]
    : ["ID", "Source (Active SCIE)", "Locator / ν̃", "Published Claim (Quarantined)", "Category & Physical/Chemical Correction"];
  const rows = list
    .map((a) => {
      const corr = tr ? a.correction_tr : a.correction_en;
      const sevCls = a.severity === "high" ? "kb-badge-artifact" : "kb-badge-margin";
      return `<tr><td class="mono-cell"><span class="kb-badge ${sevCls}">${escapeHTML(a.audit_id)}</span></td><td class="wrap-cell"><a class="doi-pill" href="${escapeHTML(_doiURL(a.doi))}" target="_blank" rel="noopener">${escapeHTML(a.journal)} (${a.year})</a></td><td class="mono-cell">${escapeHTML(a.locator)}<br>${fmt(a.reported_wn_cm1, 1)} cm⁻¹</td><td class="cand-cell"><span class="audit-claim">“${escapeHTML(a.verbatim_claim)}”</span></td><td class="cand-cell"><span class="kb-badge">${escapeHTML(a.error_category)}</span><div class="cand-desc">${escapeHTML(corr)}</div></td></tr>`;
    })
    .join("");
  tableEl.innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${escapeHTML(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
}

// ---------------------------------------------------------------------------
// Publication-Quality Interactive FTIR SVG Renderer (Inverted 4000->400 cm-1)
// ---------------------------------------------------------------------------
let chartGeometry = null;

function drawChart() {
  if (!state.result) return;
  resetChartCursor();
  const r = state.result;
  const d = r.data;
  const svg = $("chart");
  if (!svg) return;

  const W = Math.max(400, Math.round(svg.clientWidth || 960));
  const H = Math.max(320, Math.min(430, Math.round(W * 0.45)));
  const L = W < 540 ? 52 : 70;
  const R = 24;
  const T = 36;
  const B = 52;
  const ticksX = W < 540 ? 5 : 8;
  svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
  svg.setAttribute("font-family", "Arial, Helvetica, sans-serif");

  const [fullXMin, fullXMax] = extent(d.wavenumber_cm1);
  const xLo = state.zoom ? Math.max(fullXMin, state.zoom[0]) : fullXMin;
  const xHi = state.zoom ? Math.min(fullXMax, state.zoom[1]) : fullXMax;
  const invertX = Boolean($("invert-x")?.checked ?? true);

  // Classic FTIR convention: high wavenumber on LEFT (4000 -> 400 cm-1) when invertX is true
  const sx = (wn) => {
    const frac = (wn - xLo) / (xHi - xLo || 1);
    return invertX ? W - R - frac * (W - L - R) : L + frac * (W - L - R);
  };

  // Determine indices inside visible zoom span
  const visIdx = [];
  for (let i = 0; i < d.wavenumber_cm1.length; i++) {
    const x = d.wavenumber_cm1[i];
    if (x >= xLo && x <= xHi) visIdx.push(i);
  }

  let primaryArr, secondaryArr, baselineArr, yAxisLabel, primaryColor;
  const isSpectrum = state.viewMode === "spectrum";
  if (state.viewMode === "deriv1") {
    primaryArr = d.first_derivative;
    secondaryArr = null;
    baselineArr = null;
    const u1 = (r.method.derivative_1st_unit || "").replace("cm-1", "cm⁻¹");
    yAxisLabel = `dY/dν̃ (${u1})`;
    primaryColor = "#b2582e";
  } else if (state.viewMode === "deriv2") {
    primaryArr = d.second_derivative;
    secondaryArr = null;
    baselineArr = null;
    const u2 = (r.method.derivative_2nd_unit || "").replace("cm-2", "cm⁻²");
    yAxisLabel = `d²Y/dν̃² (${u2})`;
    primaryColor = "#6d3fa0";
  } else {
    const activeSeries = r.method.window > 1 ? d.smoothed_y : d.corrected_y;
    primaryArr = activeSeries;
    secondaryArr = $("show-raw")?.checked && (r.method.baseline_method !== "none" || r.method.window > 1) ? d.working_y : null;
    baselineArr = $("show-baseline")?.checked && r.method.baseline_method !== "none" ? d.baseline : null;
    yAxisLabel = scaleLabel(r.method.working_y_mode);
    primaryColor = "#0f6f66";
  }

  const ySamples = [];
  for (const i of visIdx) {
    if (primaryArr[i] != null && Number.isFinite(primaryArr[i])) ySamples.push(primaryArr[i]);
    if (secondaryArr && secondaryArr[i] != null && Number.isFinite(secondaryArr[i])) ySamples.push(secondaryArr[i]);
    if (baselineArr && baselineArr[i] != null && Number.isFinite(baselineArr[i])) ySamples.push(baselineArr[i]);
  }
  let [yMin, yMax] = extent(ySamples);
  if (!Number.isFinite(yMin) || !Number.isFinite(yMax)) {
    yMin = 0;
    yMax = 1;
  }
  const ySpan = yMax - yMin || Math.max(Math.abs(yMax) * 0.2, 1.0);
  const yPadTop = isSpectrum && r.method.working_y_mode === "absorbance" ? ySpan * 0.16 : ySpan * 0.12;
  const yPadBot = isSpectrum && r.method.working_y_mode !== "absorbance" ? ySpan * 0.16 : ySpan * 0.08;
  const yLo = yMin - yPadBot;
  const yHi = yMax + yPadTop;
  const sy = (val) => H - B - ((val - yLo) / (yHi - yLo || 1)) * (H - T - B);

  let html = `<rect x="0" y="0" width="${W}" height="${H}" fill="#ffffff"/>`;
  html += `<rect x="${L}" y="${T}" width="${W - L - R}" height="${H - T - B}" fill="#fcfdfe" stroke="#d1dbe6" stroke-width="1"/>`;

  // Horizontal grid + Y ticks
  const yDigits = ySpan < 0.02 ? 4 : ySpan < 1 ? 3 : ySpan < 20 ? 2 : 1;
  for (let i = 0; i <= 5; i++) {
    const val = yLo + (i * (yHi - yLo)) / 5;
    const py = sy(val);
    html += `<line x1="${L}" y1="${py.toFixed(1)}" x2="${W - R}" y2="${py.toFixed(1)}" stroke="#e7edf3" stroke-width="0.8"/>`;
    html += `<text x="${L - 8}" y="${(py + 3.5).toFixed(1)}" text-anchor="end" fill="#4f6378" font-size="11">${escapeHTML(fmt(val, yDigits))}</text>`;
  }

  // Zero reference line for derivatives or absorbance
  if (yLo < 0 && yHi > 0) {
    const py0 = sy(0);
    html += `<line x1="${L}" y1="${py0.toFixed(1)}" x2="${W - R}" y2="${py0.toFixed(1)}" stroke="#b8c6d5" stroke-width="1" stroke-dasharray="4 3"/>`;
  }

  // Vertical grid + X ticks
  for (let i = 0; i <= ticksX; i++) {
    const wnVal = xLo + (i * (xHi - xLo)) / ticksX;
    const px = sx(wnVal);
    html += `<line x1="${px.toFixed(1)}" y1="${T}" x2="${px.toFixed(1)}" y2="${H - B}" stroke="#eef2f6" stroke-width="0.8"/>`;
    html += `<text x="${px.toFixed(1)}" y="${H - B + 18}" text-anchor="middle" fill="#4f6378" font-size="11">${escapeHTML(fmt(wnVal, 0))}</text>`;
  }

  // Highlight active band integration window if present
  if (isSpectrum && r.band_integration) {
    const bLo = Math.max(xLo, r.band_integration.low_cm1);
    const bHi = Math.min(xHi, r.band_integration.high_cm1);
    if (bLo < bHi) {
      const rx1 = Math.min(sx(bLo), sx(bHi));
      const rx2 = Math.max(sx(bLo), sx(bHi));
      html += `<rect x="${rx1.toFixed(1)}" y="${T}" width="${(rx2 - rx1).toFixed(1)}" height="${H - T - B}" fill="#0f6f66" opacity="0.10"/>`;
    }
  }

  // Build SVG path helper (preserves measurement order, breaks cleanly on nulls / out-of-zoom)
  const buildPath = (arr) => {
    let pen = false;
    const segs = [];
    for (let i = 0; i < d.wavenumber_cm1.length; i++) {
      const x = d.wavenumber_cm1[i];
      const v = arr[i];
      if (v == null || !Number.isFinite(v) || x < xLo || x > xHi) {
        pen = false;
        continue;
      }
      segs.push((pen ? "L" : "M") + sx(x).toFixed(2) + "," + sy(v).toFixed(2));
      pen = true;
    }
    return segs.join(" ");
  };

  if (secondaryArr) {
    html += `<path d="${buildPath(secondaryArr)}" stroke="#94a3b8" stroke-width="1.3" stroke-dasharray="3 2" fill="none" stroke-linejoin="round"/>`;
  }
  if (baselineArr) {
    html += `<path d="${buildPath(baselineArr)}" stroke="#c25e28" stroke-width="1.5" stroke-dasharray="6 4" fill="none" stroke-linejoin="round"/>`;
  }
  html += `<path d="${buildPath(primaryArr)}" stroke="${primaryColor}" stroke-width="2.1" fill="none" stroke-linejoin="round"/>`;

  // Peak markers & smart non-overlapping wavenumber callouts
  if (isSpectrum && $("show-peaks")?.checked && r.peaks.length) {
    const peaksUp = r.method.working_y_mode === "absorbance";
    // Place labels in order of highest prominence first to avoid overlap
    const visiblePeaks = r.peaks
      .filter((p) => p.wavenumber_cm1 >= xLo && p.wavenumber_cm1 <= xHi && p.intensity != null)
      .slice()
      .sort((a, b) => b.prominence - a.prominence);
    const occupiedX = [];
    for (const p of visiblePeaks) {
      const px = sx(p.wavenumber_cm1);
      const py = sy(p.intensity);
      const selected = state.selectedPeakIndex === p.index;
      const color = selected ? "#b2582e" : "#155e9b";
      html += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="${selected ? 5 : 3.2}" fill="${selected ? "#fff" : color}" stroke="${color}" stroke-width="${selected ? 2.2 : 1.2}"/>`;
      const canLabel = selected || !occupiedX.some((ox) => Math.abs(ox - px) < 42);
      if (canLabel) {
        occupiedX.push(px);
        const ly = peaksUp ? Math.max(T + 14, py - 14) : Math.min(H - B - 8, py + 20);
        const lineEnd = peaksUp ? ly + 4 : ly - 10;
        html += `<line x1="${px.toFixed(1)}" y1="${py.toFixed(1)}" x2="${px.toFixed(1)}" y2="${lineEnd.toFixed(1)}" stroke="${color}" stroke-width="0.9" stroke-dasharray="2 2"/>`;
        html += `<text x="${px.toFixed(1)}" y="${ly.toFixed(1)}" text-anchor="middle" fill="${color}" stroke="#ffffff" stroke-width="3.5" paint-order="stroke" font-size="${selected ? 11 : 10}" font-weight="${selected ? 700 : 600}">${escapeHTML(Math.round(p.wavenumber_cm1))}</text>`;
      }
    }
  }

  // Axis Titles & Metadata Caption (embedded cleanly inside exported SVG!)
  html += `<text x="${L}" y="19" fill="${primaryColor}" font-size="12" font-weight="600">${escapeHTML(yAxisLabel)}</text>`;
  const captionRight =
    W < 560
      ? `${r.method.baseline_method} · win=${r.method.window}`
      : `${r.series.label} · ${r.method.baseline_method} · win=${r.method.window}`.slice(0, 72);
  html += `<text x="${W - R}" y="19" text-anchor="end" fill="#5b6f84" font-size="10">${escapeHTML(captionRight)}</text>`;
  html += `<text x="${(L + W - R) / 2}" y="${H - 12}" text-anchor="middle" fill="#2c3e52" font-size="12" font-weight="600">${escapeHTML(t("chart.xAxis"))}${invertX ? " (4000 → 400)" : " (400 → 4000)"}</text>`;

  // Hover crosshair + SVG-native callout (zero inline style attributes -> strict CSP safe!)
  html += `<line id="hover-line" x1="0" x2="0" y1="${T}" y2="${H - B}" stroke="#5b7086" stroke-dasharray="4 3" visibility="hidden"/>`;
  html += `<g id="hover-callout" visibility="hidden"><rect id="callout-bg" x="0" y="0" width="196" height="58" rx="3" fill="#1c2e44" opacity="0.94"/><text id="callout-t1" x="8" y="16" fill="#7ce2d4" font-size="11" font-weight="700"></text><text id="callout-t2" x="8" y="33" fill="#eef4fa" font-size="10"></text><text id="callout-t3" x="8" y="48" fill="#cbd8e6" font-size="10"></text></g>`;
  html += `<rect id="chart-hit" x="${L}" y="${T}" width="${W - L - R}" height="${H - T - B}" fill="transparent"/>`;

  svg.innerHTML = html;
  chartGeometry = { L, R, T, B, W, H, xLo, xHi, invertX, sx };
}

$("chart")?.addEventListener("pointermove", (event) => {
  if (!chartGeometry || !state.result) return;
  const g = chartGeometry;
  const rect = $("chart").getBoundingClientRect();
  const px = ((event.clientX - rect.left) * g.W) / (rect.width || 1);
  if (px < g.L || px > g.W - g.R) {
    resetChartCursor();
    return;
  }
  const frac = g.invertX
    ? (g.W - g.R - px) / (g.W - g.L - g.R)
    : (px - g.L) / (g.W - g.L - g.R);
  const targetWn = g.xLo + frac * (g.xHi - g.xLo);
  const d = state.result.data;
  let best = 0;
  let bestDist = Infinity;
  for (let i = 0; i < d.wavenumber_cm1.length; i++) {
    const dist = Math.abs(d.wavenumber_cm1[i] - targetWn);
    if (dist < bestDist) {
      bestDist = dist;
      best = i;
    }
  }
  const wn = d.wavenumber_cm1[best];
  const cx = g.sx(wn);
  const line = $("hover-line");
  line?.setAttribute("x1", cx.toFixed(1));
  line?.setAttribute("x2", cx.toFixed(1));
  line?.setAttribute("visibility", "visible");

  const activeVal = state.result.method.window > 1 ? d.smoothed_y[best] : d.corrected_y[best];
  const baseVal = d.baseline[best];
  const d1Val = d.first_derivative[best];
  const d2Val = d.second_derivative[best];

  const callout = $("hover-callout");
  if (callout) {
    const boxX = cx + 210 < g.W - g.R ? cx + 10 : Math.max(g.L + 4, cx - 206);
    callout.setAttribute("transform", `translate(${boxX.toFixed(1)}, ${(g.T + 8).toFixed(1)})`);
    callout.setAttribute("visibility", "visible");
    $("callout-t1").textContent = `ν̃ = ${fmt(wn, 2)} cm⁻¹ (#${best + 1})`;
    $("callout-t2").textContent = `Active: ${fmt(activeVal, 5)} · Base: ${fmt(baseVal, 4)}`;
    $("callout-t3").textContent = `d1: ${fmt(d1Val, 5)} · d2: ${fmt(d2Val, 5)}`;
  }

  const readout = $("cursor-readout");
  if (readout) {
    readout.textContent = `#${best + 1} · ν̃ ${fmt(wn, 2)} cm⁻¹ · Raw ${fmt(d.original_y[best], 5)} · Active ${fmt(activeVal, 5)} · Base ${fmt(baseVal, 5)} · dY/dν̃ ${fmt(d1Val, 5)} · d²Y/dν̃² ${fmt(d2Val, 5)}`;
  }
});
$("chart")?.addEventListener("pointerleave", resetChartCursor);

// ---------------------------------------------------------------------------
// Tabs & Controls
// ---------------------------------------------------------------------------
function setTab(name) {
  const valid = ["peaks", "kb", "summary", "quality", "method", "data"];
  if (!valid.includes(name)) return;
  state.tab = name;
  document.querySelectorAll("[data-tab]").forEach((btn) => {
    const sel = btn.dataset.tab === name;
    btn.setAttribute("aria-selected", String(sel));
    btn.tabIndex = sel ? 0 : -1;
  });
  document.querySelectorAll(".tab-panel").forEach((panel) => {
    panel.hidden = panel.id !== "panel-" + name;
  });
}

document.querySelectorAll("[data-tab]").forEach((btn) => {
  btn.addEventListener("click", () => setTab(btn.dataset.tab));
  btn.addEventListener("keydown", (e) => {
    const names = ["peaks", "kb", "summary", "quality", "method", "data"];
    let i = names.indexOf(state.tab);
    if (e.key === "ArrowRight" || e.key === "ArrowLeft") {
      e.preventDefault();
      i = (i + (e.key === "ArrowRight" ? 1 : names.length - 1)) % names.length;
      setTab(names[i]);
      $("tab-" + names[i])?.focus();
    }
  });
});

document.querySelectorAll("[data-view]").forEach((btn) => {
  btn.addEventListener("click", () => {
    state.viewMode = btn.dataset.view;
    updateViewButtons();
    if (state.result) render();
  });
});

$("lang-tr")?.addEventListener("click", () => applyLanguage("tr"));
$("lang-en")?.addEventListener("click", () => applyLanguage("en"));

$("series-select")?.addEventListener("change", () => {
  selectSeries(Number($("series-select").value));
  runAnalysis();
});

$("ctrl-baseline")?.addEventListener("change", () => {
  syncControlVisibility();
  runAnalysis();
});
$("ctrl-target-y")?.addEventListener("change", () => runAnalysis());
$("ctrl-window")?.addEventListener("change", () => {
  syncControlVisibility();
  runAnalysis();
});
$("ctrl-poly-order")?.addEventListener("change", () => runAnalysis());
$("ctrl-kb-enabled")?.addEventListener("change", () => {
  syncControlVisibility();
  runAnalysis();
});
$("ctrl-kb-profile")?.addEventListener("change", () => runAnalysis());
$("ctrl-sampling-mode")?.addEventListener("change", () => runAnalysis());
$("ctrl-kb-d2")?.addEventListener("change", () => runAnalysis());
$("apply-params")?.addEventListener("click", () => runAnalysis());
$("reset-params")?.addEventListener("click", () => {
  resetControlsToDefaults();
  runAnalysis();
});

$("kb-enc-search")?.addEventListener("input", () => renderEncyclopedia());
$("kb-enc-profile")?.addEventListener("change", () => renderEncyclopedia());
$("kb-enc-constituent")?.addEventListener("change", () => renderEncyclopedia());

$("kb-bibtex-export")?.addEventListener("click", async () => {
  const sids = state.result?.biomass_kb?.matched_source_ids;
  if (!sids || !sids.length) return;
  try {
    const resp = await post("/api/kb/bibtex", { source_ids: sids });
    download(resp.bibtex, safeName() + "_scie_biomass_refs.bib", "application/x-bibtex;charset=utf-8");
    status(t("kb.bibtexSaved"));
  } catch (error) {
    status(error.message, true);
  }
});

$("kb-bibtex-all")?.addEventListener("click", async () => {
  try {
    const resp = await post("/api/kb/bibtex", { all: true });
    download(resp.bibtex, "EZFTIR_SCIE_Biomass_Catalog.bib", "application/x-bibtex;charset=utf-8");
    status(t("kb.bibtexAllSaved"));
  } catch (error) {
    status(error.message, true);
  }
});

$("kb-band-summary-csv")?.addEventListener("click", () => {
  const bands = state.kbCatalog?.bands || [];
  if (!bands.length) return;
  const header = [
    "band_id",
    "wn_center_cm1",
    "wn_min_cm1",
    "wn_max_cm1",
    "constituent",
    "name_en",
    "name_tr",
    "n_papers_total",
    "n_papers_empirical",
    "n_observations",
    "median_cm1",
    "q25_cm1",
    "q75_cm1",
    "atr_n",
    "atr_median_cm1",
    "kbr_n",
    "kbr_median_cm1",
    "atr_minus_kbr_cm1",
  ];
  const lines = [header.join(",")];
  for (const b of bands) {
    const es = b.empirical_stats || {};
    lines.push(
      [
        b.id,
        b.wn_center,
        b.wn_min,
        b.wn_max,
        b.constituent,
        b.name_en,
        b.name_tr,
        es.n_papers_total ?? (b.source_ids || []).length,
        es.n_papers_empirical ?? 0,
        es.n_observations ?? 0,
        es.median_cm1 ?? "",
        es.q25_cm1 ?? "",
        es.q75_cm1 ?? "",
        es.atr_n ?? 0,
        es.atr_median_cm1 ?? "",
        es.kbr_n ?? 0,
        es.kbr_median_cm1 ?? "",
        es.atr_minus_kbr_cm1 ?? "",
      ]
        .map(csvCell)
        .join(",")
    );
  }
  download(lines.join("\n") + "\n", "EZFTIR_SCIE_Biomass_103_Band_Summary.csv", "text/csv;charset=utf-8");
});

$("kb-audit-csv-btn")?.addEventListener("click", () => {
  const rows = state.kbCatalog?.misassignment_audit || [];
  if (!rows.length) return;
  const header = [
    "audit_id",
    "source_id",
    "doi",
    "journal",
    "year",
    "locator",
    "reported_wn_cm1",
    "error_category",
    "severity",
    "verbatim_claim",
    "correction_en",
    "correction_tr",
  ];
  const lines = [header.join(",")];
  for (const m of rows) {
    lines.push(
      [
        m.audit_id,
        m.source_id,
        m.doi,
        m.journal,
        m.year,
        m.locator,
        m.reported_wn_cm1,
        m.error_category,
        m.severity,
        m.verbatim_claim,
        m.correction_en,
        m.correction_tr,
      ]
        .map(csvCell)
        .join(",")
    );
  }
  download(lines.join("\n") + "\n", "EZFTIR_SCIE_Misassignment_Audit.csv", "text/csv;charset=utf-8");
});

for (const id of ["show-raw", "show-baseline", "show-peaks", "invert-x"]) {
  $(id)?.addEventListener("change", () => drawChart());
}
window.addEventListener("resize", () => drawChart());

$("zoom-apply")?.addEventListener("click", () => {
  const lo = Number($("zoom-low").value);
  const hi = Number($("zoom-high").value);
  if (!Number.isFinite(lo) || !Number.isFinite(hi) || lo >= hi) {
    status(
      state.lang === "tr"
        ? "Yakınlaştırma için artan iki geçerli dalga sayısı girin (ör. 400 ve 1800)."
        : "Enter two increasing finite wavenumbers for zoom (e.g. 400 and 1800).",
      true
    );
    return;
  }
  state.zoom = [lo, hi];
  status("");
  drawChart();
});
$("zoom-reset")?.addEventListener("click", () => {
  state.zoom = null;
  $("zoom-low").value = "";
  $("zoom-high").value = "";
  status("");
  drawChart();
});

$("band-form")?.addEventListener("submit", async (event) => {
  event.preventDefault();
  const lo = Number($("band-low").value);
  const hi = Number($("band-high").value);
  if (!Number.isFinite(lo) || !Number.isFinite(hi) || lo === hi) {
    status(
      state.lang === "tr"
        ? "Bant integrasyonu için farklı iki sayısal dalga sayısı girin."
        : "Enter two distinct finite wavenumbers for band integration.",
      true
    );
    return;
  }
  state.bandWindow = [Math.min(lo, hi), Math.max(lo, hi)];
  await runAnalysis();
});

$("band-clear")?.addEventListener("click", async () => {
  state.bandWindow = null;
  $("band-low").value = "";
  $("band-high").value = "";
  $("band-result").textContent = "";
  await runAnalysis();
});

// ---------------------------------------------------------------------------
// File Import, Mapping & Live /api/map/describe Pre-Inspection
// ---------------------------------------------------------------------------
async function importFile(file) {
  if (!file) return;
  const request = ++state.request;
  busy(true);
  status(t("status.readingFile"));
  try {
    const delim = $("import-delimiter")?.value || "auto";
    const result = await api(
      `/api/import?name=${encodeURIComponent(file.name)}&delimiter=${encodeURIComponent(delim)}`,
      {
        method: "POST",
        body: file,
        headers: { "Content-Type": "application/octet-stream" },
      }
    );
    if (request !== state.request) return;
    if (result.kind === "source") {
      setSource(result.source);
      await runAnalysis(request);
    } else {
      state.mapping = result;
      state.result = null;
      chartGeometry = null;
      renderSeriesBrowser();
      updateRunIdentity();
      resetChartCursor();
      $("analysis-surface").hidden = true;
      $("mapping-panel").hidden = false;
      $("mapping-file").textContent = result.filename;
      $("map-sheet").replaceChildren(
        ...result.sheets.map((sh) => {
          const opt = document.createElement("option");
          opt.value = sh.name;
          opt.textContent = sh.name;
          return opt;
        })
      );
      mappingPreview();
      status(t("status.fileLoaded"));
    }
  } catch (error) {
    if (request === state.request) status(error.message, true);
  } finally {
    if (request === state.request) {
      busy(false);
      const fi = $("file-input");
      if (fi) fi.value = "";
    }
  }
}

function mappingPreview() {
  // Always clear units and experimental metadata for every new file or sheet (no silent inheritance!)
  const defaults = {
    "map-x-col": "A",
    "map-y-col": "B",
    "map-x-unit": "",
    "map-y-mode": "",
    "map-sample": "",
    "map-mode": "",
    "map-resolution": "",
    "map-scans": "",
  };
  for (const [id, val] of Object.entries(defaults)) {
    const el = $(id);
    if (el) el.value = val;
  }
  const descBox = $("map-describe-box");
  if (descBox) {
    descBox.hidden = true;
    descBox.textContent = "";
  }
  const sheet = state.mapping?.sheets?.find((s) => s.name === $("map-sheet").value);
  if (!sheet) return;
  $("map-start").value = "2";
  $("map-end").value = String(sheet.rows);
  const letters = (sheet.preview[0]?.slice(1) || []).map((_, i) => String.fromCharCode(65 + i));
  $("workbook-preview").innerHTML =
    "<table><thead><tr><th>Row</th>" +
    letters.map((c) => `<th>${c}</th>`).join("") +
    "</tr></thead><tbody>" +
    sheet.preview
      .map((row) => "<tr>" + row.map((v) => `<td>${escapeHTML(v)}</td>`).join("") + "</tr>")
      .join("") +
    "</tbody></table>";
}

function mappingChanged() {
  if (!state.mapping) return;
  ++state.request;
  busy(false);
  status(t("status.mappingChanged"));
}

$("map-sheet")?.addEventListener("change", () => {
  mappingChanged();
  mappingPreview();
});
for (const id of [
  "map-start",
  "map-end",
  "map-x-col",
  "map-y-col",
  "map-x-unit",
  "map-y-mode",
  "map-sample",
  "map-mode",
  "map-resolution",
  "map-scans",
]) {
  $(id)?.addEventListener("input", mappingChanged);
  $(id)?.addEventListener("change", mappingChanged);
}

$("map-describe-btn")?.addEventListener("click", async () => {
  if (!state.mapping) return;
  const request = ++state.request;
  busy(true);
  try {
    const summary = await post("/api/map/describe", {
      workbook_id: state.mapping.workbook_id,
      mapping: {
        sheet: $("map-sheet").value,
        start_row: Number($("map-start").value),
        end_row: Number($("map-end").value),
        wavenumber_column: $("map-x-col").value.trim().toUpperCase(),
        intensity_column: $("map-y-col").value.trim().toUpperCase(),
      },
    });
    if (request !== state.request) return;
    const box = $("map-describe-box");
    box.hidden = false;
    const umInfo = summary.x_as_um_to_cm1_range
      ? ` | If µm → ${fmt(summary.x_as_um_to_cm1_range[0], 1)}–${fmt(summary.x_as_um_to_cm1_range[1], 1)} cm⁻¹`
      : "";
    box.textContent =
      `Rows ${summary.row_range[0]}–${summary.row_range[1]} (${fmtInt(summary.point_count)} pts) · ` +
      `X: ${fmt(summary.x_first, 2)} → ${fmt(summary.x_last, 2)} [${fmt(summary.x_min, 2)}..${fmt(summary.x_max, 2)}] (${summary.x_order})${umInfo} · ` +
      `Y: ${fmt(summary.y_min, 4)}..${fmt(summary.y_max, 4)} (non-positive Y: ${summary.nonpositive_y_count})`;
    status("");
  } catch (error) {
    if (request === state.request) status(error.message, true);
  } finally {
    if (request === state.request) busy(false);
  }
});

$("mapping-form")?.addEventListener("submit", async (event) => {
  event.preventDefault();
  const request = ++state.request;
  busy(true);
  try {
    const xUnit = $("map-x-unit").value;
    const yMode = $("map-y-mode").value;
    if (!xUnit || !yMode) {
      throw Error(
        state.lang === "tr"
          ? "X ekseni birimi ve Y ekseni ölçeği zorunludur; sessiz varsayılan uygulanmaz."
          : "X-axis unit and Y-axis scale are required; no silent defaults are assumed."
      );
    }
    const conditions = {};
    const sample = $("map-sample").value.trim();
    const mode = $("map-mode").value.trim();
    if (sample) conditions.sample_type = sample;
    if (mode) conditions.sampling_mode = mode;
    const resRaw = $("map-resolution").value.trim();
    if (resRaw) {
      const rv = Number(resRaw);
      if (!Number.isFinite(rv) || rv <= 0) throw Error("Resolution must be a positive finite number.");
      conditions.resolution_cm1 = rv;
    }
    const scansRaw = $("map-scans").value.trim();
    if (scansRaw) {
      const sv = Number(scansRaw);
      if (!Number.isInteger(sv) || sv < 1) throw Error("Scans must be a positive integer.");
      conditions.scans = sv;
    }

    const mapped = await post("/api/map", {
      workbook_id: state.mapping.workbook_id,
      mapping: {
        sheet: $("map-sheet").value,
        start_row: Number($("map-start").value),
        end_row: Number($("map-end").value),
        wavenumber_column: $("map-x-col").value.trim().toUpperCase(),
        intensity_column: $("map-y-col").value.trim().toUpperCase(),
        x_unit: xUnit,
        y_mode: yMode,
        conditions,
      },
    });
    if (request !== state.request) return;
    setSource(mapped);
    await runAnalysis(request);
  } catch (error) {
    if (request === state.request) status(error.message, true);
  } finally {
    if (request === state.request) busy(false);
  }
});

$("file-input")?.addEventListener("change", (e) => importFile(e.target.files[0]));
$("drop-zone")?.addEventListener("dragover", (e) => {
  e.preventDefault();
  $("drop-zone").classList.add("dragging");
});
$("drop-zone")?.addEventListener("dragleave", () => $("drop-zone").classList.remove("dragging"));
$("drop-zone")?.addEventListener("drop", (e) => {
  e.preventDefault();
  $("drop-zone").classList.remove("dragging");
  importFile(e.dataTransfer.files[0]);
});

// ---------------------------------------------------------------------------
// Project Save / Open & Exports (JSON, CSV, Peaks CSV, SVG, HTML Report)
// ---------------------------------------------------------------------------
$("project-save")?.addEventListener("click", async () => {
  if (!state.series) return;
  try {
    const project = await post("/api/project/export", {
      series_list: [state.series],
      settings: currentSettings(),
    });
    download(JSON.stringify(project, null, 2), safeName() + "_EZFTIR_project.json", "application/json");
    status(t("status.projectSaved"));
  } catch (error) {
    status(error.message, true);
  }
});

$("project-input")?.addEventListener("change", async (event) => {
  const file = event.target.files?.[0];
  if (!file) return;
  const request = ++state.request;
  busy(true);
  try {
    const text = await file.text();
    const parsed = JSON.parse(text);
    const validated = await post("/api/project/validate", { project: parsed });
    if (request !== state.request) return;
    const restoredSource = {
      id: "project",
      label: validated.series_list[0].source_label || file.name,
      series: validated.series_list,
    };
    setSource(restoredSource, true);
    applySettingsToControls(validated.settings);
    if ($("zoom-low")) $("zoom-low").value = validated.settings.zoom ? String(validated.settings.zoom[0]) : "";
    if ($("zoom-high")) $("zoom-high").value = validated.settings.zoom ? String(validated.settings.zoom[1]) : "";
    if ($("band-low")) $("band-low").value = validated.settings.band_window ? String(validated.settings.band_window[0]) : "";
    if ($("band-high")) $("band-high").value = validated.settings.band_window ? String(validated.settings.band_window[1]) : "";
    if (!validated.settings.band_window && $("band-result")) $("band-result").textContent = "";
    await runAnalysis(request);
    if (request === state.request) status(t("status.projectOpened"));
  } catch (error) {
    if (request === state.request) status(error.message, true);
  } finally {
    if (request === state.request) {
      busy(false);
      event.target.value = "";
    }
  }
});

$("json-export")?.addEventListener("click", () => {
  if (!state.result) return;
  download(JSON.stringify(state.result, null, 2), safeName() + "_ftir_analysis.json", "application/json");
});

function chartSVG() {
  const clone = $("chart").cloneNode(true);
  clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
  clone.querySelector("#hover-line")?.remove();
  clone.querySelector("#hover-callout")?.remove();
  clone.querySelector("#chart-hit")?.remove();
  return new XMLSerializer().serializeToString(clone);
}

$("svg-export")?.addEventListener("click", () => {
  if (!state.result) return;
  download(chartSVG(), `${safeName()}_${state.viewMode}.svg`, "image/svg+xml");
});

$("csv-export")?.addEventListener("click", () => {
  if (!state.result) return;
  const r = state.result;
  const d = r.data;
  const lines = [
    "point,wavenumber_cm1,original_x,original_y,working_y,baseline,corrected_y,smoothed_y,first_derivative,second_derivative,working_y_mode",
  ];
  for (let i = 0; i < d.wavenumber_cm1.length; i++) {
    lines.push(
      [
        i + 1,
        d.wavenumber_cm1[i],
        d.original_x[i],
        d.original_y[i],
        d.working_y[i],
        d.baseline[i],
        d.corrected_y[i],
        d.smoothed_y[i],
        d.first_derivative[i],
        d.second_derivative[i],
        r.method.working_y_mode,
      ]
        .map(csvCell)
        .join(",")
    );
  }
  download(lines.join("\n") + "\n", safeName() + "_ftir_points.csv", "text/csv;charset=utf-8");
});

$("peaks-csv-export")?.addEventListener("click", () => {
  if (!state.result) return;
  const r = state.result;
  const matchMap = _peakMatchMap(r);
  const lines = [
    "peak_number,wavenumber_cm1,parabolic_vertex_cm1,intensity,raw_intensity,baseline_value,prominence,fwhm_cm1,base_low_cm1,base_high_cm1,area_above_chord,area_above_zero,second_derivative,kb_top_band_id,kb_top_candidate,kb_artifact_flags,kb_top_dois",
  ];
  for (const p of r.peaks) {
    const fm = matchMap.get(p.peak_number);
    const top = fm?.candidates?.[0] || null;
    const topName = top ? (state.lang === "tr" ? top.name_tr : top.name_en) : "";
    const flags = fm?.artifact_flags?.length ? fm.artifact_flags.join("; ") : "";
    const dois = top?.citations?.length ? top.citations.map((c) => c.doi).join("; ") : "";
    lines.push(
      [
        p.peak_number,
        p.wavenumber_cm1,
        p.parabolic_vertex_cm1,
        p.intensity,
        p.raw_intensity,
        p.baseline_value,
        p.prominence,
        p.fwhm_cm1,
        p.base_low_cm1,
        p.base_high_cm1,
        p.area_above_chord,
        p.area_above_zero,
        p.second_derivative,
        top ? top.band_id : "",
        topName,
        flags,
        dois,
      ]
        .map(csvCell)
        .join(",")
    );
  }
  download(lines.join("\n") + "\n", safeName() + "_ftir_peaks.csv", "text/csv;charset=utf-8");
});

$("report-export")?.addEventListener("click", () => {
  if (!state.result) return;
  const r = state.result;
  const s = state.series;
  const kb = r.biomass_kb;
  const peakRows = r.peaks
    .map(
      (p) =>
        `<tr><td>${p.peak_number}</td><td>${fmt(p.wavenumber_cm1, 2)}</td><td>${fmt(p.intensity, 5)}</td><td>${fmt(p.prominence, 5)}</td><td>${fmt(p.fwhm_cm1, 2)}</td><td>${fmt(p.base_low_cm1, 1)}–${fmt(p.base_high_cm1, 1)}</td><td>${fmt(p.area_above_chord, 4)}</td></tr>`
    )
    .join("");

  let kbSection = "";
  if (kb?.enabled) {
    const artHTML = kb.artifact_alerts?.length
      ? `<ul>${kb.artifact_alerts.map((a) => `<li><strong>${escapeHTML(a.id)}</strong> — ${escapeHTML(state.lang === "tr" ? a.name_tr : a.name_en)}: ${escapeHTML(state.lang === "tr" ? a.explanation_tr : a.explanation_en)}</li>`).join("")}</ul>`
      : `<p class="meta">${escapeHTML(t("kb.noArtifacts"))}</p>`;
    const corrHTML = `<ul>${(kb.corroborations || [])
      .filter((c) => c.status !== "not_observed")
      .map((c) => `<li><strong>${escapeHTML(state.lang === "tr" ? c.name_tr : c.name_en)}</strong> (${escapeHTML(c.status)} ${c.matched_count}/${c.total_bands}): ${escapeHTML(state.lang === "tr" ? c.message_tr : c.message_en)}</li>`)
      .join("") || `<li>—</li>`}</ul>`;
    const matchRows = (kb.feature_matches || [])
      .map((fm) => {
        const candTxt = fm.quarantined_artifact
          ? `QUARANTINED (${fm.artifact_flags.join(", ")})`
          : (fm.candidates || [])
              .map((c) => `[${c.band_id}] ${state.lang === "tr" ? c.name_tr : c.name_en} (${c.wn_min}–${c.wn_max}; ${c.citations.map((x) => x.short).join(", ")})`)
              .join(" | ") || "—";
        return `<tr><td>${escapeHTML(fm.feature_id)} (${escapeHTML(fm.feature_type)})</td><td>${fmt(fm.wavenumber_cm1, 2)}</td><td>${escapeHTML(candTxt)}</td></tr>`;
      })
      .join("");
    const idxRows = (kb.indices || [])
      .slice()
      .sort((a, b) => Number(Boolean(b.profile_relevant)) - Number(Boolean(a.profile_relevant)))
      .map((ix) => {
        const compH = ix.companion?.height_ratio != null ? `<br><small>${escapeHTML(ix.companion.label)}: ${fmt(ix.companion.height_ratio, 4)}</small>` : "";
        const compA = ix.companion?.area_ratio != null ? `<br><small>${escapeHTML(ix.companion.label)}: ${fmt(ix.companion.area_ratio, 4)}</small>` : "";
        const flags = [
          ix.profile_relevant ? "profile" : "",
          ix.saturation_risk || ix.companion?.saturation_risk ? "A>1.2" : "",
          ix.carbonate_interference ? "CaCO₃ ⚠" : "",
          ix.atr_warning_active ? "ATR ⚠" : "",
        ].filter(Boolean).join(" · ");
        return `<tr><td>${escapeHTML(ix.code)}${flags ? `<br><small>${escapeHTML(flags)}</small>` : ""}</td><td>${escapeHTML(ix.formula_display)}</td><td>${fmt(ix.height_ratio, 4)}${compH}</td><td>${fmt(ix.area_ratio, 4)}${compA}</td><td>${fmt(ix.atr_depth_bias_factor, 2)}× (${ix.atr_bias_pct >= 0 ? "+" : ""}${fmt(ix.atr_bias_pct, 0)}%)</td><td>${escapeHTML(_indexStatusLabel(ix.status))}</td></tr>`;
      })
      .join("");
    const refItems = (kb.matched_sources || [])
      .map((src) => {
        const volIss = [src.volume, src.issue ? `(${src.issue})` : "", src.pages ? `:${src.pages}` : ""].join("");
        return `<li>[${escapeHTML(src.cite_key)} · ${escapeHTML(src.verification_tier)}] ${escapeHTML(src.authors.join("; "))} (${src.year}). ${escapeHTML(src.title)}. <em>${escapeHTML(src.journal)}</em> ${escapeHTML(volIss)}. DOI: <a href="${escapeHTML(_doiURL(src.doi))}">${escapeHTML(src.doi)}</a></li>`;
      })
      .join("");
    kbSection =
      `<h2>${escapeHTML(t("kb.heading"))} (${escapeHTML(kb.kb_id)} v${escapeHTML(kb.kb_version)})</h2>` +
      `<p class="meta">Profile: ${escapeHTML(state.lang === "tr" ? kb.profile.name_tr : kb.profile.name_en)} · Sampling: ${escapeHTML(kb.sampling_mode_hint)} · Tol: ±${escapeHTML(kb.tolerance_cm1)} cm⁻¹ · KB SHA-256: ${escapeHTML(kb.kb_sha256)}</p>` +
      `<p class="meta">${escapeHTML(state.lang === "tr" ? kb.scope_boundary.tr : kb.scope_boundary.en)}</p>` +
      `<h3>${escapeHTML(t("kb.secArtifacts"))}</h3>${artHTML}` +
      `<h3>${escapeHTML(t("kb.secCorroborations"))}</h3>${corrHTML}` +
      `<h3>${escapeHTML(t("kb.secMatches"))}</h3><table><thead><tr><th>Feature</th><th>ν̃ (cm⁻¹)</th><th>SCIE Literature Candidates</th></tr></thead><tbody>${matchRows || '<tr><td colspan="3">—</td></tr>'}</tbody></table>` +
      `<h3>${escapeHTML(t("kb.secIndices"))}</h3>` +
      (kb.carbonate_guard?.active ? `<p class="meta">⚠ ${escapeHTML(state.lang === "tr" ? kb.carbonate_guard.warning_tr : kb.carbonate_guard.warning_en)}</p>` : "") +
      `<table><thead><tr><th>Index</th><th>Formula</th><th>Height</th><th>Area</th><th>ATR Bias</th><th>Status</th></tr></thead><tbody>${idxRows}</tbody></table>` +
      `<h3>${escapeHTML(t("kb.secMatchedRefs"))} (${(kb.matched_sources || []).length})</h3><ol>${refItems || "<li>—</li>"}</ol>`;
  }

  const html = `<!doctype html><html lang="${state.lang}"><meta charset="utf-8"><title>${escapeHTML(t("report.title"))} · ${escapeHTML(s.label)}</title><style>body{font:14px/1.65 system-ui,sans-serif;color:#1b2d42;max-width:1040px;margin:30px auto;padding:20px}h1{font-size:24px;margin:6px 0}h2{margin-top:26px;font-size:17px;border-bottom:1px solid #d2dde7;padding-bottom:4px}h3{margin-top:16px;font-size:14px;color:#274461}svg{width:100%;height:auto;border:1px solid #dbe4ed}table{border-collapse:collapse;width:100%;font-size:12px;margin:10px 0}th,td{border:1px solid #d5dfe9;padding:6px 8px;text-align:left;font-variant-numeric:tabular-nums}th{background:#eef3f8}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f3f6f9;padding:12px;font-size:11px}p.meta{color:#556a80;font-size:12px}@media print{body{margin:0;padding:8px;font-size:11px}svg,table{break-inside:avoid}h2,h3{break-after:avoid}}</style><body><p class="meta">${escapeHTML(r.engine_name)} ${escapeHTML(r.engine_version)} · ${escapeHTML(r.created_at_utc)}</p><h1>${escapeHTML(s.label)}</h1><p class="meta">${escapeHTML(s.source_label)} · ${escapeHTML(s.filename)}</p>${chartSVG()}<h2>${escapeHTML(t("peaks.heading"))} (${r.peaks.length})</h2><table><thead><tr><th>#</th><th>ν̃ (cm⁻¹)</th><th>Intensity</th><th>Prominence</th><th>FWHM (cm⁻¹)</th><th>Base span</th><th>Chord area</th></tr></thead><tbody>${peakRows || '<tr><td colspan="7">—</td></tr>'}</tbody></table>${kbSection}<h2>${escapeHTML(t("findings.heading"))}</h2><ol>${r.findings.map((f) => `<li>${escapeHTML(state.lang === "tr" ? f.tr : f.en)}</li>`).join("")}</ol><h2>${escapeHTML(t("quality.heading"))}</h2><ul>${r.warnings.map((w) => `<li>${escapeHTML(state.lang === "tr" ? w.tr : w.en)}</li>`).join("") || `<li>${escapeHTML(t("quality.none"))}</li>`}</ul>${r.band_integration ? `<h2>${escapeHTML(t("band.heading"))}</h2><pre>${escapeHTML(JSON.stringify(r.band_integration, null, 2))}</pre>` : ""}<h2>${escapeHTML(t("method.heading"))}</h2><pre>${escapeHTML(JSON.stringify(r.method, null, 2))}</pre><h2>Source & Traceability</h2><pre>${escapeHTML(JSON.stringify(r.series, null, 2))}</pre><p class="meta">${escapeHTML(t("report.disclaimer"))}</p></body></html>`;
  download(html, safeName() + "_ftir_report.html", "text/html;charset=utf-8");
});

// ---------------------------------------------------------------------------
// Initialization
// ---------------------------------------------------------------------------
async function ensureAdvancedLabLoaded() {
  if (state.advLoaded) return;
  state.advLoaded = true;
  try {
    if (!state.kbCatalog) {
      state.kbCatalog = await api("/api/kb/catalog").catch(() => null);
      if (typeof renderEncyclopedia === "function") renderEncyclopedia();
    }
    if (!state.source && state.sources.length) {
      await loadSource(state.sources[0].id);
    }
  } catch (error) {
    status(error.message, true);
    busy(false);
  }
}
window.ensureAdvancedLabLoaded = ensureAdvancedLabLoaded;

async function init() {
  try {
    syncControlVisibility();
    status(t("status.loading"));
    const [health, sources, kbMeta] = await Promise.all([
      api("/api/health"),
      api("/api/sources"),
      api("/api/kb/meta").catch(() => null),
    ]);
    state.healthMode = health.mode || "local";
    state.maxUploadMib = health.max_upload_mib || (state.healthMode === "public" ? 8 : 24);
    state.dbVersion = health.db_version || "4.0.2";
    state.spectraCount = health.spectra_count || 2239;
    state.observationsCount = health.observations_count || 9076;
    state.engineVersion = health.version || "0.4.2";
    if ($("engine-version")) $("engine-version").textContent = "v" + state.engineVersion;
    if ($("topbar-version-badge")) $("topbar-version-badge").textContent = "v" + state.engineVersion;
    state.sources = sources;
    state.kbMeta = kbMeta;
    window.__EZFTIR_KB_META = kbMeta;
    if ($("source-count")) $("source-count").textContent = String(sources.length);
    applyLanguage(state.lang);
    // Lazy-load heavy 1.8 MiB /api/kb/catalog and default Advanced Lab analysis only when Advanced Lab is visible
    if (!document.body.classList.contains("mode-v04")) {
      await ensureAdvancedLabLoaded();
    } else if (!sources.length) {
      status(
        state.lang === "tr"
          ? "Hazır. Analiz etmek için bir FTIR dosyası (CSV/TSV/TXT/XLSX) yükleyin."
          : "Ready. Upload an FTIR file (CSV/TSV/TXT/XLSX) to begin."
      );
      busy(false);
    } else {
      busy(false);
    }
  } catch (error) {
    status(error.message, true);
    busy(false);
  }
}
init();
