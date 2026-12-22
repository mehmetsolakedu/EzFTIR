"use strict";

/* EZFTIR v0.5.1 — 1-2 Click Quick Interpret, 3-Axis Phase Space, Database Explorer & Table Auditor
 * Strict CSP compliant: ZERO inline style attributes, ZERO inline scripts, pure SVG/DOM rendering.
 */
(function () {
  const byId = (id) => document.getElementById(id);

  const v4 = {
    lang: "tr",
    activeTab: "quick",
    presets: [],
    kbProfiles: [],
    activePresetId: null,
    lastInputPayload: null,
    quickResult: null,
    overlayMatchId: null,
    qiZoom: "full", // full | fp | oh
    simplexCloud: null,
    dbLoaded: false,
    dbTab: "spectra",
    dbSummary: null,
    spOffset: 0,
    spLimit: 25,
    spTotal: 0,
    obOffset: 0,
    obLimit: 40,
    obTotal: 0,
    bandsCache: null,
    misCache: null,
    auditResult: null,
    qiSeq: 0,
    spSeq: 0,
    obSeq: 0,
    prevSeq: 0,
    audSeq: 0,
  };

  function esc(v) {
    return String(v ?? "").replace(/[&<>"']/g, (c) => ({
      "&": "&amp;",
      "<": "&lt;",
      ">": "&gt;",
      '"': "&quot;",
      "'": "&#39;",
    }[c]));
  }

  function doiHref(doi) {
    const clean = String(doi || "").trim().replace(/^https?:\/\/(?:dx\.)?doi\.org\//i, "");
    if (!clean) return "";
    return "https://doi.org/" + clean.split("/").map((p) => encodeURIComponent(p)).join("/");
  }

  function nfmt(v, d = 2) {
    if (v == null || !Number.isFinite(Number(v))) return "—";
    const loc = v4.lang === "tr" ? "tr-TR" : "en-US";
    return Number(v).toLocaleString(loc, { minimumFractionDigits: d, maximumFractionDigits: d });
  }

  function ifmt(v) {
    if (v == null || !Number.isFinite(Number(v))) return "—";
    return Math.round(Number(v)).toLocaleString(v4.lang === "tr" ? "tr-TR" : "en-US");
  }

  function v4Status(msg = "", isError = false) {
    const el = byId("v04-status");
    if (!el) return;
    if (!msg) {
      el.hidden = true;
      el.textContent = "";
      el.className = "v04-status";
      return;
    }
    el.hidden = false;
    el.textContent = msg;
    el.className = isError ? "v04-status error" : "v04-status";
  }

  async function fetchJson(url, opts = {}) {
    const resp = await fetch(url, opts);
    const data = await resp.json();
    if (!resp.ok) throw new Error(data.error || ("HTTP " + resp.status));
    return data;
  }

  function postJson(url, body) {
    return fetchJson(url, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(body),
    });
  }

  function downloadFile(content, filename, mime) {
    const url = URL.createObjectURL(new Blob([content], { type: mime }));
    const a = document.createElement("a");
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 4000);
  }

  function bytesToBase64(uint8) {
    let bin = "";
    const chunk = 8192;
    for (let i = 0; i < uint8.length; i += chunk) {
      const slice = uint8.subarray(i, i + chunk);
      bin += String.fromCharCode.apply(null, slice);
    }
    return btoa(bin);
  }

  // -------------------------------------------------------------------------
  // Top-Level Workspace Tab Navigation
  // -------------------------------------------------------------------------
  function switchTab(tab) {
    v4.activeTab = tab;
    const isAdv = tab === "advanced";
    document.body.classList.toggle("mode-v04", !isAdv);
    document.querySelectorAll(".v04-nav-btn").forEach((btn) => {
      const sel = btn.dataset.v04Tab === tab;
      btn.setAttribute("aria-selected", String(sel));
      btn.setAttribute("tabindex", sel ? "0" : "-1");
    });
    ["quick", "db", "auditor", "advanced"].forEach((k) => {
      const panel = byId("v04-panel-" + k);
      if (panel) panel.hidden = k !== tab;
    });
    if (tab === "db" && !v4.dbLoaded) {
      initDatabaseExplorer();
    }
    if (tab === "quick" && v4.quickResult) {
      drawQuickSpectrum();
      drawPhaseSimplex();
    }
    if (isAdv) {
      if (typeof window.ensureAdvancedLabLoaded === "function") {
        window.ensureAdvancedLabLoaded();
      }
      if (typeof drawChart === "function") {
        setTimeout(() => {
          try { drawChart(); } catch (_) {}
        }, 30);
      }
    }
  }

  function wireTablistKeyboard(containerSelector, btnSelector, onSelect) {
    const nav = document.querySelector(containerSelector);
    if (!nav) return;
    nav.addEventListener("keydown", (e) => {
      const btns = Array.from(nav.querySelectorAll(btnSelector));
      if (!btns.length) return;
      const idx = btns.indexOf(document.activeElement);
      if (idx < 0) return;
      let next = -1;
      if (e.key === "ArrowRight") next = (idx + 1) % btns.length;
      else if (e.key === "ArrowLeft") next = (idx - 1 + btns.length) % btns.length;
      else if (e.key === "Home") next = 0;
      else if (e.key === "End") next = btns.length - 1;
      if (next >= 0) {
        e.preventDefault();
        onSelect(btns[next]);
        btns[next].focus();
      }
    });
  }

  function renderQuickProfilesDropdown() {
    const profSel = byId("qi-profile");
    if (!profSel || !v4.kbProfiles.length) return;
    const prevVal = profSel.value || "auto";
    const firstOpt = profSel.querySelector('option[value="auto"]');
    profSel.innerHTML = "";
    if (firstOpt) {
      profSel.appendChild(firstOpt);
    } else {
      const autoOpt = document.createElement("option");
      autoOpt.value = "auto";
      autoOpt.dataset.i18n = "qi.profileAuto";
      autoOpt.textContent = v4.lang === "tr" ? "Otomatik Seçim" : "Auto-Select";
      profSel.appendChild(autoOpt);
    }
    v4.kbProfiles.forEach((p) => {
      const opt = document.createElement("option");
      opt.value = p.id;
      opt.textContent = v4.lang === "tr" ? (p.name_tr || p.name_en) : (p.name_en || p.name_tr);
      profSel.appendChild(opt);
    });
    profSel.value = prevVal;
  }

  // -------------------------------------------------------------------------
  // Tab 1: Quick Interpret — Presets, Upload & Render
  // -------------------------------------------------------------------------
  function renderPresetsBar() {
    const bar = byId("qi-presets-bar");
    if (!bar) return;
    const isTr = v4.lang === "tr";
    bar.innerHTML = v4.presets
      .map((pr) => {
        const active = v4.activePresetId === pr.spectrum_id ? " active" : "";
        const title = isTr ? pr.title_tr : pr.title_en;
        const tag = isTr ? pr.tag_tr : pr.tag_en;
        const sub = isTr ? pr.subtitle_tr : pr.subtitle_en;
        return `<button type="button" class="qi-preset-chip${active}" data-preset-sid="${esc(pr.spectrum_id)}" title="${esc(sub)}"><span>${esc(title)}</span><span class="qi-preset-tag">${esc(tag)}</span></button>`;
      })
      .join("");
    bar.querySelectorAll("[data-preset-sid]").forEach((btn) => {
      btn.addEventListener("click", () => {
        const sid = btn.dataset.presetSid;
        v4.activePresetId = sid;
        v4.lastInputPayload = { spectrum_id: sid };
        renderPresetsBar();
        runQuickInterpret(v4.lastInputPayload);
      });
    });
  }

  async function handleQuickFileUpload(file) {
    if (!file) return;
    const isTr = v4.lang === "tr";
    v4Status(isTr ? `Dosya okunuyor: ${file.name}…` : `Reading file: ${file.name}…`);
    try {
      const buf = new Uint8Array(await file.arrayBuffer());
      const b64 = bytesToBase64(buf);
      v4.activePresetId = null;
      v4.lastInputPayload = { filename: file.name, content_base64: b64 };
      renderPresetsBar();
      await runQuickInterpret(v4.lastInputPayload);
    } catch (err) {
      v4Status(err.message || String(err), true);
    }
  }

  async function runQuickInterpret(basePayload) {
    if (!basePayload) return;
    const seq = ++v4.qiSeq;
    const isTr = v4.lang === "tr";
    v4Status(isTr ? "Fizik-tabanlı FTIR yorumlama ve 2.238 spektrum eşleştirme çalışıyor…" : "Running physics-aware FTIR interpretation & 2,238-spectrum matching…");
    try {
      const payload = Object.assign({}, basePayload, {
        sampling_mode: byId("qi-sampling-mode")?.value || "auto",
        kb_profile: byId("qi-profile")?.value || "auto",
        include_fresnel_kk: true,
        top_k: 5,
      });
      const res = await postJson("/api/quick-interpret", payload);
      if (seq !== v4.qiSeq) return;
      v4.quickResult = res;
      v4.overlayMatchId = null;
      const fresToggle = byId("qi-toggle-fresnel");
      if (fresToggle) {
        const fkApplicable = res.fresnel_kk?.applicable !== false && Boolean(res.fresnel_kk?.available);
        fresToggle.checked = false;
        fresToggle.disabled = !fkApplicable;
      }
      if (!v4.simplexCloud) {
        fetchJson("/api/db/simplex-cloud")
          .then((d) => {
            v4.simplexCloud = d.items || [];
            drawPhaseSimplex();
          })
          .catch(() => {});
      }
      renderQuickResults();
      v4Status("");
    } catch (err) {
      if (seq !== v4.qiSeq) return;
      v4Status(err.message || String(err), true);
    }
  }

  function renderQuickResults() {
    const r = v4.quickResult;
    const wrap = byId("qi-results");
    if (!r || !wrap) return;
    wrap.hidden = false;
    const isTr = v4.lang === "tr";
    const inp = r.input_summary;
    const ex = r.executive_summary;
    const mh = r.modality_hint || {};
    const sx = r.phase_simplex || {};
    const loi = r.loi_star || {};

    byId("qi-sample-title").textContent = inp.label || "Spectrum";
    const metaEl = byId("qi-sample-meta");
    const metaParts = [
      `<span>${nfmt(inp.wn_range[0], 1)}–${nfmt(inp.wn_range[1], 1)} cm⁻¹</span>`,
      `<span>${ifmt(inp.n_points)} pts</span>`,
      `<span>format: ${esc(inp.format)}</span>`,
      `<span>mode: ${esc(inp.sampling_mode_used)} (${esc(inp.sampling_mode_source)})</span>`,
      `<span>profile: ${esc(inp.profile_used)}</span>`,
    ];
    if (inp.analysis_window && inp.analysis_window > 1) {
      metaParts.push(`<span>QR win: ${ifmt(inp.analysis_window)}</span>`);
    }
    metaParts.push(`<span>${nfmt(r.elapsed_ms, 1)} ms</span>`);
    metaEl.innerHTML = metaParts.join("<span>·</span>");

    // Badges row
    const badges = [];
    const hintCls = mh.likely_mode === "ATR_likely" ? "qi-badge-amber" : mh.likely_mode === "KBr_likely" ? "qi-badge-blue" : mh.likely_mode === "DRIFTS" ? "qi-badge-teal" : "";
    badges.push(
      `<span class="qi-badge ${hintCls}" title="${esc(isTr ? mh.note_tr : mh.note_en)}">${isTr ? "Optik İpucu (Sezgisel):" : "Optical Hint (Heuristic):"} ${esc(mh.likely_mode || "inconclusive")}</span>`
    );
    badges.push(`<span class="qi-badge qi-badge-teal">${isTr ? "Faz:" : "Regime:"} ${esc(sx.regime_code || "unknown")}</span>`);
    badges.push(`<span class="qi-badge qi-badge-blue">${isTr ? "Teyit Edilen Aile:" : "Corroborated:"} ${ex.corroborated_count}</span>`);
    if (ex.artifact_count > 0) {
      badges.push(`<span class="qi-badge qi-badge-red">${isTr ? "Artefakt Uyarısı:" : "Artifact Guard:"} ${ex.artifact_count}</span>`);
    }
    if (loi.carbonate_interference) {
      badges.push(`<span class="qi-badge qi-badge-amber" title="${esc(isTr ? loi.warning_tr : loi.warning_en)}">${isTr ? "Karbonat/Kalsit (1420+873)" : "Carbonate/Calcite (1420+873)"}</span>`);
    }
    const sq = inp.signal_quality || {};
    if (sq.weak_signal) {
      const isAtrMode = /atr/i.test(String(inp.sampling_mode_used || "")) || mh.likely_mode === "ATR_likely";
      const weakLbl = isAtrMode
        ? (isTr ? "Zayıf ATR Sinyali:" : "Weak ATR Signal:")
        : (isTr ? "Zayıf Sinyal:" : "Weak Signal:");
      badges.push(`<span class="qi-badge qi-badge-amber">${weakLbl} A_max=${nfmt(sq.absorbance_max, 3)}</span>`);
    }
    const fkApplicable = r.fresnel_kk?.applicable !== false && Boolean(r.fresnel_kk?.available);
    const fresToggle = byId("qi-toggle-fresnel");
    if (fresToggle) {
      fresToggle.disabled = !fkApplicable;
      if (!fkApplicable) fresToggle.checked = false;
      const lbl = fresToggle.closest("label");
      if (lbl) {
        lbl.title = !fkApplicable && r.fresnel_kk?.applicable === false
          ? (isTr ? (r.fresnel_kk.reason_tr || "") : (r.fresnel_kk.reason_en || ""))
          : "";
      }
    }
    if (fkApplicable && r.fresnel_kk.co_shift_cm1 != null) {
      const sh = r.fresnel_kk.co_shift_cm1;
      badges.push(`<span class="qi-badge">${isTr ? "Fresnel–KK C–O:" : "Fresnel–KK C–O:"} ${nfmt(r.fresnel_kk.co_peak_obs_cm1, 0)} → ${nfmt(r.fresnel_kk.co_peak_corrected_cm1, 0)} cm⁻¹ (${sh >= 0 ? "+" : ""}${nfmt(sh, 1)})</span>`);
    }
    const e1421 = r.astm_e1421 || {};
    if (e1421.available) {
      const rmsNote = e1421.quiet_rms_noise_au != null ? ` · RMS=${nfmt(e1421.quiet_rms_noise_au, 5)} AU` : "";
      if (e1421.status === "OBSERVED" && e1421.est_shift_cm1 != null) {
        const eCls = e1421.calibration_flag ? "qi-badge-amber" : "qi-badge-teal";
        const sgn = e1421.est_shift_cm1 >= 0 ? "+" : "";
        badges.push(`<span class="qi-badge ${eCls}" title="${esc((e1421.standard || "ASTM E1421") + rmsNote)}">ASTM E1421 CO₂: ${sgn}${nfmt(e1421.est_shift_cm1, 2)} cm⁻¹</span>`);
      } else if (e1421.status === "NOT_OBSERVABLE") {
        badges.push(`<span class="qi-badge" title="${esc((e1421.standard || "ASTM E1421") + rmsNote)}">ASTM E1421 CO₂: ${isTr ? "arındırılmış (N/A)" : "purged (N/A)"}</span>`);
      }
    }
    byId("qi-badges-row").innerHTML = badges.join("");

    // LOI* inversion warning banner
    const warnEl = byId("qi-loi-warning");
    if (loi.loi_inversion_warning) {
      warnEl.hidden = false;
      warnEl.textContent = "⚠ " + (isTr ? loi.warning_tr : loi.warning_en);
    } else {
      warnEl.hidden = true;
      warnEl.textContent = "";
    }

    byId("qi-exec-prose").textContent = isTr ? ex.summary_tr : ex.summary_en;
    byId("qi-exec-caveat").textContent = (isTr ? "Bilimsel sınır notu: " : "Scientific boundary: ") + (isTr ? ex.caveat_tr : ex.caveat_en);

    // Clear overlay button visibility
    const clrBtn = byId("qi-clear-overlay");
    if (clrBtn) clrBtn.hidden = !v4.overlayMatchId;

    drawQuickSpectrum();
    drawPhaseSimplex();
    renderMatchesGrid();
    renderIndicesAndDarkMatter();
    renderQuickPeaksTable();
  }

  function drawQuickSpectrum() {
    const r = v4.quickResult;
    const svg = byId("qi-spectrum-svg");
    if (!r || !svg) return;
    const isTr = v4.lang === "tr";
    const fkApplicable = r.fresnel_kk?.applicable !== false && Boolean(r.fresnel_kk?.available);
    const showFresnel = Boolean(byId("qi-toggle-fresnel")?.checked) && fkApplicable;
    const activeMatch = v4.overlayMatchId
      ? (r.matches?.items || []).find((m) => m.spectrum_id === v4.overlayMatchId)
      : null;

    // When comparing overlay or Fresnel-KK, plot normalized [0,1] curves so amplitudes align cleanly
    const useNorm = Boolean(activeMatch) || showFresnel;
    const mainPts = useNorm ? (r.plot_curve_norm || []) : (r.plot_curve_abs || []);
    const fkPts = showFresnel ? (r.fresnel_kk?.overlay_points_norm || []) : [];
    const ovPts = activeMatch ? (activeMatch.overlay_points || []) : [];

    const fresNote = byId("qi-fresnel-note");
    if (fresNote) {
      if (showFresnel) {
        fresNote.textContent = (isTr ? r.fresnel_kk.boundary_note_tr : r.fresnel_kk.boundary_note_en);
      } else if (activeMatch) {
        fresNote.textContent = (isTr ? "Normalize [0–1] karşılaştırma: " : "Normalized [0–1] overlay: ") + activeMatch.sample_label;
      } else if (r.fresnel_kk?.applicable === false) {
        fresNote.textContent = isTr
          ? (r.fresnel_kk.reason_tr || "Ters Fresnel–KK ATR düzeltmesi bu optik modda uygulanmaz.")
          : (r.fresnel_kk.reason_en || "Inverse Fresnel–KK ATR correction is not applicable in this optical mode.");
      } else {
        fresNote.textContent = isTr
          ? "Ters çevrilmiş dalga sayısı ekseni (4000 → 400 cm⁻¹) · Absorbans"
          : "Inverted wavenumber axis (4000 → 400 cm⁻¹) · Absorbance";
      }
    }

    let xLo = 400;
    let xHi = 4000;
    if (v4.qiZoom === "fp") {
      xLo = 650;
      xHi = 1850;
    } else if (v4.qiZoom === "oh") {
      xLo = 2700;
      xHi = 3800;
    } else if (mainPts.length) {
      xLo = Math.max(400, Math.min(...mainPts.map((p) => p[0])));
      xHi = Math.min(4000, Math.max(...mainPts.map((p) => p[0])));
    }

    const W = 920;
    const H = 370;
    const L = 58;
    const R = 20;
    const T = 30;
    const B = 46;
    const sx = (wn) => W - R - ((wn - xLo) / (xHi - xLo || 1)) * (W - L - R);

    const visYs = [];
    const collectY = (arr) => {
      for (const p of arr) {
        if (p[0] >= xLo && p[0] <= xHi && Number.isFinite(p[1])) visYs.push(p[1]);
      }
    };
    collectY(mainPts);
    if (fkPts.length) collectY(fkPts);
    if (ovPts.length) collectY(ovPts);

    let yMin = visYs.length ? Math.min(...visYs) : 0;
    let yMax = visYs.length ? Math.max(...visYs) : 1;
    const ySpan = yMax - yMin || 1;
    const yLo = yMin - ySpan * 0.06;
    const yHi = yMax + ySpan * 0.16;
    const sy = (y) => H - B - ((y - yLo) / (yHi - yLo || 1)) * (H - T - B);

    const buildPath = (arr) => {
      const segs = [];
      let pen = false;
      for (const p of arr) {
        if (p[0] < xLo || p[0] > xHi || !Number.isFinite(p[1])) {
          pen = false;
          continue;
        }
        segs.push((pen ? "L" : "M") + sx(p[0]).toFixed(1) + "," + sy(p[1]).toFixed(1));
        pen = true;
      }
      return segs.join(" ");
    };

    let html = `<rect x="0" y="0" width="${W}" height="${H}" fill="#ffffff"/>`;
    html += `<rect x="${L}" y="${T}" width="${W - L - R}" height="${H - T - B}" fill="#fcfdfe" stroke="#d2dce6" stroke-width="1"/>`;

    // Y grid
    for (let i = 0; i <= 4; i++) {
      const v = yLo + (i * (yHi - yLo)) / 4;
      const py = sy(v);
      html += `<line x1="${L}" y1="${py.toFixed(1)}" x2="${W - R}" y2="${py.toFixed(1)}" stroke="#e9eff5" stroke-width="0.8"/>`;
      html += `<text x="${L - 7}" y="${(py + 3.5).toFixed(1)}" text-anchor="end" fill="#52677c" font-size="10">${esc(nfmt(v, ySpan < 0.2 ? 3 : 2))}</text>`;
    }

    // X grid
    const xTicks = 7;
    for (let i = 0; i <= xTicks; i++) {
      const wv = xLo + (i * (xHi - xLo)) / xTicks;
      const px = sx(wv);
      html += `<line x1="${px.toFixed(1)}" y1="${T}" x2="${px.toFixed(1)}" y2="${H - B}" stroke="#eef3f7" stroke-width="0.8"/>`;
      html += `<text x="${px.toFixed(1)}" y="${H - B + 17}" text-anchor="middle" fill="#52677c" font-size="10">${esc(Math.round(wv))}</text>`;
    }

    // Reference overlay curve
    if (ovPts.length) {
      html += `<path d="${buildPath(ovPts)}" stroke="#155e9b" stroke-width="1.8" stroke-dasharray="5 3" fill="none" opacity="0.88"/>`;
    }
    // Inverse Fresnel-KK ATR recovered curve
    if (fkPts.length) {
      html += `<path d="${buildPath(fkPts)}" stroke="#b2582e" stroke-width="2.0" fill="none" opacity="0.92"/>`;
    }
    // Measured spectrum curve
    html += `<path d="${buildPath(mainPts)}" stroke="#0f6f66" stroke-width="2.1" fill="none"/>`;

    // Peak markers (prioritize genuine biomass peaks over quarantined artifacts; always show dot & de-collide labels)
    const peaks = (r.peaks || [])
      .filter((p) => p.wavenumber_cm1 >= xLo && p.wavenumber_cm1 <= xHi)
      .slice()
      .sort((a, b) => {
        const qa = a.quarantined_artifact ? 1 : 0;
        const qb = b.quarantined_artifact ? 1 : 0;
        if (qa !== qb) return qa - qb;
        return (b.prominence || 0) - (a.prominence || 0);
      });
    const placedLabels = [];
    const rawAbsAll = (r.plot_curve_abs || []).map((p) => p[1]);
    const rawMin = rawAbsAll.length ? Math.min(...rawAbsAll) : 0;
    const rawMax = rawAbsAll.length ? Math.max(...rawAbsAll) : 1;
    const rawSpan = (rawMax - rawMin) || 1;
    for (const p of peaks.slice(0, 16)) {
      const px = sx(p.wavenumber_cm1);
      const yPlot = useNorm ? (p.intensity - rawMin) / rawSpan : p.intensity;
      const py = sy(Math.max(yLo, Math.min(yHi, yPlot)));
      const dotFill = p.quarantined_artifact ? "#b83227" : "#0f6f66";
      const lblFill = p.quarantined_artifact ? "#9b2c2c" : "#17496d";
      html += `<circle cx="${px.toFixed(1)}" cy="${py.toFixed(1)}" r="3" fill="${dotFill}"/>`;
      const baseLy = Math.max(T + 13, py - 10);
      const candidatesY = [baseLy, Math.max(T + 13, baseLy - 13)];
      let chosenLy = null;
      for (const cy of candidatesY) {
        if (!placedLabels.some((o) => Math.abs(o.x - px) < 30 && Math.abs(o.y - cy) < 12)) {
          chosenLy = cy;
          break;
        }
      }
      if (chosenLy !== null) {
        placedLabels.push({ x: px, y: chosenLy });
        html += `<text x="${px.toFixed(1)}" y="${chosenLy.toFixed(1)}" text-anchor="middle" fill="${lblFill}" stroke="#ffffff" stroke-width="3" paint-order="stroke" font-size="10" font-weight="600">${Math.round(p.wavenumber_cm1)}</text>`;
      }
    }

    html += `<text x="${L}" y="18" fill="#0f6f66" font-size="11" font-weight="600">${esc(useNorm ? (isTr ? "Normalize Absorbans (0–1)" : "Normalized Absorbance (0–1)") : (isTr ? "Absorbans (A)" : "Absorbance (A)"))}</text>`;
    html += `<text x="${(L + W - R) / 2}" y="${H - 10}" text-anchor="middle" fill="#2c3e52" font-size="11" font-weight="600">${esc(isTr ? "Dalga sayısı (cm⁻¹) · 4000 → 400" : "Wavenumber (cm⁻¹) · 4000 → 400")}</text>`;

    svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
    svg.innerHTML = html;

    // Legend strip
    const leg = [];
    leg.push(`<span><i class="legend-dot dot-user"></i>${esc(r.input_summary.label)}</span>`);
    if (showFresnel) {
      leg.push(`<span><i class="legend-dot dot-fresnel"></i>${isTr ? "Ters Fresnel–KK Önizleme" : "Inverse Fresnel–KK Preview"} (C–O: ${nfmt(r.fresnel_kk.co_peak_obs_cm1, 0)} → ${nfmt(r.fresnel_kk.co_peak_corrected_cm1, 0)} cm⁻¹)</span>`);
    }
    if (activeMatch) {
      leg.push(`<span><i class="legend-dot dot-ref"></i>${esc(activeMatch.spectrum_id)}: ${esc(activeMatch.sample_label)} (r=${nfmt(activeMatch.similarity_d1, 3)})</span>`);
    }
    byId("qi-overlay-legend").innerHTML = leg.join("");
  }

  function _phiCoColor(phiCo) {
    if (phiCo == null) return "#7f8fa4";
    if (phiCo < 0.2) return "#1f78b4"; // low carbonyl (cellulose / raw)
    if (phiCo < 0.45) return "#0f8c7a"; // native wood/straw
    if (phiCo < 0.65) return "#d97b18"; // elevated carbonyl / hydrochar
    return "#b83227"; // acetylated / oxidized / high carbonyl
  }

  function _starPoints(cx, cy, rOuter, rInner) {
    const pts = [];
    for (let i = 0; i < 10; i++) {
      const ang = -Math.PI / 2 + (i * Math.PI) / 5;
      const rad = i % 2 === 0 ? rOuter : rInner;
      pts.push((cx + rad * Math.cos(ang)).toFixed(1) + "," + (cy + rad * Math.sin(ang)).toFixed(1));
    }
    return pts.join(" ");
  }

  function drawPhaseSimplex() {
    const svg = byId("qi-simplex-svg");
    if (!svg) return;
    const isTr = v4.lang === "tr";
    const W = 520;
    const H = 370;
    const L = 52;
    const R = 74; // Dedicated right lane for Biochar (phi_lc == null)
    const T = 26;
    const B = 48;
    const plotW = W - L - R;
    const plotH = H - T - B;
    const sx = (plc) => L + Math.max(0, Math.min(1, plc)) * (plotW - 10);
    const sy = (pcond) => H - B - Math.max(0, Math.min(1, pcond)) * plotH;
    const charLaneX = W - R + 28;

    let html = `<rect x="0" y="0" width="${W}" height="${H}" fill="#ffffff"/>`;
    html += `<rect x="${L}" y="${T}" width="${plotW - 10}" height="${plotH}" fill="#fafcfe" stroke="#cfdbe6" stroke-width="1"/>`;
    // Dedicated char lane for spectra without 1158 cm-1 carbohydrate band
    html += `<rect x="${W - R + 4}" y="${T}" width="${R - 14}" height="${plotH}" fill="#f7f3f0" stroke="#dbc9be" stroke-width="1" stroke-dasharray="3 2"/>`;
    html += `<text x="${charLaneX}" y="${T + 14}" text-anchor="middle" fill="#7a4629" font-size="9" font-weight="700">${isTr ? "Kömür" : "Char"}</text>`;
    html += `<text x="${charLaneX}" y="${T + 24}" text-anchor="middle" fill="#8b624b" font-size="8">(Φ_L/C=N/A)</text>`;

    // Gridlines
    for (let i = 0; i <= 4; i++) {
      const v = i * 0.25;
      const py = sy(v);
      const px = sx(v);
      html += `<line x1="${L}" y1="${py.toFixed(1)}" x2="${L + plotW - 10}" y2="${py.toFixed(1)}" stroke="#e9eff5" stroke-width="0.8"/>`;
      html += `<text x="${L - 6}" y="${(py + 3.5).toFixed(1)}" text-anchor="end" fill="#52677c" font-size="10">${v.toFixed(2)}</text>`;
      html += `<line x1="${px.toFixed(1)}" y1="${T}" x2="${px.toFixed(1)}" y2="${H - B}" stroke="#eef3f7" stroke-width="0.8"/>`;
      html += `<text x="${px.toFixed(1)}" y="${H - B + 16}" text-anchor="middle" fill="#52677c" font-size="10">${v.toFixed(2)}</text>`;
    }

    // Subtle regime labels inside simplex
    html += `<text x="${sx(0.06)}" y="${sy(0.06)}" fill="#2a6b9e" font-size="9" opacity="0.78">${isTr ? "Selüloz" : "Cellulose"}</text>`;
    html += `<text x="${sx(0.42)}" y="${sy(0.24)}" fill="#0e6e62" font-size="9" opacity="0.78">${isTr ? "Doğal Odun / Ot" : "Native Biomass"}</text>`;
    html += `<text x="${sx(0.76)}" y="${sy(0.18)}" fill="#8a3d18" font-size="9" opacity="0.78">${isTr ? "Lignin/Çürük" : "Lignin/Decay"}</text>`;
    html += `<text x="${sx(0.62)}" y="${sy(0.84)}" fill="#7c281c" font-size="9" opacity="0.78">${isTr ? "Hidrokar / Torref." : "Hydrochar/Torref."}</text>`;

    // 2,238-point background cloud
    const cloud = v4.simplexCloud || [];
    for (let i = 0; i < cloud.length; i++) {
      const pt = cloud[i];
      if (pt.phi_cond == null) continue;
      const cx = pt.phi_lc != null ? sx(pt.phi_lc) : charLaneX + (((i * 17) % 21) - 10) * 1.1;
      const cy = sy(pt.phi_cond);
      const col = _phiCoColor(pt.phi_co);
      html += `<circle cx="${cx.toFixed(1)}" cy="${cy.toFixed(1)}" r="2.2" fill="${col}" opacity="0.38"/>`;
    }

    // Active user spectrum star marker
    const userSx = v4.quickResult?.phase_simplex;
    if (userSx && userSx.phi_cond != null) {
      const ux = userSx.phi_lc != null ? sx(userSx.phi_lc) : charLaneX;
      const uy = sy(userSx.phi_cond);
      html += `<circle cx="${ux.toFixed(1)}" cy="${uy.toFixed(1)}" r="11" fill="#ffd666" opacity="0.45"/>`;
      html += `<polygon points="${_starPoints(ux, uy, 8.5, 4.0)}" fill="#d4380d" stroke="#ffffff" stroke-width="1.3"/>`;
    }

    html += `<text x="${L + (plotW - 10) / 2}" y="${H - 10}" text-anchor="middle" fill="#2c3e52" font-size="11" font-weight="600">Φ_L/C = A₁₅₁₀ / (A₁₅₁₀ + A₁₁₅₈)</text>`;
    html += `<text x="14" y="${T + plotH / 2}" text-anchor="middle" fill="#2c3e52" font-size="11" font-weight="600" transform="rotate(-90 14 ${T + plotH / 2})">Φ_cond = A₁₆₀₀ / (A₁₆₀₀ + A₁₅₁₀ + A₁₁₅₈)</text>`;

    svg.setAttribute("viewBox", `0 0 ${W} ${H}`);
    svg.innerHTML = html;

    const rd = byId("qi-simplex-readout");
    if (rd && userSx) {
      rd.innerHTML = [
        `<span><i class="legend-dot dot-star"></i><strong>${isTr ? "Numuneniz:" : "Your sample:"}</strong> Φ_L/C=${userSx.phi_lc != null ? nfmt(userSx.phi_lc, 3) : "N/A (Char)"} · Φ_cond=${nfmt(userSx.phi_cond, 3)} · Φ_C=O=${nfmt(userSx.phi_co, 3)}</span>`,
        `<span>${isTr ? "Arka plan bulutu:" : "Reference cloud:"} ${ifmt(cloud.length)} ${isTr ? "spektrum (renk = Φ_C=O: mavi→yeşil→turuncu→kırmızı)" : "spectra (color = Φ_C=O: blue→teal→amber→red)"}</span>`,
      ].join("");
    }
  }

  function renderMatchesGrid() {
    const r = v4.quickResult;
    const grid = byId("qi-matches-grid");
    if (!r || !grid) return;
    const isTr = v4.lang === "tr";
    const items = r.matches?.items || [];
    if (!items.length) {
      grid.innerHTML = `<p class="quiet">${isTr ? "Eşleşen referans bulunamadı." : "No matching references found."}</p>`;
      return;
    }
    grid.innerHTML = items
      .map((m, idx) => {
        const isOv = v4.overlayMatchId === m.spectrum_id;
        const modeCls = m.optical_mode_match === "exact" ? "qi-badge-teal" : m.optical_mode_match === "cross_mode_caution" ? "qi-badge-amber" : "";
        const modeTxt = m.optical_mode_match === "exact"
          ? (isTr ? "Mod Eşleşti" : "Exact Mode")
          : m.optical_mode_match === "cross_mode_caution"
            ? (isTr ? "Farklı Mod ⚠" : "Cross-Mode ⚠")
            : "Mode ?";
        const doiLink = m.doi ? `<a class="doi-pill" href="${esc(doiHref(m.doi))}" target="_blank" rel="noopener">${esc(m.cite_key)} (${m.year})</a>` : `<span>${esc(m.cite_key)} (${m.year})</span>`;
        const tempTxt = m.temp_c != null ? ` · ${nfmt(m.temp_c, 0)} °C` : "";
        return `<article class="qi-match-card${isOv ? " overlay-active" : ""}">
          <div class="qi-match-top">
            <span class="qi-match-score">#${idx + 1} · r=${nfmt(m.similarity_d1, 3)}</span>
            <span class="qi-badge ${modeCls}">${esc(modeTxt)}</span>
          </div>
          <div class="qi-match-title">${esc(m.sample_label)}</div>
          <div class="qi-match-meta">${esc(m.spectrum_id)} · ${esc(m.sampling_mode)} · ${esc(m.feedstock_class)} · ${esc(m.treatment_class)}${esc(tempTxt)}</div>
          <div class="qi-match-actions">
            ${doiLink}
            <button type="button" class="small-button qi-overlay-btn" data-overlay-sid="${esc(m.spectrum_id)}">${isOv ? (isTr ? "Kaldır" : "Hide") : (isTr ? "Üst Üste Çiz" : "Overlay")}</button>
          </div>
        </article>`;
      })
      .join("");

    grid.querySelectorAll(".qi-overlay-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        const sid = btn.dataset.overlaySid;
        v4.overlayMatchId = v4.overlayMatchId === sid ? null : sid;
        const clr = byId("qi-clear-overlay");
        if (clr) clr.hidden = !v4.overlayMatchId;
        renderMatchesGrid();
        drawQuickSpectrum();
      });
    });
  }

  function renderIndicesAndDarkMatter() {
    const r = v4.quickResult;
    if (!r) return;
    const isTr = v4.lang === "tr";
    const loi = r.loi_star || {};
    const dm = r.dark_matter || {};

    const loiGrid = byId("qi-loi-grid");
    if (loiGrid) {
      const gum = r.gum_uncertainty || {};
      let shareTxt = "—";
      if (loi.carbonate_interference && loi.loi_classic == null) {
        shareTxt = isTr ? "CaCO₃ (1420+873) / zayıf 897 → bastırıldı" : "CaCO₃ (1420+873) / weak 897 → suppressed";
      } else if (loi.carbonate_interference) {
        shareTxt = isTr ? "CaCO₃ (1420+873) girişimi!" : "CaCO₃ (1420+873) interference!";
      } else if (loi.warning_code === "weak_quantized_897_denominator") {
        shareTxt = isTr ? "897 cm⁻¹ gürültü tabanında → bastırıldı" : "897 cm⁻¹ near noise floor → suppressed";
      } else if (loi.loi_classic == null) {
        shareTxt = isTr ? "897 veya 1429 bandı yok / zayıf" : "897 or 1429 band absent / weak";
      } else if (loi.estimated_lignin_share_at_1429 != null) {
        shareTxt = `${Math.round(loi.estimated_lignin_share_at_1429 * 100)}% ${isTr ? "lignin katkısı" : "est. lignin share"}`;
      }
      const loiClassicGum = gum.loi_classic?.available && gum.loi_classic.U_95 != null
        ? ` ± ${nfmt(gum.loi_classic.U_95, 3)}`
        : "";
      const loiStarGum = gum.loi_star?.available && gum.loi_star.U_95 != null
        ? ` ± ${nfmt(gum.loi_star.U_95, 3)}`
        : "";
      const loiStarShares = gum.loi_star?.variance_shares || {};
      const loiStarGumNote = loiStarShares.alpha_L_pct != null
        ? ` · GUM U₉₅ (${Math.round(loiStarShares.alpha_L_pct)}% α_L)`
        : (loiStarGum ? " · GUM U₉₅" : "");
      const loiStarSub = (loi.carbonate_interference
        ? (isTr ? "Karbonat örtüşmesi LOI*'ı da etkiler" : "Carbonate overlap also biases LOI*")
        : (isTr ? "Lignin arındırılmış (dar)" : "Lignin-decontaminated (tight)")) + loiStarGumNote;

      const tciGum = gum.tci_classic?.available && gum.tci_classic.U_95 != null
        ? ` ± ${nfmt(gum.tci_classic.U_95, 3)}`
        : "";
      const tciState = String(loi.tci_state || (loi.tci_classic != null ? "VALID" : "UNAVAILABLE"));
      const tciStateCls = tciState === "VALID"
        ? "qi-badge-teal"
        : tciState === "DEGRADED"
          ? "qi-badge-amber"
          : tciState === "SUPPRESSED"
            ? "qi-badge-red"
            : "";
      const tciWarnMap = {
        tci_suppressed_non_cellulosic: isTr ? "G1 selüloz-dışı/kömür → bastırıldı" : "G1 non-cellulosic/char → suppressed",
        tci_suppressed_acetyl_1375_overlap: isTr ? "G5 asetilasyon (1375 cm⁻¹) → bastırıldı" : "G5 acetylation (1375 cm⁻¹) → suppressed",
        tci_degraded_cuticular_wax_ch2: isTr ? "G6 kütikül mumu (CH₂) → ihtiyatlı" : "G6 cuticular wax (CH₂) → degraded",
        tci_missing_bands: isTr ? "1372/2900 bandı eksik" : "1372/2900 band missing",
      };
      const tciSub = tciWarnMap[loi.tci_warning_code] || (isTr ? "XRD CrI yerine geçmez" : "Not a substitute for XRD CrI");

      loiGrid.innerHTML = [
        `<div class="qi-kpi-box"><span>LOI (A1429/A897)</span><strong>${nfmt(loi.loi_classic, 3)}${esc(loiClassicGum)}</strong><small>${esc(shareTxt)}</small></div>`,
        `<div class="qi-kpi-box"><span>LOI* (α=0.191)</span><strong>${nfmt(loi.loi_star, 3)}${esc(loiStarGum)}</strong><small>${esc(loiStarSub)}</small></div>`,
        `<div class="qi-kpi-box"><span>LOI* (α=0.362)</span><strong>${nfmt(loi.loi_star_wide_alpha, 3)}</strong><small>${isTr ? "Geniş taban duyarlılığı" : "Wide-baseline sensitivity"}</small></div>`,
        `<div class="qi-kpi-box"><span>TCI (A1372/A2900) <span class="qi-badge ${tciStateCls}">${esc(tciState)}</span></span><strong>${nfmt(loi.tci_classic, 3)}${esc(tciGum)}</strong><small>${esc(tciSub)}</small></div>`,
      ].join("");
    }

    const dmGrid = byId("qi-dark-matter-grid");
    if (dmGrid) {
      const cards = (dm.dark_matter_bands || []).map((b) => {
        const cls = b.present ? "qi-dm-item present" : "qi-dm-item";
        const st = b.present
          ? `${isTr ? "Mevcut" : "Present"} (${nfmt(b.detected_wn, 1)} cm⁻¹)`
          : (isTr ? "Zayıf / Yok" : "Weak / Absent");
        return `<div class="${cls}"><strong>${esc(b.band_id)} · ${Math.round(b.wn_center)} cm⁻¹</strong> <span class="qi-badge ${b.present ? "qi-badge-teal" : ""}">${esc(st)}</span><div>${esc(isTr ? b.name_tr : b.name_en)}</div></div>`;
      });
      (dm.zombie_cautions || []).forEach((z) => {
        cards.push(`<div class="qi-dm-item zombie"><strong>⚠ ${esc(z.band_id)} (${Math.round(z.wn_center)} cm⁻¹)</strong><div>${esc(isTr ? z.caution_tr : z.caution_en)}</div></div>`);
      });
      dmGrid.innerHTML = cards.join("");
    }
  }

  function renderQuickPeaksTable() {
    const r = v4.quickResult;
    const box = byId("qi-peaks-table");
    if (!r || !box) return;
    const isTr = v4.lang === "tr";
    const peaks = r.peaks || [];
    if (!peaks.length) {
      box.innerHTML = `<p class="quiet">${isTr ? "Pik tespit edilmedi." : "No peaks detected."}</p>`;
      return;
    }
    const headers = isTr
      ? ["#", "ν̃ (cm⁻¹)", "Abs.", "Bant ID", "Bileşen", "Aktif-SCIE Atama", "SCIE Medyan ± IQR (N)", "ATR−KBr Δ"]
      : ["#", "ν̃ (cm⁻¹)", "Abs.", "Band ID", "Constituent", "Active-SCIE Assignment", "SCIE Median ± IQR (N)", "ATR−KBr Δ"];
    const rows = peaks
      .map((p, idx) => {
        const kb = p.kb_primary || {};
        const st = kb.empirical_stats || {};
        const medTxt = st.median_wn != null
          ? `${nfmt(st.median_wn, 1)} (${nfmt(st.q25_wn, 0)}–${nfmt(st.q75_wn, 0)}; N=${ifmt(st.n_obs)})`
          : "—";
        const deltaTxt = st.atr_minus_kbr_cm1 != null
          ? `${st.atr_minus_kbr_cm1 >= 0 ? "+" : ""}${nfmt(st.atr_minus_kbr_cm1, 1)} cm⁻¹`
          : "—";
        const artBadge = p.quarantined_artifact ? `<span class="qi-badge qi-badge-red">ARTIFACT</span> ` : "";
        const artText = p.quarantined_artifact && Array.isArray(p.artifact_flags) && p.artifact_flags.length
          ? p.artifact_flags.join(", ")
          : "—";
        const assignMain = isTr ? (kb.assignment_tr || kb.assignment_en || artText) : (kb.assignment_en || artText);
        const extras = [];
        if (p.carbonate_overlap_note_en || p.carbonate_overlap_note_tr) {
          extras.push(isTr ? (p.carbonate_overlap_note_tr || p.carbonate_overlap_note_en) : (p.carbonate_overlap_note_en || p.carbonate_overlap_note_tr));
        }
        if (p.kb_secondary && p.kb_secondary.band_id) {
          const secName = isTr ? (p.kb_secondary.name_tr || p.kb_secondary.name_en) : (p.kb_secondary.name_en || p.kb_secondary.name_tr);
          extras.push((isTr ? "2. aday: " : "2nd cand.: ") + p.kb_secondary.band_id + " · " + secName);
        }
        const extraHtml = extras.length ? `<div class="quiet">${esc(extras.join(" · "))}</div>` : "";
        return `<tr>
          <td class="mono-cell">${idx + 1}</td>
          <td class="mono-cell"><strong>${nfmt(p.wavenumber_cm1, 1)}</strong></td>
          <td class="mono-cell">${nfmt(p.intensity, 4)}</td>
          <td class="mono-cell">${esc(kb.band_id || "—")}</td>
          <td>${esc(kb.constituent || (p.quarantined_artifact ? "artifact" : "—"))}</td>
          <td class="wrap-cell">${artBadge}${esc(assignMain)}${extraHtml}</td>
          <td class="mono-cell">${esc(medTxt)}</td>
          <td class="mono-cell">${esc(deltaTxt)}</td>
        </tr>`;
      })
      .join("");
    box.innerHTML = `<table><thead><tr>${headers.map((h) => `<th>${esc(h)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
  }

  // -------------------------------------------------------------------------
  // Tab 2: Database Explorer (Layer 1 + Layer 2 + 103 Bands + 65 Audits)
  // -------------------------------------------------------------------------
  async function initDatabaseExplorer() {
    v4.dbLoaded = true;
    try {
      const summ = await fetchJson("/api/db/summary");
      v4.dbSummary = summ;
      renderDbHeader();
      populateDbFacets(summ.facets || {});
      await loadDbSpectra(0);
    } catch (err) {
      v4Status(err.message || String(err), true);
    }
  }

  function renderDbHeader() {
    const s = v4.dbSummary;
    if (!s) return;
    const isTr = v4.lang === "tr";
    const c = s.counts || {};
    const kpis = byId("db-kpi-strip");
    if (kpis) {
      kpis.innerHTML = [
        `<div class="qi-kpi-box"><span>${isTr ? "Açık Ham Spektrum" : "Open Raw Spectra"}</span><strong>${ifmt(c.spectra)}</strong><small>CC-BY-4.0 / CC0 / PD</small></div>`,
        `<div class="qi-kpi-box"><span>${isTr ? "Aktif-SCIE Gözlem" : "Active-SCIE Obs."}</span><strong>${ifmt(c.band_observations)}</strong><small>${ifmt(c.sources)} ${isTr ? "kaynak" : "sources"}</small></div>`,
        `<div class="qi-kpi-box"><span>${isTr ? "Kanonik Bant" : "Canonical Bands"}</span><strong>${ifmt(c.canonical_bands)}</strong><small>103/103 N_obs ≥ 5</small></div>`,
        `<div class="qi-kpi-box"><span>${isTr ? "Profil Sayısı" : "Biomass Profiles"}</span><strong>${ifmt(c.profiles)}</strong><small>Strictly lignocellulosic</small></div>`,
        `<div class="qi-kpi-box"><span>${isTr ? "Karantina Denetim" : "Quarantined Audits"}</span><strong>${ifmt(c.misassignment_audit)}</strong><small>${isTr ? "Yayınlanmış hata" : "Published errors"}</small></div>`,
      ].join("");
    }
    const expBar = byId("db-exports-bar");
    if (expBar && s.exports) {
      const shortNames = {
        "biomass_ftir_spectra_manifest.csv": "Manifest CSV ↓",
        "scie_biomass_ftir_observations.csv": "SCIE Obs CSV ↓",
        "scie_biomass_ftir_band_summary.csv": "103 Bands CSV ↓",
        "scie_biomass_ftir_misassignment_audit.csv": "Audit CSV ↓",
        "scie_biomass_ftir_sources.bib": "All BibTeX ↓",
      };
      expBar.innerHTML = s.exports
        .map((ex) => `<a class="small-button" href="${esc(ex.url)}" download="${esc(ex.filename)}">${esc(shortNames[ex.filename] || ex.filename)}</a>`)
        .join("");
    }
  }

  function populateDbFacets(facets) {
    const fill = (id, vals) => {
      const sel = byId(id);
      if (!sel || !vals) return;
      const first = sel.options[0];
      sel.innerHTML = "";
      if (first) sel.appendChild(first);
      vals.forEach((v) => {
        const opt = document.createElement("option");
        opt.value = v;
        opt.textContent = v;
        sel.appendChild(opt);
      });
    };
    fill("db-sp-feedstock", facets.spectra_feedstock_classes);
    fill("db-sp-treatment", facets.spectra_treatment_classes);
    fill("db-sp-mode", facets.spectra_sampling_modes);
    fill("db-ob-feedstock", facets.obs_feedstock_classes);
    fill("db-ob-mode", facets.obs_sampling_modes);
  }

  function switchDbSubtab(sub) {
    v4.dbTab = sub;
    document.querySelectorAll("[data-db-tab]").forEach((btn) => {
      const sel = btn.dataset.dbTab === sub;
      btn.setAttribute("aria-selected", String(sel));
      btn.setAttribute("tabindex", sel ? "0" : "-1");
    });
    ["spectra", "obs", "bands", "mis"].forEach((k) => {
      const el = byId("db-view-" + k);
      if (el) el.hidden = k !== sub;
    });
    if (sub === "obs" && !byId("db-ob-table")?.innerHTML) loadDbObservations(0);
    if (sub === "bands" && !v4.bandsCache) loadDbBands();
    if (sub === "mis" && !v4.misCache) loadDbMisassignments();
  }

  async function loadDbSpectra(offset) {
    const seq = ++v4.spSeq;
    v4.spOffset = Math.max(0, offset);
    const params = new URLSearchParams();
    params.set("limit", String(v4.spLimit));
    params.set("offset", String(v4.spOffset));
    const q = byId("db-sp-q")?.value.trim();
    const fc = byId("db-sp-feedstock")?.value;
    const tr = byId("db-sp-treatment")?.value;
    const md = byId("db-sp-mode")?.value;
    const tmin = byId("db-sp-tmin")?.value.trim();
    const tmax = byId("db-sp-tmax")?.value.trim();
    if (q) params.set("q", q);
    if (fc) params.set("feedstock", fc);
    if (tr) params.set("treatment", tr);
    if (md) params.set("mode", md);
    if (tmin) params.set("temp_min", tmin);
    if (tmax) params.set("temp_max", tmax);

    try {
      const res = await fetchJson("/api/db/spectra?" + params.toString());
      if (seq !== v4.spSeq) return;
      v4Status("");
      v4.spTotal = res.total || 0;
      const isTr = v4.lang === "tr";
      const start = v4.spTotal ? v4.spOffset + 1 : 0;
      const end = Math.min(v4.spTotal, v4.spOffset + (res.items || []).length);
      byId("db-sp-count").textContent = isTr
        ? `${ifmt(start)}–${ifmt(end)} / ${ifmt(v4.spTotal)} spektrum`
        : `Showing ${ifmt(start)}–${ifmt(end)} of ${ifmt(v4.spTotal)} spectra`;
      byId("db-sp-prev").disabled = v4.spOffset <= 0;
      byId("db-sp-next").disabled = v4.spOffset + v4.spLimit >= v4.spTotal;

      const cols = isTr
        ? ["ID", "Örnek Etiketi", "Hammadde", "İşlem / °C", "Optik Mod", "Kaynak", "İşlem"]
        : ["ID", "Sample Label", "Feedstock", "Treatment / °C", "Optical Mode", "Source", "Action"];
      const rows = (res.items || [])
        .map((sp) => {
          const temp = sp.temp_c != null ? ` (${nfmt(sp.temp_c, 0)} °C)` : "";
          return `<tr>
            <td class="mono-cell">${esc(sp.spectrum_id)}</td>
            <td class="wrap-cell"><strong>${esc(sp.sample_label)}</strong></td>
            <td>${esc(sp.feedstock_class)}</td>
            <td>${esc(sp.treatment_class)}${esc(temp)}</td>
            <td class="mono-cell">${esc(sp.sampling_mode)}</td>
            <td>${sp.doi ? `<a class="doi-pill" href="${esc(doiHref(sp.doi))}" target="_blank" rel="noopener">${esc(sp.cite_key)} (${sp.year})</a>` : esc(sp.cite_key)}</td>
            <td>
              <button type="button" class="small-button db-preview-btn" data-preview-sid="${esc(sp.spectrum_id)}">${isTr ? "Önizle" : "Preview"}</button>
              <button type="button" class="primary-button db-interpret-btn" data-interpret-sid="${esc(sp.spectrum_id)}">${isTr ? "1 Tıkla Yorumla" : "1-Click Interpret"}</button>
            </td>
          </tr>`;
        })
        .join("");
      const tbl = byId("db-sp-table");
      tbl.innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${esc(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;

      tbl.querySelectorAll(".db-interpret-btn").forEach((btn) => {
        btn.addEventListener("click", () => {
          const sid = btn.dataset.interpretSid;
          v4.activePresetId = sid;
          v4.lastInputPayload = { spectrum_id: sid };
          renderPresetsBar();
          switchTab("quick");
          runQuickInterpret(v4.lastInputPayload);
        });
      });
      tbl.querySelectorAll(".db-preview-btn").forEach((btn) => {
        btn.addEventListener("click", () => previewDbSpectrum(btn.dataset.previewSid));
      });
    } catch (err) {
      if (seq !== v4.spSeq) return;
      v4Status(err.message || String(err), true);
    }
  }

  async function previewDbSpectrum(sid) {
    const box = byId("db-sp-preview");
    if (!box) return;
    const seq = ++v4.prevSeq;
    const isTr = v4.lang === "tr";
    try {
      const sp = await fetchJson(`/api/db/spectra/${encodeURIComponent(sid)}?points=1&max_points=360`);
      if (seq !== v4.prevSeq) return;
      const pts = (sp.points || []).filter((p) => Array.isArray(p) && Number.isFinite(p[0]) && Number.isFinite(p[1]));
      if (!pts.length) {
        box.hidden = false;
        box.innerHTML = `<div class="db-sp-preview-head"><strong>${esc(sp.spectrum_id)} — ${esc(sp.sample_label)}</strong><button type="button" class="text-button" id="db-prev-close">${isTr ? "Kapat" : "Close"}</button></div><p class="quiet">${isTr ? "Önizlenecek sayısal nokta bulunamadı." : "No numeric spectral points available to preview."}</p>`;
        byId("db-prev-close")?.addEventListener("click", () => { box.hidden = true; });
        return;
      }
      const W = 720;
      const H = 170;
      const L = 44;
      const R = 16;
      const T = 16;
      const B = 28;
      const xs = pts.map((p) => p[0]);
      const ys = pts.map((p) => p[1]);
      const xLo = Math.min(...xs);
      const xHi = Math.max(...xs);
      const yLo = Math.min(...ys);
      const yHi = Math.max(...ys);
      const sx = (x) => W - R - ((x - xLo) / (xHi - xLo || 1)) * (W - L - R);
      const sy = (y) => H - B - ((y - yLo) / (yHi - yLo || 1)) * (H - T - B);
      const path = pts.map((p, i) => (i ? "L" : "M") + sx(p[0]).toFixed(1) + "," + sy(p[1]).toFixed(1)).join(" ");
      box.hidden = false;
      box.innerHTML = `<div class="db-sp-preview-head">
          <strong>${esc(sp.spectrum_id)} — ${esc(sp.sample_label)} (${esc(sp.sampling_mode)}, ${esc(sp.y_mode_orig)})</strong>
          <div>
            <button type="button" class="primary-button" id="db-prev-interpret">${isTr ? "1 Tıkla Yorumla" : "1-Click Interpret"}</button>
            <button type="button" class="text-button" id="db-prev-close">${isTr ? "Kapat" : "Close"}</button>
          </div>
        </div>
        <div class="qi-svg-wrap"><svg viewBox="0 0 ${W} ${H}" role="img" aria-label="Spectrum preview">
          <rect x="0" y="0" width="${W}" height="${H}" fill="#ffffff"/>
          <rect x="${L}" y="${T}" width="${W - L - R}" height="${H - T - B}" fill="#fafcfe" stroke="#d1dce6"/>
          <path d="${path}" stroke="#0f6f66" stroke-width="1.8" fill="none"/>
          <text x="${L + 6}" y="${H - 8}" fill="#52677c" font-size="10">${Math.round(xHi)} cm⁻¹</text>
          <text x="${W - R - 6}" y="${H - 8}" text-anchor="end" fill="#52677c" font-size="10">${Math.round(xLo)} cm⁻¹</text>
        </svg></div>`;
      byId("db-prev-close")?.addEventListener("click", () => { box.hidden = true; });
      byId("db-prev-interpret")?.addEventListener("click", () => {
        v4.lastInputPayload = { spectrum_id: sid };
        switchTab("quick");
        runQuickInterpret(v4.lastInputPayload);
      });
    } catch (err) {
      if (seq !== v4.prevSeq) return;
      v4Status(err.message || String(err), true);
    }
  }

  async function loadDbObservations(offset) {
    const seq = ++v4.obSeq;
    v4.obOffset = Math.max(0, offset);
    const params = new URLSearchParams();
    params.set("limit", String(v4.obLimit));
    params.set("offset", String(v4.obOffset));
    const q = byId("db-ob-q")?.value.trim();
    const wmin = byId("db-ob-wnmin")?.value.trim();
    const wmax = byId("db-ob-wnmax")?.value.trim();
    const fc = byId("db-ob-feedstock")?.value;
    const md = byId("db-ob-mode")?.value;
    if (q) params.set("q", q);
    if (wmin) params.set("wn_min", wmin);
    if (wmax) params.set("wn_max", wmax);
    if (fc) params.set("feedstock", fc);
    if (md) params.set("mode", md);

    try {
      const res = await fetchJson("/api/db/observations?" + params.toString());
      if (seq !== v4.obSeq) return;
      v4Status("");
      v4.obTotal = res.total || 0;
      const isTr = v4.lang === "tr";
      const start = v4.obTotal ? v4.obOffset + 1 : 0;
      const end = Math.min(v4.obTotal, v4.obOffset + (res.items || []).length);
      byId("db-ob-count").textContent = isTr
        ? `${ifmt(start)}–${ifmt(end)} / ${ifmt(v4.obTotal)} aktif-SCIE gözlem`
        : `Showing ${ifmt(start)}–${ifmt(end)} of ${ifmt(v4.obTotal)} active-SCIE observations`;
      byId("db-ob-prev").disabled = v4.obOffset <= 0;
      byId("db-ob-next").disabled = v4.obOffset + v4.obLimit >= v4.obTotal;

      const cols = isTr
        ? ["Bant", "ν̃ (cm⁻¹)", "Mod", "Hammadde", "Birebir SCIE Atama", "Kaynak (DOI)"]
        : ["Band", "ν̃ (cm⁻¹)", "Mode", "Feedstock", "Verbatim SCIE Assignment", "Source (DOI)"];
      const rows = (res.items || [])
        .map((o) => `<tr>
          <td class="mono-cell">${esc(o.canonical_band_id)}</td>
          <td class="mono-cell"><strong>${nfmt(o.reported_wn_cm1, 1)}</strong></td>
          <td class="mono-cell">${esc(o.sampling_mode)}</td>
          <td>${esc(o.feedstock_class)}</td>
          <td class="wrap-cell">${esc(o.assignment_verbatim)}</td>
          <td>${o.doi ? `<a class="doi-pill" href="${esc(doiHref(o.doi))}" target="_blank" rel="noopener">${esc(o.cite_key)} (${o.year})</a>` : esc(o.cite_key)}</td>
        </tr>`)
        .join("");
      byId("db-ob-table").innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${esc(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
    } catch (err) {
      if (seq !== v4.obSeq) return;
      v4Status(err.message || String(err), true);
    }
  }

  async function loadDbBands() {
    try {
      const res = await fetchJson("/api/db/bands");
      v4.bandsCache = res.items || [];
      renderDbBands();
    } catch (err) {
      v4Status(err.message || String(err), true);
    }
  }

  function renderDbBands() {
    const list = v4.bandsCache || [];
    const q = (byId("db-bands-q")?.value || "").trim().toLowerCase();
    const filtered = q
      ? list.filter((b) =>
          [b.band_id, b.constituent, b.name_en, b.name_tr, b.assignment_en, String(b.wn_center)]
            .join(" ")
            .toLowerCase()
            .includes(q)
        )
      : list;
    const isTr = v4.lang === "tr";
    byId("db-bands-count").textContent = `${filtered.length} / ${list.length}`;
    const cols = isTr
      ? ["Bant", "Aralık (cm⁻¹)", "Bileşen", "Ad", "N_obs", "Medyan (Q25–Q75)", "ATR Med.", "KBr Med.", "ATR−KBr Δ"]
      : ["Band", "Range (cm⁻¹)", "Constituent", "Name", "N_obs", "Median (Q25–Q75)", "ATR Med.", "KBr Med.", "ATR−KBr Δ"];
    const rows = filtered
      .map((b) => {
        const dlt = b.atr_minus_kbr_cm1 != null
          ? `<span class="qi-badge ${Math.abs(b.atr_minus_kbr_cm1) >= 6 ? "qi-badge-amber" : "qi-badge-teal"}">${b.atr_minus_kbr_cm1 >= 0 ? "+" : ""}${nfmt(b.atr_minus_kbr_cm1, 1)}</span>`
          : "—";
        const note = isTr ? b.shift_mechanism_note_tr : b.shift_mechanism_note_en;
        return `<tr>
          <td class="mono-cell"><strong>${esc(b.band_id)}</strong></td>
          <td class="mono-cell">${Math.round(b.wn_min)}–${Math.round(b.wn_max)}</td>
          <td>${esc(b.constituent)}</td>
          <td class="wrap-cell">${esc(isTr ? b.name_tr : b.name_en)}${note ? `<div class="quiet">${esc(note)}</div>` : ""}</td>
          <td class="mono-cell">${ifmt(b.n_obs)}</td>
          <td class="mono-cell">${nfmt(b.median_wn, 1)} (${nfmt(b.q25_wn, 0)}–${nfmt(b.q75_wn, 0)})</td>
          <td class="mono-cell">${b.atr_median != null ? nfmt(b.atr_median, 1) + " (n=" + b.atr_n + ")" : "—"}</td>
          <td class="mono-cell">${b.kbr_median != null ? nfmt(b.kbr_median, 1) + " (n=" + b.kbr_n + ")" : "—"}</td>
          <td class="mono-cell">${dlt}</td>
        </tr>`;
      })
      .join("");
    byId("db-bands-table").innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${esc(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
  }

  async function loadDbMisassignments() {
    try {
      const res = await fetchJson("/api/db/misassignments?limit=200");
      v4.misCache = res.items || [];
      renderDbMisassignments();
    } catch (err) {
      v4Status(err.message || String(err), true);
    }
  }

  function renderDbMisassignments() {
    const list = v4.misCache || [];
    const q = (byId("db-mis-q")?.value || "").trim().toLowerCase();
    const filtered = q
      ? list.filter((m) =>
          [m.audit_id, m.rule_code, m.assignment_verbatim, m.reason, m.journal, m.cite_key, String(m.reported_wn_cm1)]
            .join(" ")
            .toLowerCase()
            .includes(q)
        )
      : list;
    const isTr = v4.lang === "tr";
    byId("db-mis-count").textContent = `${filtered.length} / ${list.length}`;
    const cols = isTr
      ? ["ID", "Kural", "ν̃ (cm⁻¹)", "Yayınlanan Hatalı İddia", "Kaynak", "Fiziksel/Kimyasal Neden"]
      : ["ID", "Rule", "ν̃ (cm⁻¹)", "Published Erroneous Claim", "Source", "Physical/Chemical Reason"];
    const rows = filtered
      .map((m) => `<tr>
        <td class="mono-cell"><span class="qi-badge qi-badge-red">${esc(m.audit_id)}</span></td>
        <td class="mono-cell">${esc(m.rule_code)}</td>
        <td class="mono-cell">${nfmt(m.reported_wn_cm1, 1)}</td>
        <td class="wrap-cell"><span class="audit-claim">${esc(m.assignment_verbatim)}</span></td>
        <td>${m.doi ? `<a class="doi-pill" href="${esc(doiHref(m.doi))}" target="_blank" rel="noopener">${esc(m.journal || m.cite_key)} (${m.year || ""})</a>` : esc(m.cite_key || "—")}</td>
        <td class="wrap-cell">${esc(m.reason)}</td>
      </tr>`)
      .join("");
    byId("db-mis-table").innerHTML = `<table><thead><tr>${cols.map((c) => `<th>${esc(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table>`;
  }

  // -------------------------------------------------------------------------
  // Tab 3: Pre-Review FTIR Peak Table Auditor
  // -------------------------------------------------------------------------
  const DEMO_FAULTY_TABLE = [
    "Wavenumber (cm-1),Assignment",
    "3340,O-H stretching vibration of cellulose and lignin",
    "2900,Aliphatic C-H stretching in CH2 and CH3",
    "2360,Alkyne C#C triple bond stretching",
    "2160,Isothiocyanate N=C=S stretching",
    "1735,Native cellulose ester C=O stretching",
    "1425,Aliphatic C-H stretching in CH2",
    "1325,Syringyl ring breathing in pine softwood",
    "1116,Conjugated ester HGS lignin",
    "1030,O-H stretching in pyranose ring",
  ].join("\n");

  async function runTableAudit() {
    const text = byId("aud-input")?.value || "";
    if (!text.trim()) {
      v4Status(v4.lang === "tr" ? "Önce bir pik tablosu yapıştırın veya örnek tablo yükleyin." : "Paste a peak table or load the demo table first.", true);
      return;
    }
    const seq = ++v4.audSeq;
    try {
      const res = await postJson("/api/audit-table", {
        table_text: text,
        feedstock_hint: byId("aud-feedstock")?.value || "",
        sampling_mode: byId("aud-mode")?.value || "unspecified",
      });
      if (seq !== v4.audSeq) return;
      v4.auditResult = res;
      renderAuditResult();
      v4Status("");
    } catch (err) {
      if (seq !== v4.audSeq) return;
      v4Status(err.message || String(err), true);
    }
  }

  function renderAuditResult() {
    const r = v4.auditResult;
    const box = byId("aud-results");
    if (!r || !box) return;
    box.hidden = false;
    const isTr = v4.lang === "tr";

    const statusBadge = r.passed
      ? `<span class="qi-badge qi-badge-teal">✓ ${isTr ? "Kritik Hata Bulunmadı" : "No Critical Errors Found"}</span>`
      : `<span class="qi-badge qi-badge-red">✗ ${r.error_count} ${isTr ? "Hata Tespit Edildi" : "Errors Flagged"}</span>`;

    const kpis = `<div class="aud-kpi-row">
      <div class="qi-kpi-box"><span>${isTr ? "Durum" : "Status"}</span><strong>${r.passed ? "PASS" : "FLAGGED"}</strong><small>${statusBadge}</small></div>
      <div class="qi-kpi-box"><span>${isTr ? "Okunan Satır" : "Rows Parsed"}</span><strong>${ifmt(r.rows_parsed)}</strong><small>CSV/TSV/MD</small></div>
      <div class="qi-kpi-box"><span>${isTr ? "Yüksek Önem" : "High Severity"}</span><strong>${ifmt(r.high_severity_count)}</strong><small>${isTr ? "Toplam hata:" : "Total:"} ${ifmt(r.error_count)}</small></div>
      <div class="qi-kpi-box"><span>${isTr ? "0/5 Yuvarlama %" : "0/5 Rounding %"}</span><strong>${nfmt(r.terminal_digit_05_pct, 1)}%</strong><small>${isTr ? "Ham cihaz ~%20" : "Raw instrument ~20%"}</small></div>
      <div class="qi-kpi-box"><span>${isTr ? "Kör Mod İpucu" : "Blind Mode Hint"}</span><strong>${esc(r.blind_table_modality_hint)}</strong><small>${isTr ? "Yalnızca pik tablosundan" : "From peak table alone"}</small></div>
    </div>`;

    const warns = (r.table_warnings || [])
      .map((w) => `<div class="qi-warning-banner">⚠ <strong>${esc(w.code)}:</strong> ${esc(isTr ? w.message_tr : w.message_en)}</div>`)
      .join("");

    let flagsHtml = "";
    if (r.flags && r.flags.length) {
      const cols = isTr
        ? ["Satır", "ν̃ (cm⁻¹)", "Önem", "Kural", "Tablodaki Atama", "Fiziksel / Kimyasal Düzeltme"]
        : ["Row", "ν̃ (cm⁻¹)", "Severity", "Rule", "Tabulated Assignment", "Physical / Chemical Correction"];
      const rows = r.flags
        .map((f) => {
          const sevCls = f.severity === "high" ? "qi-badge-red" : "qi-badge-amber";
          return `<tr>
            <td class="mono-cell">${f.row}</td>
            <td class="mono-cell"><strong>${nfmt(f.wn_cm1, 1)}</strong></td>
            <td><span class="qi-badge ${sevCls}">${esc(f.severity)}</span></td>
            <td class="mono-cell">${esc(f.code)}</td>
            <td class="wrap-cell"><span class="audit-claim">${esc(f.assignment)}</span></td>
            <td class="wrap-cell">${esc(isTr ? f.message_tr : f.message_en)}</td>
          </tr>`;
        })
        .join("");
      flagsHtml = `<div class="table-scroll"><table><thead><tr>${cols.map((c) => `<th>${esc(c)}</th>`).join("")}</tr></thead><tbody>${rows}</tbody></table></div>`;
    }

    box.innerHTML = kpis + warns + flagsHtml;
  }

  // -------------------------------------------------------------------------
  // Exports & Bridge to Advanced Lab
  // -------------------------------------------------------------------------
  function wireExportsAndBridge() {
    byId("qi-copy-md")?.addEventListener("click", async () => {
      if (!v4.quickResult) return;
      const md = v4.lang === "tr"
        ? v4.quickResult.exports.report_markdown_tr
        : v4.quickResult.exports.report_markdown_en;
      try {
        if (navigator.clipboard && navigator.clipboard.writeText) {
          await navigator.clipboard.writeText(md);
          v4Status(v4.lang === "tr" ? "Markdown rapor panoya kopyalandı." : "Markdown report copied to clipboard.");
        } else {
          downloadFile(md, "EZFTIR_Quick_Report.md", "text/markdown;charset=utf-8");
        }
      } catch (_) {
        downloadFile(md, "EZFTIR_Quick_Report.md", "text/markdown;charset=utf-8");
      }
    });

    byId("qi-dl-csv")?.addEventListener("click", () => {
      if (!v4.quickResult) return;
      const nm = (v4.quickResult.input_summary.label || "spectrum").replace(/[^a-zA-Z0-9_-]/g, "_").slice(0, 48);
      downloadFile(v4.quickResult.exports.peaks_csv, nm + "_peaks_scie.csv", "text/csv;charset=utf-8");
    });

    byId("qi-dl-bib")?.addEventListener("click", () => {
      if (!v4.quickResult) return;
      const nm = (v4.quickResult.input_summary.label || "spectrum").replace(/[^a-zA-Z0-9_-]/g, "_").slice(0, 48);
      downloadFile(v4.quickResult.exports.bibtex_ascii, nm + "_references.bib", "application/x-bibtex;charset=ascii");
    });

    byId("qi-dl-jdx")?.addEventListener("click", () => {
      if (!v4.quickResult || !v4.quickResult.exports?.jcamp_dx) return;
      const nm = (v4.quickResult.input_summary.label || "spectrum").replace(/[^a-zA-Z0-9_-]/g, "_").slice(0, 48);
      downloadFile(v4.quickResult.exports.jcamp_dx, nm + ".jdx", "chemical/x-jcamp-dx;charset=utf-8");
    });

    byId("qi-dl-json")?.addEventListener("click", () => {
      if (!v4.quickResult) return;
      const nm = (v4.quickResult.input_summary.label || "spectrum").replace(/[^a-zA-Z0-9_-]/g, "_").slice(0, 48);
      downloadFile(JSON.stringify(v4.quickResult, null, 2), nm + "_quick_report.json", "application/json;charset=utf-8");
    });

    const openAdvBtn = byId("qi-open-adv");
    openAdvBtn?.addEventListener("click", async () => {
      const r = v4.quickResult;
      if (!r) return;
      if (typeof setSource !== "function" || typeof runAnalysis !== "function") {
        switchTab("advanced");
        return;
      }
      const isTr = v4.lang === "tr";
      openAdvBtn.disabled = true;
      v4Status(isTr ? "Tam çözünürlüklü ham spektrum Gelişmiş Lab'a aktarılıyor…" : "Transferring full-resolution spectrum to Advanced Lab…");
      try {
        let series = null;
        const sid = r.input_summary?.spectrum_id;
        if (sid) {
          const sp = await fetchJson(`/api/db/spectra/${encodeURIComponent(sid)}?points=1&full=1`);
          const fullPts = Array.isArray(sp.lab_points) && sp.lab_points.length >= 5 ? sp.lab_points : (sp.points || []);
          if (fullPts.length < 5) throw new Error(isTr ? "Tam çözünürlüklü veri noktaları alınamadı." : "Could not load full-resolution spectrum points.");
          const labYMode = sp.lab_y_mode || sp.y_mode_orig || "absorbance";
          const notes = [];
          if (sp.notes) notes.push(String(sp.notes));
          if (sp.lab_note) notes.push(String(sp.lab_note));
          const pSha = !sp.lab_note && /^[0-9a-f]{64}$/.test(String(sp.point_sha256 || "")) ? sp.point_sha256 : null;
          series = {
            id: sp.spectrum_id,
            label: sp.sample_label || r.input_summary.label || sp.spectrum_id,
            source_label: "EZFTIR DB · " + (sp.cite_key || "Open Access"),
            filename: sp.original_filename || (sp.spectrum_id + ".csv"),
            sheet: "QuickInterpret",
            row_range: [1, fullPts.length],
            source_columns: { x: "A", y: "B" },
            source_units: { x: "cm-1", y: labYMode },
            points: fullPts,
            point_sha256: pSha,
            doi: sp.doi || null,
            license: sp.license || null,
            notes,
            conditions: {
              sampling_mode: r.input_summary.sampling_mode_used || sp.sampling_mode || "unspecified",
              feedstock_class: sp.feedstock_class || "",
              treatment_class: sp.treatment_class || "",
            },
          };
        } else if (v4.lastInputPayload && (v4.lastInputPayload.content_base64 || v4.lastInputPayload.text)) {
          const parsed = await postJson("/api/quick-parse", v4.lastInputPayload);
          const fullPts = parsed.points || [];
          if (fullPts.length < 5) throw new Error(isTr ? "Dosya noktaları aktarılamadı." : "Could not parse uploaded spectrum points.");
          const notes = Array.isArray(parsed.notes) ? parsed.notes.map(String) : [];
          const pSha = /^[0-9a-f]{64}$/.test(String(parsed.point_sha256 || "")) ? parsed.point_sha256 : null;
          series = {
            id: parsed.id || "quick-upload-1",
            label: parsed.label || r.input_summary.label || "Uploaded Spectrum",
            source_label: "EZFTIR Quick Interpret (" + (parsed.format || "upload") + ")",
            filename: parsed.filename || r.input_summary.filename || "upload.csv",
            sheet: "QuickInterpret",
            row_range: [1, fullPts.length],
            source_columns: { x: "A", y: "B" },
            source_units: { x: "cm-1", y: parsed.y_mode || "absorbance" },
            points: fullPts,
            point_sha256: pSha,
            doi: null,
            license: null,
            notes,
            conditions: { sampling_mode: r.input_summary.sampling_mode_used || "unspecified" },
          };
        } else {
          const pts = Array.isArray(v4.lastInputPayload?.points) && v4.lastInputPayload.points.length >= 5
            ? v4.lastInputPayload.points
            : (r.plot_curve_abs || []);
          if (pts.length < 5) throw new Error(isTr ? "Aktarılacak spektrum noktası yok." : "No spectrum points available to transfer.");
          series = {
            id: "quick-1",
            label: r.input_summary.label || "Quick Spectrum",
            source_label: "EZFTIR Quick Interpret",
            filename: r.input_summary.filename || "quick.csv",
            sheet: "QuickInterpret",
            row_range: [1, pts.length],
            source_columns: { x: "A", y: "B" },
            source_units: { x: "cm-1", y: "absorbance" },
            points: pts,
            point_sha256: null,
            doi: null,
            license: null,
            notes: Array.isArray(r.input_summary.notes) ? r.input_summary.notes.map(String) : [],
            conditions: { sampling_mode: r.input_summary.sampling_mode_used || "unspecified" },
          };
        }
        setSource({
          id: "quick_bridge",
          label: series.label,
          doi: series.doi || null,
          license: series.license || null,
          series: [series],
        });
        // Carry over Quick Interpret's scale, QR window, KB profile, and sampling hint so Lab matches immediately
        const targetYSel = byId("ctrl-target-y");
        if (targetYSel && series.source_units?.y && series.source_units.y !== "absorbance") {
          targetYSel.value = "absorbance";
        }
        const winSel = byId("ctrl-window");
        const qiWin = String(r.input_summary?.analysis_window || 1);
        if (winSel && Array.from(winSel.options || []).some((o) => o.value === qiWin)) {
          winSel.value = qiWin;
        }
        const profSel = byId("ctrl-kb-profile");
        const qiProf = r.input_summary?.profile_used || "";
        if (profSel && qiProf && Array.from(profSel.options || []).some((o) => o.value === qiProf)) {
          profSel.value = qiProf;
        }
        const modeSel = byId("ctrl-sampling-mode");
        const qiHint = r.input_summary?.kb_sampling_mode_hint || "";
        if (modeSel && qiHint && Array.from(modeSel.options || []).some((o) => o.value === qiHint)) {
          modeSel.value = qiHint;
        }
        const distEl = byId("ctrl-min-dist");
        if (distEl) distEl.value = "12";
        const maxPkEl = byId("ctrl-max-peaks");
        if (maxPkEl) maxPkEl.value = "28";
        if (typeof setResolveTiedPlateaus === "function") setResolveTiedPlateaus(true);
        if (typeof syncControlVisibility === "function") syncControlVisibility();
        switchTab("advanced");
        v4Status("");
        await runAnalysis();
      } catch (err) {
        v4Status(err.message || String(err), true);
      } finally {
        openAdvBtn.disabled = false;
      }
    });
  }

  // -------------------------------------------------------------------------
  // Event Wiring & Boot
  // -------------------------------------------------------------------------
  async function bootV04() {
    v4.lang = document.documentElement?.lang === "en" ? "en" : "tr";

    // Nav tabs & keyboard tablist navigation
    document.querySelectorAll(".v04-nav-btn").forEach((btn) => {
      btn.addEventListener("click", () => switchTab(btn.dataset.v04Tab));
    });
    wireTablistKeyboard(".v04-nav", ".v04-nav-btn", (btn) => switchTab(btn.dataset.v04Tab));

    // Quick Interpret file drop & input
    const drop = byId("qi-drop-zone");
    const fin = byId("qi-file-input");
    if (fin) {
      fin.addEventListener("change", (ev) => {
        const f = ev.target.files?.[0];
        if (f) handleQuickFileUpload(f);
        ev.target.value = "";
      });
    }
    if (drop) {
      ["dragenter", "dragover"].forEach((ev) => {
        drop.addEventListener(ev, (e) => {
          e.preventDefault();
          drop.classList.add("dragging");
        });
      });
      ["dragleave", "drop"].forEach((ev) => {
        drop.addEventListener(ev, (e) => {
          e.preventDefault();
          drop.classList.remove("dragging");
        });
      });
      drop.addEventListener("drop", (e) => {
        const f = e.dataTransfer?.files?.[0];
        if (f) handleQuickFileUpload(f);
      });
    }

    byId("qi-run-btn")?.addEventListener("click", () => {
      if (v4.lastInputPayload) runQuickInterpret(v4.lastInputPayload);
    });
    byId("qi-toggle-fresnel")?.addEventListener("change", () => drawQuickSpectrum());
    byId("qi-clear-overlay")?.addEventListener("click", () => {
      v4.overlayMatchId = null;
      byId("qi-clear-overlay").hidden = true;
      renderMatchesGrid();
      drawQuickSpectrum();
    });
    document.querySelectorAll(".qi-zoom-btn").forEach((btn) => {
      btn.addEventListener("click", () => {
        v4.qiZoom = btn.dataset.qiZoom || "full";
        document.querySelectorAll(".qi-zoom-btn").forEach((b) => {
          b.setAttribute("aria-pressed", String(b === btn));
        });
        drawQuickSpectrum();
      });
    });

    // DB Explorer controls
    document.querySelectorAll("[data-db-tab]").forEach((btn) => {
      btn.addEventListener("click", () => switchDbSubtab(btn.dataset.dbTab));
    });
    wireTablistKeyboard(".db-subtabs", "[data-db-tab]", (btn) => switchDbSubtab(btn.dataset.dbTab));
    byId("db-spectra-form")?.addEventListener("submit", (e) => {
      e.preventDefault();
      loadDbSpectra(0);
    });
    byId("db-sp-prev")?.addEventListener("click", () => loadDbSpectra(v4.spOffset - v4.spLimit));
    byId("db-sp-next")?.addEventListener("click", () => loadDbSpectra(v4.spOffset + v4.spLimit));
    byId("db-obs-form")?.addEventListener("submit", (e) => {
      e.preventDefault();
      loadDbObservations(0);
    });
    byId("db-ob-prev")?.addEventListener("click", () => loadDbObservations(v4.obOffset - v4.obLimit));
    byId("db-ob-next")?.addEventListener("click", () => loadDbObservations(v4.obOffset + v4.obLimit));
    byId("db-bands-q")?.addEventListener("input", () => renderDbBands());
    byId("db-mis-q")?.addEventListener("input", () => renderDbMisassignments());

    // Table Auditor controls
    byId("aud-demo-btn")?.addEventListener("click", () => {
      const ta = byId("aud-input");
      if (ta) ta.value = DEMO_FAULTY_TABLE;
      const fc = byId("aud-feedstock");
      if (fc) fc.value = "softwood";
      const md = byId("aud-mode");
      if (md) md.value = "unspecified";
      runTableAudit();
    });
    byId("aud-form")?.addEventListener("submit", (e) => {
      e.preventDefault();
      runTableAudit();
    });

    wireExportsAndBridge();

    // Load presets, KB profiles (reuse app.js meta if loaded), and simplex cloud in parallel
    try {
      const [prData, kbMeta, cloudData] = await Promise.all([
        fetchJson("/api/presets"),
        window.__EZFTIR_KB_META ? Promise.resolve(window.__EZFTIR_KB_META) : fetchJson("/api/kb/meta").catch(() => null),
        fetchJson("/api/db/simplex-cloud").catch(() => null),
      ]);
      v4.presets = prData.presets || [];
      v4.simplexCloud = cloudData?.items || [];
      v4.kbProfiles = kbMeta?.profiles || [];
      renderQuickProfilesDropdown();

      renderPresetsBar();
      // Auto-load Preset 1 (Avicel Cellulose ATR .SPA) so the user immediately sees live spectrum + 2,238-point simplex
      if (v4.presets.length) {
        const firstId = v4.presets[0].spectrum_id;
        v4.activePresetId = firstId;
        v4.lastInputPayload = { spectrum_id: firstId };
        renderPresetsBar();
        await runQuickInterpret(v4.lastInputPayload);
      }
    } catch (err) {
      v4Status(err.message || String(err), true);
    }
  }

  window.EZFTIR_V04 = {
    switchTab,
    onLanguageChange(lang) {
      v4.lang = lang === "en" ? "en" : "tr";
      renderQuickProfilesDropdown();
      renderPresetsBar();
      if (v4.quickResult) renderQuickResults();
      if (v4.dbSummary) {
        renderDbHeader();
        if (v4.activeTab === "db" && v4.dbTab === "spectra") loadDbSpectra(v4.spOffset);
        if (v4.activeTab === "db" && v4.dbTab === "obs") loadDbObservations(v4.obOffset);
      }
      if (v4.bandsCache) renderDbBands();
      if (v4.misCache) renderDbMisassignments();
      if (v4.auditResult) renderAuditResult();
    },
  };

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", bootV04);
  } else {
    bootV04();
  }
})();
