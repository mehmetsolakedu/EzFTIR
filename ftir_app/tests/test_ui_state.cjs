"use strict";

// State-machine regression suite: executes real app.js handlers in a Node VM
// with minimal DOM and deferred API promises (same discipline as OneShot TGA).
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const assert = require("node:assert/strict");
const crypto = require("node:crypto");

const appPath = path.resolve(process.argv[2] || path.join(__dirname, "../static/app.js"));
const i18nPath = path.resolve(path.join(path.dirname(appPath), "i18n.js"));
const resultPath = process.argv[3] ? path.resolve(process.argv[3]) : null;

const originalCode = fs.readFileSync(appPath, "utf8");
const i18nCode = fs.readFileSync(i18nPath, "utf8");
const appHash = crypto.createHash("sha256").update(originalCode).digest("hex");
assert.match(originalCode, /init\(\);\s*$/, "Expected single terminal init() call");
const code = originalCode.replace(/init\(\);\s*$/, "");

function fixture(id) {
  return {
    id,
    label: id,
    series: [
      {
        id: `${id}-1`,
        label: id,
        source_label: id,
        filename: `${id}.csv`,
        sheet: "CSV",
        row_range: [2, 6],
        source_columns: { x: "A", y: "B" },
        source_units: { x: "cm-1", y: "absorbance" },
        points: [[4000, 0.1], [3000, 0.4], [2000, 0.7], [1500, 0.3], [1000, 0.1]],
        notes: [],
        conditions: {},
      },
    ],
  };
}

function harness() {
  const nodes = new Map();
  const defaults = {
    "ctrl-target-y": "source",
    "ctrl-baseline": "none",
    "ctrl-asls-loglam": "6.0",
    "ctrl-asls-p": "0.01",
    "ctrl-asls-iter": "15",
    "ctrl-window": "1",
    "ctrl-poly-order": "2",
    "ctrl-min-dist": "10",
    "ctrl-max-peaks": "25",
    "ctrl-kb-profile": "raw_lignocellulosic_general",
    "ctrl-kb-tol": "12",
    "ctrl-sampling-mode": "unspecified",
    "import-delimiter": "auto",
  };
  function node(id) {
    if (!nodes.has(id)) {
      nodes.set(id, {
        id,
        value: defaults[id] ?? "",
        checked:
          id === "invert-x" ||
          id === "show-raw" ||
          id === "show-baseline" ||
          id === "show-peaks" ||
          id === "ctrl-kb-enabled",
        handlers: {},
        disabled: false,
        hidden: false,
        dataset: {},
        classList: { toggle() {}, add() {}, remove() {} },
        textContent: "",
        innerHTML: "",
        className: "",
        addEventListener(event, handler) {
          this.handlers[event] = handler;
        },
        replaceChildren(...children) {
          this.children = children;
          if (id === "map-sheet" || id === "series-select") {
            this.value = children[0]?.value ?? "";
          }
        },
        setAttribute(k, v) {
          this.attrs[k] = String(v);
        },
        getAttribute(k) {
          return this.attrs[k];
        },
        attrs: {},
        querySelectorAll() {
          return [];
        },
      });
    }
    return nodes.get(id);
  }

  const pending = [];
  const renders = [];
  const win = { addEventListener() {} };
  const context = vm.createContext({
    document: {
      documentElement: { lang: "tr" },
      getElementById: node,
      querySelectorAll: () => [],
      createElement: () => node(`gen-${nodes.size}`),
      body: { classList: { toggle() {} } },
    },
    window: win,
    console,
    Blob,
    URL,
    setTimeout,
    testAPI: (url, options = {}) =>
      new Promise((resolve, reject) => {
        pending.push({ url, options, resolve, reject });
      }),
    recordRender: (v) => renders.push(JSON.parse(JSON.stringify(v))),
  });
  vm.runInContext(i18nCode, context, { filename: i18nPath });
  vm.runInContext(code, context, { filename: appPath });
  vm.runInContext(
    `api = testAPI;
     render = () => recordRender({
       lang: state.lang,
       source: state.source?.id,
       result: state.result?.marker,
       baseline: state.result?.method?.baseline_method,
     });`,
    context
  );
  return {
    node,
    pending,
    renders,
    run: (src) => vm.runInContext(src, context),
    snapshot: () =>
      JSON.parse(
        vm.runInContext(
          `JSON.stringify({
            lang: state.lang,
            source: state.source?.id,
            result: state.result?.marker,
            busy: state.busy,
            mapping: state.mapping?.filename,
          })`,
          context
        )
      ),
    select: (id) => vm.runInContext(`setSource(${JSON.stringify(fixture(id))})`, context),
    submit: (id) => node(id).handlers.submit({ preventDefault() {} }),
  };
}

const tick = () => new Promise((resolve) => setImmediate(resolve));

async function completeSource(h, id, pendingIdx, marker) {
  h.pending[pendingIdx].resolve(fixture(id));
  await tick();
  const analysis = h.pending.at(-1);
  assert.equal(analysis.url, "/api/analyze");
  analysis.resolve({ marker, method: { baseline_method: "none" } });
}

async function importUnknown(h, filename, sheets = [{ name: "CSV", rows: 6, preview: [[1, "wn", "A"], [2, 4000, 0.1]] }]) {
  const req = h.run(`importFile({name:${JSON.stringify(filename)}})`);
  h.pending.at(-1).resolve({ kind: "mapping", filename, workbook_id: filename, sheets });
  await req;
  assert.equal(h.node("mapping-panel").hidden, false);
}

const checks = [];
async function check(name, fn) {
  try {
    const evidence = await fn();
    checks.push({ name, passed: true, evidence });
  } catch (error) {
    checks.push({ name, passed: false, error: error.stack });
  }
}

(async () => {
  await check("latest_baseline_wins_under_out_of_order_responses", async () => {
    const h = harness();
    h.select("S");
    h.node("ctrl-baseline").value = "linear";
    const oldReq = h.run("runAnalysis()");
    h.node("ctrl-baseline").value = "asls";
    const newReq = h.run("runAnalysis()");
    h.pending[1].resolve({ marker: "asls", method: { baseline_method: "asls" } });
    await newReq;
    h.pending[0].resolve({ marker: "linear", method: { baseline_method: "linear" } });
    await oldReq;
    assert.equal(h.snapshot().result, "asls");
    assert.deepEqual(h.renders.map((r) => r.result), ["asls"]);
    return h.snapshot();
  });

  await check("stale_error_cannot_clear_active_busy_or_result", async () => {
    const h = harness();
    h.select("S");
    const oldReq = h.run("runAnalysis()");
    const curReq = h.run("runAnalysis()");
    h.pending[0].reject(new Error("stale failure"));
    await oldReq;
    assert.equal(h.snapshot().busy, true);
    assert.equal(h.node("status").textContent, "");
    h.pending[1].resolve({ marker: "fresh", method: { baseline_method: "none" } });
    await curReq;
    assert.equal(h.snapshot().result, "fresh");
    assert.equal(h.snapshot().busy, false);
    return h.snapshot();
  });

  await check("mapping_requires_explicit_units_and_never_inherits_across_files", async () => {
    const h = harness();
    await importUnknown(h, "first.csv");
    h.node("map-x-unit").value = "cm-1";
    h.node("map-y-mode").value = "absorbance";
    h.node("map-sample").value = "Pine wood";

    await importUnknown(h, "second.csv");
    assert.equal(h.node("map-x-unit").value, "");
    assert.equal(h.node("map-y-mode").value, "");
    assert.equal(h.node("map-sample").value, "");

    // Submitting without units must fail client-side before sending /api/map
    const beforeCount = h.pending.length;
    await h.submit("mapping-form");
    assert.equal(h.pending.length, beforeCount);
    assert.equal(h.node("status").className, "error");
    return { inherited_units_cleared: true, blocked_missing_units: true };
  });

  await check("stale_source_import_cannot_override_newer_source", async () => {
    const h = harness();
    h.select("init");
    const oldImp = h.run('importFile({name:"old.csv"})');
    const newSrc = h.run('loadSource("B")');
    await completeSource(h, "B", 1, "B-done");
    await newSrc;
    h.pending[0].resolve({ kind: "source", source: fixture("old-file") });
    await oldImp;
    assert.equal(h.snapshot().source, "B");
    assert.equal(h.snapshot().result, "B-done");
    return h.snapshot();
  });

  await check("bilingual_toggle_updates_state_and_rerenders_cleanly", async () => {
    const h = harness();
    h.select("S");
    const req = h.run("runAnalysis()");
    h.pending[0].resolve({ marker: "ok", method: { baseline_method: "none" } });
    await req;
    assert.equal(h.node("status").textContent, "");
    assert.match(h.node("run-source").textContent, /Sayfa: CSV · Satır: 2–6/);
    h.run('applyLanguage("en")');
    assert.equal(h.snapshot().lang, "en");
    assert.equal(h.node("status").textContent, "", "Language toggle must never resurrect stale loading text");
    assert.match(h.node("run-source").textContent, /Sheet: CSV · Rows: 2–6/);
    h.run('applyLanguage("tr")');
    assert.equal(h.snapshot().lang, "tr");
    assert.equal(h.node("status").textContent, "");
    assert.match(h.node("run-source").textContent, /Sayfa: CSV · Satır: 2–6/);
    return { langs_verified: ["tr", "en", "tr"] };
  });

  await check("csv_cell_neutralizes_formula_injection_only_on_strings", async () => {
    const h = harness();
    assert.equal(h.run('csvCell("=SUM(A1:A5)")'), "'=SUM(A1:A5)");
    assert.equal(h.run('csvCell(-12.34)'), "-12.34");
    assert.equal(h.run('csvCell("+cmd")'), "'+cmd");
    assert.equal(h.run('csvCell("@lignin,band")'), "\"'@lignin,band\"");
    return { formula_neutralized: true, negative_number_preserved: true };
  });

  await check("kb_profile_and_sampling_params_sent_and_latest_wins", async () => {
    const h = harness();
    h.select("BIO");
    h.node("ctrl-kb-profile").value = "wood_softwood_G";
    h.node("ctrl-sampling-mode").value = "kbr_transmission";
    const req1 = h.run("runAnalysis()");
    const body1 = JSON.parse(h.pending[0].options.body);
    assert.equal(body1.kb_profile, "wood_softwood_G");
    assert.equal(body1.sampling_mode_hint, "kbr_transmission");
    assert.equal(body1.kb_enabled, true);

    h.node("ctrl-kb-profile").value = "pyrolysis_biochar_ash";
    h.node("ctrl-kb-d2").checked = true;
    const req2 = h.run("runAnalysis()");
    const body2 = JSON.parse(h.pending[1].options.body);
    assert.equal(body2.kb_profile, "pyrolysis_biochar_ash");
    assert.equal(body2.detect_d2_shoulders, true);

    h.pending[1].resolve({ marker: "biochar", method: { baseline_method: "none" } });
    await req2;
    h.pending[0].resolve({ marker: "softwood", method: { baseline_method: "none" } });
    await req1;
    assert.equal(h.snapshot().result, "biochar");
    return { latest_kb_profile_won: true, d2_flag_forwarded: true };
  });

  await check("reset_defaults_harmonizes_asls_lambda_and_kb_settings", async () => {
    const h = harness();
    h.node("ctrl-kb-profile").value = "pyrolysis_biochar_ash";
    h.node("ctrl-kb-d2").checked = true;
    h.node("ctrl-asls-loglam").value = "8.0";
    h.run("resetControlsToDefaults()");
    const cfg = h.run("currentSettings()");
    assert.equal(cfg.asls_lambda, 1e6);
    assert.equal(cfg.kb_enabled, true);
    assert.equal(cfg.kb_profile, "raw_lignocellulosic_general");
    assert.equal(cfg.kb_tolerance_cm1, 12);
    assert.equal(cfg.sampling_mode_hint, "unspecified");
    assert.equal(cfg.detect_d2_shoulders, false);
    return { harmonized_asls_lambda: cfg.asls_lambda, kb_profile: cfg.kb_profile };
  });

  await check("doi_url_preserves_slash_and_project_reopen_clears_stale_inputs", async () => {
    const h = harness();
    assert.equal(h.run('_doiURL("10.1038/nprot.2014.110")'), "https://doi.org/10.1038/nprot.2014.110");
    assert.equal(
      h.run('_doiURL("10.1002/(SICI)1097-4628(19990321)71:12<1969::AID-APP6>3.0.CO;2-D")'),
      "https://doi.org/10.1002/(SICI)1097-4628(19990321)71%3A12%3C1969%3A%3AAID-APP6%3E3.0.CO%3B2-D"
    );

    // Pre-populate stale zoom/band values, then reopen a project with zoom=null & band_window=null
    h.node("zoom-low").value = "800";
    h.node("zoom-high").value = "1800";
    h.node("band-low").value = "1480";
    h.node("band-high").value = "1540";
    h.node("band-result").textContent = "stale band";

    const fakeFile = {
      name: "v1_project.json",
      text: async () => JSON.stringify({ kind: "ezftir-project", schema_version: 1 }),
    };
    const reopenProm = h.node("project-input").handlers.change({ target: { files: [fakeFile], value: "v1.json" } });
    await tick();
    assert.equal(h.pending[0].url, "/api/project/validate");
    h.pending[0].resolve({
      kind: "ezftir-project",
      schema_version: 2,
      series_list: fixture("MIGRATED").series,
      settings: {
        target_y_mode: "source",
        baseline_method: "rubberband",
        asls_lambda: 1e6,
        asls_p: 0.01,
        asls_max_iter: 15,
        window: 5,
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
      },
    });
    await tick();
    assert.equal(h.pending[1].url, "/api/analyze");
    h.pending[1].resolve({ marker: "migrated-v2", method: { baseline_method: "rubberband" } });
    await reopenProm;
    assert.equal(h.node("zoom-low").value, "");
    assert.equal(h.node("zoom-high").value, "");
    assert.equal(h.node("band-low").value, "");
    assert.equal(h.node("band-high").value, "");
    assert.equal(h.node("band-result").textContent, "");
    assert.equal(h.snapshot().result, "migrated-v2");
    return { canonical_doi_url: true, stale_inputs_cleared_on_reopen: true };
  });

  await check("encyclopedia_constituents_localized_in_tr_and_en_with_filter_persistence", async () => {
    const h = harness();
    const kbPath = path.resolve(path.dirname(appPath), "../data/biomass_ftir_kb.json");
    const kb = JSON.parse(fs.readFileSync(kbPath, "utf8"));
    const constituents = Array.from(new Set(kb.bands.map((b) => b.constituent))).sort();
    assert.equal(constituents.length, 29, "Expected all 29 KB constituent classes");

    // Verify 100% explicit i18n coverage (all 29 KB classes + artifact) in both TR and EN
    for (const slug of [...constituents, "artifact"]) {
      const trLabel = h.run(`_constituentLabel(${JSON.stringify(slug)}, "tr")`);
      const enLabel = h.run(`_constituentLabel(${JSON.stringify(slug)}, "en")`);
      assert.equal(h.run(`Object.prototype.hasOwnProperty.call(window.EZFTIR_I18N.STRINGS.tr, ${JSON.stringify("kb.const." + slug)})`), true, `Missing TR label for ${slug}`);
      assert.equal(h.run(`Object.prototype.hasOwnProperty.call(window.EZFTIR_I18N.STRINGS.en, ${JSON.stringify("kb.const." + slug)})`), true, `Missing EN label for ${slug}`);
      assert.ok(trLabel && !trLabel.includes("_") && !trLabel.startsWith("kb.const."), `Bad TR label for ${slug}: ${trLabel}`);
      assert.ok(enLabel && !enLabel.includes("_") && !enLabel.startsWith("kb.const."), `Bad EN label for ${slug}: ${enLabel}`);
      assert.notEqual(trLabel, slug.replace(/_/g, " "), `Raw slug leaked in TR for ${slug}`);
      assert.notEqual(enLabel, slug.replace(/_/g, " "), `Raw slug leaked in EN for ${slug}`);
    }

    // Spot-check key domain translations & edge-case fallbacks
    assert.equal(h.run('_constituentLabel("mineral_ash", "tr")'), "Mineral / Kül");
    assert.equal(h.run('_constituentLabel("mineral_ash", "en")'), "Mineral / Ash");
    assert.equal(h.run('_constituentLabel("cellulose_lignin", "tr")'), "Selüloz / Lignin");
    assert.equal(h.run('_constituentLabel("cellulose_lignin", "en")'), "Cellulose / Lignin");
    assert.equal(h.run('_constituentLabel("lignin_G", "tr")'), "Lignin (G · Guaiasil)");
    assert.equal(h.run('_constituentLabel("lignin_G", "en")'), "Lignin (G · Guaiacyl)");
    assert.equal(h.run('_constituentLabel("wax_lipid", "tr")'), "Mum / Lipit");
    assert.equal(h.run('_constituentLabel("wax_lipid", "en")'), "Wax / Lipid");
    assert.equal(h.run('_constituentLabel("extractive_char", "tr")'), "Ekstraktif / Kömür");
    assert.equal(h.run('_constituentLabel("extractive_char", "en")'), "Extractive / Char");
    assert.equal(h.run('_constituentLabel("artifact", "tr")'), "Artefakt");
    assert.equal(h.run('_constituentLabel("artifact", "en")'), "Artifact");
    assert.equal(h.run('_constituentLabel("")'), "—");
    assert.equal(h.run('_constituentLabel(null)'), "—");
    assert.equal(h.run('_constituentLabel("future_silica_H", "tr")'), "Future / Silica / H");
    assert.equal(h.run('_constituentLabel("toString", "en")'), "Tostring");

    // Mount real KB catalog subset into state and verify dropdown + encyclopedia table across TR <-> EN
    const sampleBands = kb.bands.filter((b) => ["BIO01", "BIO02", "BIO25", "BIO32", "BIO39"].includes(b.id));
    const sampleArtifacts = kb.artifacts.filter((a) => ["ART01_CO2_ASYM", "ART04_ATR_CUTOFF"].includes(a.id));
    const catalogPayload = {
      profiles: kb.profiles,
      constituents,
      bands: sampleBands,
      artifacts: sampleArtifacts,
      misassignment_audit: kb.misassignment_audit.slice(0, 5),
      sources: kb.sources,
    };
    h.run(`state.kbCatalog = ${JSON.stringify(catalogPayload)};`);
    h.run('applyLanguage("tr")');

    const constSel = h.node("kb-enc-constituent");
    const profSel = h.node("kb-enc-profile");
    assert.equal(profSel.getAttribute("aria-label"), "Biyokütle profil filtresi");
    assert.equal(constSel.getAttribute("aria-label"), "Bileşen sınıfı filtresi");
    assert.equal(constSel.children.length, 30, "All option + 29 constituent options");
    assert.equal(constSel.children[0].value, "all");
    assert.equal(constSel.children[0].textContent, "Tüm bileşen sınıfları");
    const trLabels = constSel.children.slice(1).map((o) => o.textContent);
    const trLabelsSorted = trLabels.slice().sort((a, b) => a.localeCompare(b, "tr"));
    assert.deepEqual(trLabels, trLabelsSorted, "TR constituent dropdown must be alphabetically sorted in Turkish locale");
    const optMapTr = new Map(constSel.children.map((o) => [o.value, o.textContent]));
    assert.equal(optMapTr.get("mineral_ash"), "Mineral / Kül");
    assert.equal(optMapTr.get("cellulose_lignin"), "Selüloz / Lignin");
    assert.equal(optMapTr.get("lignin_G"), "Lignin (G · Guaiasil)");
    assert.equal(optMapTr.get("extractive_char"), "Ekstraktif / Kömür");

    const trTable = h.node("kb-enc-table").innerHTML;
    assert.match(trTable, /<th>Bileşen<\/th>/);
    assert.match(trTable, />Mineral \/ Kül</);
    assert.match(trTable, />Selüloz \/ Lignin</);
    assert.match(trTable, />Lignin \(G · Guaiasil\)</);
    assert.match(trTable, />Artefakt</);
    assert.doesNotMatch(trTable, />mineral ash</);
    assert.doesNotMatch(trTable, />cellulose lignin</);
    assert.doesNotMatch(trTable, />artifact</);
    assert.equal(h.node("kb-enc-count").textContent, String(sampleBands.length + sampleArtifacts.length));

    // Filter by mineral_ash, switch to EN, confirm selection persists and labels switch cleanly
    constSel.value = "mineral_ash";
    h.run('applyLanguage("en")');
    assert.equal(constSel.value, "mineral_ash", "Constituent filter must persist across TR -> EN toggle");
    assert.equal(profSel.getAttribute("aria-label"), "Profile filter");
    assert.equal(constSel.getAttribute("aria-label"), "Constituent filter");
    const enLabels = constSel.children.slice(1).map((o) => o.textContent);
    const enLabelsSorted = enLabels.slice().sort((a, b) => a.localeCompare(b, "en"));
    assert.deepEqual(enLabels, enLabelsSorted, "EN constituent dropdown must be alphabetically sorted in English locale");
    const optMapEn = new Map(constSel.children.map((o) => [o.value, o.textContent]));
    assert.equal(optMapEn.get("all"), "All constituent classes");
    assert.equal(optMapEn.get("mineral_ash"), "Mineral / Ash");
    assert.equal(optMapEn.get("cellulose_lignin"), "Cellulose / Lignin");

    const enFilteredTable = h.node("kb-enc-table").innerHTML;
    assert.match(enFilteredTable, /<th>Constituent<\/th>/);
    assert.match(enFilteredTable, />Mineral \/ Ash</);
    assert.doesNotMatch(enFilteredTable, />Cellulose \/ Lignin</);
    assert.doesNotMatch(enFilteredTable, />Artifact</);
    assert.equal(h.node("kb-enc-count").textContent, "3");

    // Localized Turkish search (including uppercase dotted İ, dotless I, ASCII SiO2/O-H, and artifact DOI/author)
    constSel.value = "all";
    h.node("kb-enc-search").value = "mineral / kül";
    h.run("renderEncyclopedia()");
    const minLower = h.node("kb-enc-count").textContent;
    assert.equal(minLower, "3");
    h.node("kb-enc-search").value = "MİNERAL / KÜL";
    h.run("renderEncyclopedia()");
    assert.equal(h.node("kb-enc-count").textContent, minLower);
    h.node("kb-enc-search").value = "lignin";
    h.run("renderEncyclopedia()");
    const ligLower = h.node("kb-enc-count").textContent;
    assert.equal(ligLower, "4");
    h.node("kb-enc-search").value = "LİGNİN";
    h.run("renderEncyclopedia()");
    assert.equal(h.node("kb-enc-count").textContent, ligLower);
    h.node("kb-enc-search").value = "YAPISAL";
    h.run("renderEncyclopedia()");
    assert.equal(h.node("kb-enc-count").textContent, "1");
    h.node("kb-enc-search").value = "SiO2";
    h.run("renderEncyclopedia()");
    assert.equal(h.node("kb-enc-count").textContent, "2");
    h.node("kb-enc-search").value = "O-H";
    h.run("renderEncyclopedia()");
    assert.equal(h.node("kb-enc-count").textContent, "2");
    h.node("kb-enc-search").value = "artefakt";
    h.run("renderEncyclopedia()");
    assert.equal(h.node("kb-enc-count").textContent, "2");
    h.node("kb-enc-search").value = "10.1021/ac7025892";
    h.run("renderEncyclopedia()");
    assert.equal(h.node("kb-enc-count").textContent, "1");

    return {
      localized_constituents_verified: constituents.length,
      artifact_localized: true,
      dropdown_locale_sorted: true,
      aria_labels_localized: true,
      filter_persisted_across_lang_toggle: true,
      localized_and_unicode_search_verified: true,
    };
  });

  await check("flagship_v2_empirical_stats_misassignment_audit_and_csv_exports", async () => {
    const h = harness();
    const kbPath = path.resolve(path.dirname(appPath), "../data/biomass_ftir_kb.json");
    const kb = JSON.parse(fs.readFileSync(kbPath, "utf8"));
    assert.equal(kb.bands.length, 103);
    assert.equal(kb.profiles.length, 21);
    assert.ok(kb.sources.length >= 450);
    assert.ok(kb.misassignment_audit.length >= 60);

    const catalogPayload = {
      profiles: kb.profiles,
      constituents: Array.from(new Set(kb.bands.map((b) => b.constituent))).sort(),
      bands: kb.bands.filter((b) => ["BIO04", "BIO22", "BIO45"].includes(b.id)),
      artifacts: kb.artifacts.slice(0, 2),
      misassignment_audit: kb.misassignment_audit.slice(0, 4),
      sources: kb.sources,
    };
    h.run(`state.kbCatalog = ${JSON.stringify(catalogPayload)};`);
    h.run('applyLanguage("tr")');

    const encHTML = h.node("kb-enc-table").innerHTML;
    assert.match(encHTML, /Medyan /);
    assert.match(encHTML, /ATR−KBr Δ=/);
    assert.doesNotMatch(encHTML, /\bstyle\s*=/i, "Zero inline style attributes allowed under strict CSP");

    const auditHTML = h.node("kb-audit-table").innerHTML;
    assert.equal(h.node("kb-audit-count").textContent, "4");
    assert.match(auditHTML, /AUD01/);
    assert.doesNotMatch(auditHTML, /\bstyle\s*=/i, "Zero inline style attributes in audit table");

    h.run('applyLanguage("en")');
    assert.match(h.node("kb-enc-table").innerHTML, /Median /);
    assert.equal(h.run('t("kb.zoneCore")'), "core");
    assert.equal(h.run('t("kb.zoneMargin")'), "margin");
    h.run('applyLanguage("tr")');
    assert.equal(h.run('t("kb.zoneCore")'), "çekirdek");
    assert.equal(h.run('t("kb.zoneMargin")'), "kenar");

    // Capture CSV downloads for band summary & misassignment audit
    const downloads = [];
    h.run(`download = (content, filename, type) => { globalThis.__dl = globalThis.__dl || []; globalThis.__dl.push({filename, type, lines: content.trim().split("\\n").length}); };`);
    h.node("kb-band-summary-csv").handlers.click();
    h.node("kb-audit-csv-btn").handlers.click();
    const dls = h.run("globalThis.__dl");
    assert.equal(dls.length, 2);
    assert.equal(dls[0].filename, "EZFTIR_SCIE_Biomass_103_Band_Summary.csv");
    assert.equal(dls[0].lines, 4); // header + 3 mounted bands
    assert.equal(dls[1].filename, "EZFTIR_SCIE_Misassignment_Audit.csv");
    assert.equal(dls[1].lines, 5); // header + 4 mounted audit rows

    return {
      band_count: kb.bands.length,
      profile_count: kb.profiles.length,
      source_count: kb.sources.length,
      audit_count: kb.misassignment_audit.length,
      csv_exports_verified: true,
    };
  });

  await check("v04_i18n_parity_and_strict_csp_zero_inline_styles", async () => {
    const h = harness();
    const trKeys = Object.keys(h.run("window.EZFTIR_I18N.STRINGS.tr")).sort();
    const enKeys = Object.keys(h.run("window.EZFTIR_I18N.STRINGS.en")).sort();
    assert.deepEqual(trKeys, enKeys, "TR and EN i18n key sets must match 100%");
    assert.ok(trKeys.includes("nav.quick") && trKeys.includes("qi.fresnelToggle") && trKeys.includes("aud.runBtn"));

    const staticDir = path.dirname(appPath);
    for (const fn of ["index.html", "v04_ui.js"]) {
      const txt = fs.readFileSync(path.join(staticDir, fn), "utf8");
      assert.doesNotMatch(txt, /\bstyle\s*=/i, `Inline style= forbidden in ${fn}`);
      assert.doesNotMatch(txt, /<script(?![^>]*\bsrc=)[^>]*>/i, `Inline <script> forbidden in ${fn}`);
    }
    return { i18n_keys: trKeys.length, strict_csp_files_checked: ["index.html", "v04_ui.js"] };
  });

  await check("v041_simplex_formula_lab_bridge_guard_and_a11y", async () => {
    const staticDir = path.dirname(appPath);
    const v04Src = fs.readFileSync(path.join(staticDir, "v04_ui.js"), "utf8");
    const htmlSrc = fs.readFileSync(path.join(staticDir, "index.html"), "utf8");
    const cssSrc = fs.readFileSync(path.join(staticDir, "style.css"), "utf8");

    // 1. Exact Phase Simplex Y-axis formula matches physics.py
    assert.match(v04Src, /Φ_cond = A₁₆₀₀ \/ \(A₁₆₀₀ \+ A₁₅₁₀ \+ A₁₁₅₈\)/);
    // 2. Lossless Advanced Lab bridge uses /api/quick-parse and ?points=1&full=1
    assert.match(v04Src, /\/api\/quick-parse/);
    assert.match(v04Src, /\?points=1&full=1/);
    // 3. Fresnel-KK applicability guard present in UI
    assert.match(v04Src, /fresnel_kk\?\.applicable !== false/);
    // 4. Accessibility: aria-controls on tabs & aria-label on filter controls & textarea focus-visible
    for (const ctrl of [
      'aria-controls="v04-panel-quick"',
      'aria-controls="v04-panel-db"',
      'aria-controls="v04-panel-auditor"',
      'aria-controls="v04-panel-advanced"',
      'aria-controls="db-view-spectra"',
      'aria-controls="db-view-obs"',
      'aria-controls="db-view-bands"',
      'aria-controls="db-view-mis"',
      'id="db-sp-q" type="search" aria-label=',
      'id="aud-input" class="aud-textarea" rows="10" aria-label=',
      'id="kb-enc-search" type="search" aria-label=',
    ]) {
      assert.ok(htmlSrc.includes(ctrl), `Missing a11y attribute: ${ctrl}`);
    }
    assert.match(cssSrc, /textarea:focus-visible/);
    // 5. app.js defensive guard for series missing sheet/row_range/source_columns
    assert.match(originalCode, /Array\.isArray\(s\.row_range\)/);
    return {
      simplex_formula_ok: true,
      lossless_bridge_ok: true,
      fresnel_ui_guard_ok: true,
      a11y_attrs_ok: true,
    };
  });

  await check("v041_weak_atr_carbonate_quick_ui_render_and_csp", async () => {
    const staticDir = path.dirname(appPath);
    const v04Src = fs.readFileSync(path.join(staticDir, "v04_ui.js"), "utf8");
    const nodes = new Map();
    function makeNode(id) {
      if (!nodes.has(id)) {
        nodes.set(id, {
          id, value: "", checked: false, disabled: false, hidden: true,
          textContent: "", innerHTML: "", className: "", dataset: {}, options: [],
          attrs: {}, handlers: {},
          addEventListener(ev, fn) { this.handlers[ev] = fn; },
          setAttribute(k, v) { this.attrs[k] = String(v); },
          getAttribute(k) { return this.attrs[k]; },
          querySelectorAll() { return []; },
          querySelector() { return null; },
          closest() { return { title: "" }; },
          classList: { toggle() {}, add() {}, remove() {} },
        });
      }
      return nodes.get(id);
    }
    const win = {};
    const ctx = vm.createContext({
      window: win,
      document: {
        readyState: "loading",
        documentElement: { lang: "tr" },
        body: { classList: { toggle() {} } },
        getElementById: makeNode,
        querySelectorAll: () => [],
        querySelector: () => null,
        createElement: (tag) => makeNode("el-" + tag + "-" + nodes.size),
        addEventListener() {},
      },
      console,
      URLSearchParams,
      setTimeout,
      fetch: async () => ({ ok: true, json: async () => ({}) }),
    });
    const inst = v04Src.replace(
      "window.EZFTIR_V04 = {",
      "window.__TEST_V4 = { v4 }; window.EZFTIR_V04 = {"
    );
    vm.runInContext(inst, ctx);
    win.__TEST_V4.v4.simplexCloud = [{ phi_lc: 0.45, phi_cond: 0.35, phi_co: 0.13 }];
    win.__TEST_V4.v4.quickResult = {
      elapsed_ms: 42.5,
      input_summary: {
        label: "Waste ATR",
        wn_range: [399.7, 3998.0],
        n_points: 3530,
        format: "delimited_text",
        sampling_mode_used: "ATR-Diamond",
        sampling_mode_source: "heuristic_hint",
        profile_used: "raw_lignocellulosic_general",
        analysis_window: 11,
        signal_quality: { weak_signal: true, absorbance_max: 0.084 },
      },
      executive_summary: {
        summary_en: "Native lignocellulose with carbonate overlap.",
        summary_tr: "Karbonat örtüşmeli doğal lignoselüloz.",
        corroborated_count: 0,
        artifact_count: 2,
        caveat_en: "Profile likeness only.",
        caveat_tr: "Yalnızca profil yakınlığı.",
      },
      modality_hint: { likely_mode: "ATR_likely", note_en: "ATR", note_tr: "ATR" },
      phase_simplex: { phi_lc: 0.46, phi_cond: 0.36, phi_co: 0.13, regime_code: "native_lignocellulose" },
      loi_star: {
        loi_classic: null,
        loi_star: null,
        loi_star_wide_alpha: null,
        tci_classic: 0.149,
        carbonate_interference: true,
        loi_inversion_warning: true,
        warning_code: "carbonate_1420_873_interference",
        warning_en: "Carbonate/calcite (CaCO3) interference suppressed LOI.",
        warning_tr: "Karbonat/kalsit (CaCO3) girişimi LOI değerini bastırdı.",
      },
      fresnel_kk: { available: true, applicable: true, co_peak_obs_cm1: 1027, co_peak_corrected_cm1: 1034, co_shift_cm1: 7.0 },
      dark_matter: { dark_matter_bands: [], zombie_cautions: [] },
      plot_curve_abs: [[3998, 0.001], [2057, 0.006], [1420, 0.038], [1027, 0.084], [873, 0.018], [400, 0.01]],
      plot_curve_norm: [[3998, 0.0], [2057, 0.06], [1420, 0.45], [1027, 1.0], [873, 0.21], [400, 0.11]],
      peaks: [
        { peak_number: 1, wavenumber_cm1: 2056.6, intensity: 0.0066, prominence: 0.0062, quarantined_artifact: true, artifact_flags: ["ART02_DIAMOND_ATR"] },
        {
          peak_number: 2, wavenumber_cm1: 1420.4, intensity: 0.0377, prominence: 0.0340, quarantined_artifact: false,
          carbonate_overlap_note_en: "Strong CaCO3 v3 overlap.", carbonate_overlap_note_tr: "Güçlü CaCO3 v3 örtüşmesi.",
          kb_primary: { band_id: "BIO24", constituent: "cellulose_lignin", assignment_en: "CH2 scissoring", assignment_tr: "CH2 makaslama", empirical_stats: { median_wn: 1425, q25_wn: 1422, q75_wn: 1429, n_obs: 120, atr_minus_kbr_cm1: -2.0 } },
        },
        {
          peak_number: 3, wavenumber_cm1: 872.8, intensity: 0.0182, prominence: 0.0091, quarantined_artifact: false,
          kb_primary: { band_id: "BIO90", constituent: "hemicellulose", assignment_en: "Mannose", assignment_tr: "Mannoz" },
          kb_secondary: { band_id: "BIO46", constituent: "mineral_biochar", name_en: "Calcite CO3 v2", name_tr: "Kalsit CO3 v2" },
        },
      ],
      matches: { items: [] },
    };

    for (const lang of ["tr", "en"]) {
      win.EZFTIR_V04.onLanguageChange(lang);
      assert.equal(makeNode("qi-loi-warning").hidden, false);
      assert.match(makeNode("qi-sample-meta").innerHTML, /QR win: 11/);
      assert.match(makeNode("qi-badges-row").innerHTML, /1420\+873/);
      assert.match(makeNode("qi-badges-row").innerHTML, /A_max=/);
      assert.match(makeNode("qi-loi-grid").innerHTML, /CaCO₃/);
      assert.match(makeNode("qi-peaks-table").innerHTML, /ART02_DIAMOND_ATR/);
      assert.match(makeNode("qi-peaks-table").innerHTML, /BIO46/);
      assert.match(makeNode("qi-spectrum-svg").innerHTML, /#b83227/);
      for (const [id, nd] of nodes.entries()) {
        assert.doesNotMatch(nd.innerHTML, /\bstyle\s*=/i, `Inline style found in #${id} (${lang})`);
      }
    }

    // Weak KBr spectrum must NOT display "Weak ATR Signal"
    win.__TEST_V4.v4.quickResult.input_summary.sampling_mode_used = "KBr";
    win.__TEST_V4.v4.quickResult.modality_hint.likely_mode = "KBr_likely";
    win.EZFTIR_V04.onLanguageChange("en");
    assert.match(makeNode("qi-badges-row").innerHTML, /Weak Signal:/);
    assert.doesNotMatch(makeNode("qi-badges-row").innerHTML, /Weak ATR Signal:/);
    win.EZFTIR_V04.onLanguageChange("tr");
    assert.match(makeNode("qi-badges-row").innerHTML, /Zayıf Sinyal:/);
    assert.doesNotMatch(makeNode("qi-badges-row").innerHTML, /Zayıf ATR Sinyali:/);

    // Direct Advanced Lab upload with 0 peaks + tied_peak_spans at window=1 offers QR-11 action & forwards resolve_tied_plateaus
    const hLab = harness();
    hLab.select("QUANT");
    hLab.run("state.result = { peaks: [], tied_peak_spans: [{ wavenumber_span_cm1: [1025, 1029] }], method: { window: 1 }, biomass_kb: { enabled: false } };");
    hLab.run("renderPeaksTable()");
    assert.match(hLab.node("peaks-table").innerHTML, /peaks-apply-qr11/);
    assert.doesNotMatch(hLab.node("peaks-table").innerHTML, /\bstyle\s*=/i);
    hLab.run("setResolveTiedPlateaus(true)");
    const reqResolve = hLab.run("runAnalysis()");
    const bodyResolve = JSON.parse(hLab.pending[0].options.body);
    assert.equal(bodyResolve.resolve_tied_plateaus, true);
    hLab.pending[0].resolve({ marker: "ok", method: { baseline_method: "none" } });
    await reqResolve;
    hLab.run("resetControlsToDefaults()");
    const reqReset = hLab.run("runAnalysis()");
    const bodyReset = JSON.parse(hLab.pending[1].options.body);
    assert.equal(bodyReset.resolve_tied_plateaus, false);
    hLab.pending[1].resolve({ marker: "ok2", method: { baseline_method: "none" } });
    await reqReset;

    return { rendered_langs: ["tr", "en"], carbonate_and_artifact_ui_verified: true, lab_tied_hint_verified: true };
  });

  await check("v041_lab_kb_carbonate_index_warning_and_strict_csp", async () => {
    const h = harness();
    h.select("CALCITE_LAB");
    const mockKb = {
      enabled: true,
      kb_id: "ezftir-scie-biomass-ftir-kb",
      kb_version: "4.0.0",
      kb_sha256: "c36a8d80e58fd226",
      profile: { id: "herbaceous_grass_HGS", name_en: "Herbaceous", name_tr: "Otsu" },
      sampling_mode_hint: "atr_diamond_uncorrected",
      tolerance_cm1: 12,
      indices_blocked_reason: null,
      carbonate_interference: true,
      carbonate_guard: {
        active: true,
        loi_suppressed: true,
        calcite_712_support: true,
        wn_1420_cm1: 1420.0,
        wn_873_cm1: 875.0,
        wn_712_cm1: 712.0,
        warning_en: "Carbonate/calcite (CaCO3) interference detected (strong 1420.0 cm-1 v3 + sharp 875.0 cm-1 v2): LOI suppressed.",
        warning_tr: "Karbonat/kalsit (CaCO₃) girişimi tespit edildi (güçlü 1420.0 cm⁻¹ ν₃ + keskin 875.0 cm⁻¹ ν₂): LOI bastırıldı.",
      },
      scope_boundary: { en: "Scope EN", tr: "Kapsam TR" },
      summary: { matched_peaks_0th: 2, total_peaks_0th: 2, matched_source_count: 1 },
      artifact_alerts: [],
      corroborations: [],
      feature_matches: [],
      matched_source_ids: [],
      matched_sources: [],
      indices: [
        {
          id: "LOI",
          code: "LOI",
          name_en: "Lateral Order Index",
          name_tr: "Yanal Düzen İndeksi",
          formula_display: "A1429 / A897",
          profile_relevant: true,
          status: "blocked_carbonate_interference",
          height_ratio: null,
          area_ratio: null,
          num_peak_cm1: 1424.0,
          den_peak_cm1: 898.0,
          saturation_risk: false,
          edge_slope_only: false,
          carbonate_interference: true,
          carbonate_suppressed: true,
          carbonate_warning_en: "Carbonate/calcite (CaCO3) interference detected: LOI suppressed.",
          carbonate_warning_tr: "Karbonat/kalsit (CaCO₃) girişimi tespit edildi: LOI bastırıldı.",
          atr_depth_bias_factor: 0.6277,
          atr_bias_pct: -37.2,
          atr_bias_severity: "high",
          atr_warning_active: true,
          companion: null,
          method_caveat_en: "Empirical cellulose ordering metric.",
          method_caveat_tr: "Ampirik selüloz düzen ölçütü.",
          source_ids: [],
        },
      ],
    };

    h.run(`state.result = { biomass_kb: ${JSON.stringify(mockKb)} };`);
    for (const [lang, expectedStatus, expectedBanner] of [
      ["tr", /karbonat engelli/, /Karbonat\/kalsit \(CaCO₃\)/],
      ["en", /blocked \(CaCO₃\)/, /Carbonate\/calcite \(CaCO3\)/],
    ]) {
      h.run(`applyLanguage("${lang}")`);
      h.run("renderBiomassKB()");
      const banner = h.node("kb-indices-banner");
      const tbl = h.node("kb-indices-table");
      assert.equal(banner.hidden, false, `Banner must be visible in ${lang}`);
      assert.match(banner.innerHTML, expectedBanner);
      assert.match(tbl.innerHTML, expectedStatus);
      assert.match(tbl.innerHTML, /CaCO₃ ⚠/);
      assert.match(tbl.innerHTML, /cand-caution/);
      assert.doesNotMatch(banner.innerHTML, /\bstyle\s*=/i, `Inline style forbidden in banner (${lang})`);
      assert.doesNotMatch(tbl.innerHTML, /\bstyle\s*=/i, `Inline style forbidden in indices table (${lang})`);
    }

    // Without carbonate guard or block reason, banner hides cleanly
    const cleanKb = { ...mockKb, carbonate_interference: false, carbonate_guard: null, indices: [{ ...mockKb.indices[0], status: "computed", height_ratio: 1.15, area_ratio: 1.08, carbonate_interference: false, carbonate_suppressed: false, carbonate_warning_en: "", carbonate_warning_tr: "" }] };
    h.run(`state.result = { biomass_kb: ${JSON.stringify(cleanKb)} };`);
    h.run("renderBiomassKB()");
    assert.equal(h.node("kb-indices-banner").hidden, true);
    assert.doesNotMatch(h.node("kb-indices-table").innerHTML, /CaCO₃ ⚠/);

    return { lab_carbonate_banner_verified: true, langs: ["tr", "en"], zero_inline_styles: true };
  });

  await check("v051_gum_tci_state_astm_e1421_jdx_and_strict_csp", async () => {
    const v04Path = path.join(path.dirname(appPath), "v04_ui.js");
    const v04Src = fs.readFileSync(v04Path, "utf8");
    const nodes = new Map();
    const downloads = [];
    function makeNode(id) {
      if (!nodes.has(id)) {
        nodes.set(id, {
          id, value: "", checked: false, disabled: false, hidden: false,
          textContent: "", innerHTML: "", className: "", dataset: {}, attrs: {},
          handlers: {},
          addEventListener(ev, fn) { this.handlers[ev] = fn; },
          setAttribute(k, v) { this.attrs[k] = String(v); },
          getAttribute(k) { return this.attrs[k]; },
          querySelectorAll() { return []; },
          querySelector() { return null; },
          closest() { return { title: "" }; },
          click() { downloads.push({ download: this.download, href: this.href }); },
          remove() {},
          appendChild() {},
          classList: { toggle() {}, add() {}, remove() {} },
        });
      }
      return nodes.get(id);
    }
    const win = {};
    const ctx = vm.createContext({
      window: win,
      document: {
        readyState: "loading",
        documentElement: { lang: "tr" },
        body: { classList: { toggle() {} }, appendChild() {} },
        getElementById: makeNode,
        querySelectorAll: () => [],
        querySelector: () => null,
        createElement: (tag) => makeNode("el-" + tag + "-" + nodes.size),
        addEventListener() {},
      },
      Blob,
      URL: {
        createObjectURL: () => "blob:ezftir-jdx",
        revokeObjectURL: () => {},
      },
      console,
      URLSearchParams,
      setTimeout,
      fetch: async () => ({ ok: true, json: async () => ({}) }),
    });
    const inst = v04Src.replace(
      "window.EZFTIR_V04 = {",
      "window.__TEST_V4 = { v4, wireExportsAndBridge }; window.EZFTIR_V04 = {"
    );
    vm.runInContext(inst, ctx);
    win.__TEST_V4.wireExportsAndBridge();
    win.__TEST_V4.v4.simplexCloud = [{ phi_lc: 0.2, phi_cond: 0.1, phi_co: 0.1 }];
    win.__TEST_V4.v4.quickResult = {
      elapsed_ms: 55.0,
      input_summary: {
        label: "Avicel ATR",
        wn_range: [400.0, 4000.0],
        n_points: 1800,
        format: "jcamp_dx",
        sampling_mode_used: "ATR-Diamond",
        sampling_mode_source: "user_selected",
        profile_used: "isolated_lignocellulosic_polymer",
        signal_quality: { weak_signal: false, absorbance_max: 0.45 },
      },
      executive_summary: {
        summary_en: "Clean cellulose.",
        summary_tr: "Temiz selüloz.",
        corroborated_count: 3,
        artifact_count: 0,
        caveat_en: "Scope EN",
        caveat_tr: "Kapsam TR",
      },
      modality_hint: { likely_mode: "ATR_likely", note_en: "ATR", note_tr: "ATR" },
      phase_simplex: { phi_lc: 0.0, phi_cond: 0.01, phi_co: 0.02, regime_code: "pure_cellulose" },
      loi_star: {
        loi_classic: 1.193,
        loi_star: 1.193,
        loi_star_wide_alpha: 1.193,
        tci_classic: 0.912,
        tci_state: "VALID",
        tci_warning_code: "",
        carbonate_interference: false,
        loi_inversion_warning: false,
        estimated_lignin_share_at_1429: 0.0,
      },
      gum_uncertainty: {
        loi_classic: { available: true, U_95: 0.002 },
        loi_star: { available: true, U_95: 0.002, variance_shares: { alpha_L_pct: 0.0, photometric_sigma_hf_pct: 100.0 } },
        tci_classic: { available: true, U_95: 0.004 },
      },
      astm_e1421: {
        available: true,
        standard: "ASTM E1421-99(2021) passive atmospheric CO2 check",
        status: "OBSERVED",
        est_shift_cm1: 0.65,
        calibration_flag: false,
        quiet_rms_noise_au: 0.00012,
      },
      fresnel_kk: { available: true, applicable: true, co_peak_obs_cm1: 1029, co_peak_corrected_cm1: 1056, co_shift_cm1: 27.0 },
      dark_matter: { dark_matter_bands: [], zombie_cautions: [] },
      plot_curve_abs: [[4000, 0.01], [1055, 0.45], [400, 0.01]],
      plot_curve_norm: [[4000, 0.0], [1055, 1.0], [400, 0.0]],
      peaks: [],
      matches: { items: [] },
      exports: { jcamp_dx: "##TITLE=Avicel\n##END=\n", peaks_csv: "", bibtex_ascii: "", report_markdown_en: "", report_markdown_tr: "" },
    };

    for (const lang of ["tr", "en"]) {
      win.EZFTIR_V04.onLanguageChange(lang);
      assert.match(makeNode("qi-loi-grid").innerHTML, /± /);
      assert.match(makeNode("qi-loi-grid").innerHTML, /GUM U₉₅/);
      assert.match(makeNode("qi-loi-grid").innerHTML, /VALID/);
      assert.match(makeNode("qi-badges-row").innerHTML, /ASTM E1421 CO₂:/);
      for (const [id, nd] of nodes.entries()) {
        assert.doesNotMatch(nd.innerHTML, /\bstyle\s*=/i, `Inline style found in #${id} (${lang})`);
      }
    }

    // Verify SUPPRESSED and DEGRADED TCI states + NOT_OBSERVABLE ASTM E1421
    win.__TEST_V4.v4.quickResult.loi_star.tci_classic = null;
    win.__TEST_V4.v4.quickResult.loi_star.tci_state = "SUPPRESSED";
    win.__TEST_V4.v4.quickResult.loi_star.tci_warning_code = "tci_suppressed_acetyl_1375_overlap";
    win.__TEST_V4.v4.quickResult.gum_uncertainty.tci_classic = { available: false, U_95: null };
    win.__TEST_V4.v4.quickResult.astm_e1421.status = "NOT_OBSERVABLE";
    win.__TEST_V4.v4.quickResult.astm_e1421.est_shift_cm1 = null;
    win.EZFTIR_V04.onLanguageChange("en");
    assert.match(makeNode("qi-loi-grid").innerHTML, /SUPPRESSED/);
    assert.match(makeNode("qi-loi-grid").innerHTML, /G5 acetylation/);
    assert.match(makeNode("qi-badges-row").innerHTML, /purged \(N\/A\)/);

    win.__TEST_V4.v4.quickResult.loi_star.tci_classic = 0.42;
    win.__TEST_V4.v4.quickResult.loi_star.tci_state = "DEGRADED";
    win.__TEST_V4.v4.quickResult.loi_star.tci_warning_code = "tci_degraded_cuticular_wax_ch2";
    win.EZFTIR_V04.onLanguageChange("tr");
    assert.match(makeNode("qi-loi-grid").innerHTML, /DEGRADED/);
    assert.match(makeNode("qi-loi-grid").innerHTML, /G6 kütikül mumu/);

    // Verify .jdx download button triggers download
    makeNode("qi-dl-jdx").handlers.click();
    assert.equal(downloads.length, 1);
    assert.match(downloads[0].download, /\.jdx$/);
    return { gum_tci_e1421_jdx_verified: true, zero_inline_styles: true };
  });

  const summary = {
    checked_at_utc: new Date().toISOString(),
    app_path: appPath,
    app_sha256: appHash,
    node_version: process.version,
    passed: checks.every((c) => c.passed),
    passed_count: checks.filter((c) => c.passed).length,
    total: checks.length,
    checks,
  };
  if (resultPath) {
    fs.mkdirSync(path.dirname(resultPath), { recursive: true });
    fs.writeFileSync(resultPath, JSON.stringify(summary, null, 2) + "\n");
  }
  console.log(JSON.stringify({ passed: summary.passed, passed_count: summary.passed_count, total: summary.total, app_sha256: appHash }));
  if (!summary.passed) {
    console.error(JSON.stringify(checks.filter((c) => !c.passed), null, 2));
    process.exitCode = 1;
  }
})();
