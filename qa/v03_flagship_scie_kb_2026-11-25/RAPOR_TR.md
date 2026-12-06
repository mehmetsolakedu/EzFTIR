# EZFTIR v0.3.0 — Amiral Gemisi Aktif-SCIE Biyokütle FTIR Okuma Veritabanı (KB v2.0.0) Kalite Güvence Raporu

**Tarih:** 2026-11-25  
**Uygulama Sürümü:** `EZFTIR 0.3.0`  
**Veritabanı Sürümü:** `ezftir-scie-biomass-ftir-kb v2.0.0` (`schema_version = 2`, `domain = biomass_ftir_only`)  
**Kanonik KB SHA-256:** `c948f35e444135139c7cf0eb90d765a7e0e3fb58ed8081f8b49588e8907c897a`  
**KB Dosya SHA-256:** `35629979197087b42e6b12c2d5ffdb57492f5afda64e9b4a66e5ed96e7055180`

---

## 1. Amiral Gemisi Ölçek ve Doğrulama Özeti

| Metrik | v0.2.0 (Önceki) | v0.3.0 / KB v2.0.0 (Yeni) | Denetim Durumu |
|---|---:|---:|---|
| Doğrulanmış Aktif-SCIE Makale Sayısı | 63 | **430** | **0** SCIE-dışı, **0** ESCI, **0** listeden çıkarılmış, **0** geri çekilmiş |
| Benzersiz Aktif-SCIE Dergi Sayısı | 34 | **101** | Yayın aralığı: **1959–2026** |
| Tam Metin Doğrulanmış Makale (`FT` + `XML`) | 26 | **334** (`%77.7`) | **56** Undermind Tam Metin PDF + **278** PMC JATS XML tablo çıkarımı |
| Temel Klasik SCIE (`MC`, Undermind+Crossref) | 37 | **96** (`%22.3`) | **0** yetim kaynak (`orphan_source_count = 0`) |
| Katman-1 Birebir Makale Tablo Gözlemi | 0 | **4.938** | `data/scie_biomass_ftir_observations.csv` |
| Katman-2 Kanonik Lignoselülozik Bant (`4000–400 cm⁻¹`) | 54 | **104** | **102 / 104** bantta ampirik medyan/IQR/ATR−KBr dağılımı |
| Hammadde & İşlem Profili | 9 | **22** | Odun, saman/kavuz/doğal lif, yemiş kabuğu/çekirdek/tarımsal atık, izole polimer, ön işlem, biyokömür/aktif karbon |
| Eş-Oluşum Doğrulama Kuralı (Triad/Quartet) | 7 | **12** | Çapraz karışma korumalı |
| Çift Kurallı (Yükseklik + Alan) ATR-Korumalı İndeks | 9 | **11** | `%T` ölçeğinde katı Beer–Lambert kilidi |
| Sistematik Yayınlanmış Hata & Tipografi Denetimi | 8 kaynak notu | **67 karantina kaydı** | `data/scie_biomass_ftir_misassignment_audit.csv` |
| Saf 7-bit ASCII LaTeX BibTeX Kataloğu | 63 girdi | **430 girdi** | `228.475` bayt, `bibtex_pure_ascii = true` |

---

## 2. Üretilen Araştırma Veri Setleri (`data/`)

- `ftir_app/data/biomass_ftir_kb.json` (`1.237,2 KiB`) — İki katmanlı çalışma zamanı KB v2.0.0 JSON (104 bant ampirik dağılımı, örnek birebir SCIE satırları, 67 denetlenmiş hata kaydı, 430 aktif-SCIE kaynak).
- `data/scie_biomass_ftir_observations.csv` (`1,1 MiB`) — Katman-1 **4.938** birebir makale tablo gözlemi (DOI, PMC ID, dergi, yıl, tablo konumu, dalga sayısı, örnekleme kipi, hammadde sınıfı, işlem etiketi, birebir atama metni).
- `data/scie_biomass_ftir_band_summary.csv` (`15 KiB`) — Katman-2 **104** kanonik bant ampirik özet tablosu (`N_obs`, `N_papers`, medyan, `Q25–Q75`, ATR vs KBr medyanları ve ampirik `Δ = ATR − KBr`).
- `data/scie_biomass_ftir_misassignment_audit.csv` (`28 KiB`) — **67** karantinaya alınmış yayınlanmış aktif-SCIE atama hatası ve bilimsel düzeltmeleri.
- `data/scie_biomass_ftir_sources.bib` (`221 KiB`) — **430** girdili %100 saf 7-bit ASCII LaTeX BibTeX kaynakçası.

---

## 3. Ampirik `ATR − KBr` Kayma Bulgusu (Makale İçin Ana Bilimsel Çıktı)

`4.938` birebir aktif-SCIE tablo satırından (`atr_n ≥ 10` ve `kbr_n ≥ 10`) hesaplanan ampirik medyan farkları, yüksek osilatör güçlü polar gerilme bantlarında ATR'de belirgin negatif anomali-dispersiyon kayması gösterirken keskin tanısal iskelet bantlarında sıfır kayma (`+0.0 cm⁻¹`, IQR `2–3 cm⁻¹`) olduğunu nicel olarak doğrulamaktadır:

- `BIO04` (O–H gerilme, `3342 cm⁻¹`, `N=241`): ATR `3340.0` (`n=62`) vs KBr `3401.0` (`n=44`) → **`Δ = −61.0 cm⁻¹`**
- `BIO40` (C–O C3–OH, `1056 cm⁻¹`, `N=113`): ATR `1054.0` (`n=29`) vs KBr `1060.0` (`n=17`) → **`Δ = −6.0 cm⁻¹`**
- `BIO38` (Selüloz halka, `1106 cm⁻¹`, `N=133`): ATR `1105.0` (`n=36`) vs KBr `1110.5` (`n=22`) → **`Δ = −5.5 cm⁻¹`**
- `BIO10` (Asim. –CH₂–, `2920 cm⁻¹`, `N=221`): ATR `2923.0` (`n=48`) vs KBr `2928.2` (`n=44`) → **`Δ = −5.2 cm⁻¹`**
- `BIO22` (Lignin aromatik iskelet, `1509 cm⁻¹`, `N=94`): ATR `1509.0` (`n=24`) vs KBr `1509.0` (`n=18`) → **`Δ = +0.0 cm⁻¹`** (IQR `1508–1510`)
- `BIO45` (β-(1→4) glikozidik C1–H, `897 cm⁻¹`, `N=147`): ATR `897.0` (`n=54`) vs KBr `897.0` (`n=21`) → **`Δ = +0.0 cm⁻¹`** (IQR `896–899`)

---

## 4. Otomatik Doğrulama Kanıtları (`qa/v03_flagship_scie_kb_2026-11-25/`)

1. **`01_verify_sources.json`:** 3 paketlenmiş sentetik biyokütle referans spektrumu SHA-256 + hücre bütünlüğü `OK`.
2. **`02_verify_kb.json`:** Şema, 430 aktif-SCIE kaynak, 0 yetim, 0 SCIE-dışı, 4.938 gözlem, 67 denetim kaydı, saf 7-bit ASCII BibTeX `OK`.
3. **`03_tests_py39.txt`:** Python 3.9.6 — **39 / 39** test geçti (`OK`).
4. **`04_tests_py311.txt`:** Python 3.11 — **39 / 39** test geçti (`OK`).
5. **`05_ui_state.json`:** Node VM durum-makinesi, yerelleştirme, 29 bileşen sınıfı, ampirik istatistikler, denetim tablosu ve CSV dışa aktarım — **11 / 11** kontrol geçti (`passed: true`).
6. **`06_py39_digest.txt` vs `06_py311_digest.txt`:** Python 3.9.6 ↔ 3.11 **bit-düzeyinde tam eşitlik** (`PY39_PY311_PARITY=EXACT_MATCH`), tüm 6 SHA-256 özeti birebir aynı.
7. **Statik AST & JS Sözdizimi:** `node --check i18n.js`, `node --check app.js` ve tüm `ftir_app/` + `scripts/` Python dosyaları `AST_LINT=OK`.
8. **Gerçek Tarayıcı E2E & CSP QA:** Masaüstü (1440×900 TR & EN) ve Mobil (390×844 TR) doğrulama sonuçları aşağıdaki kanıt ekran görüntüleriyle arşivlenmiştir.
