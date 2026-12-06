# EZFTIR v0.2.0 — Doğrulanmış Aktif-SCIE Biyokütle FTIR Okuma Veritabanı ve Doğrulama Raporu (2026-11-25)

## Özet

**EZFTIR v0.2.0**, yalnızca **biyokütle FTIR** alanına odaklanan, sıfır harici bağımlılıklı, doğrulanmış **aktif-SCIE hakemli literatür okuma veritabanını** çekirdek mimariye entegre eder.

- **Veritabanı çekirdeği (`ftir_app/data/biomass_ftir_kb.json`):**
  - **63 aktif-SCIE hakemli makale** (26'sı Undermind `read_pdfs` tam metin PDF okumasıyla, 37'si Undermind + Crossref DOI/üstveri çapraz doğrulamasıyla onaylı; 0 ESCI/listeden çıkarılmış kaynak; 0 yetim/atıfsız kaynak).
  - **8 kaynakta belgelenmiş küratör dışlamaları** (ikincil atıf basım hatalarının normatif çekirdekten dışlanması: ör. Mun 2021 `1116`, Barone 2020 `2959→CH₂` ve `1743→selüloz`, Traoré 2018 satır 17/19/23, Auxenfans 2017 ters `1508/1463`, Gogna 2018 kapsam sınırı).
  - **54 doğrulanmış biyokütle bandı (4000–400 cm⁻¹)**, **9 biyokütle profili** (mikroalg isteğe bağlı), **6 cihaz/atmosfer artefakt koruması**, **7 eşzamanlı bant doğrulama kuralı** (kalsit, silika, Ca-okzalat, kütikül mumu, biyokömür aromatik, G-lignin, S-lignin) ve **9 çift kurallı (yükseklik & alan) ATR/Beer–Lambert korumalı yarı-nicel indeks**.
  - Kanonik KB SHA-256: `968d0207710769bff4c4cafd51584df368ec2abf3aecbbf8f13377291fa9f977` (`02_verify_kb.json` içinde tam özet).
- **%100 Biyokütle Referans Veri Setleri:** `ref_polymer_transmittance.csv` kaldırılarak yerine tam Beer–Lambert `%T = 100·10⁻ᴬ` tabanlı **Geniş Yapraklı Odun KBr `%T`** (`ref_wood_kbr_transmittance.csv`, 16 bant) ve **Biyokömür + Silika Külü Düzensiz Izgara** (`ref_nonuniform_baseline_drift.csv`, 11 bant) referansları eklendi.
- **Proje Şeması v2 & Geriye Uyumlu v1 → v2 Göçü:** `project.py` şema v2 (5 KB parametresi + uyumlu `asls_lambda = 1e6`) ve mevcut v1 proje dosyalarının SHA-256 doğrulamalı otomatik v2 göçü (tarayıcı `#project-input` üzerinden uçtan uca doğrulandı).
- **Bilingual (TR/EN) Arayüz & Dışa Aktarımlar:** 6. sekme (`Biyokütle Okuma DB`), aranabilir SCIE bant ansiklopedisi, %100 taşınabilir 7-bit ASCII LaTeX uyumlu kapsamlı `BibTeX (.bib)` indirimi, tepeler tablosunda satır içi aday rozetleri, formül-enjeksiyonu etkisizleştirilmiş CSV ve kanonik DOI + eşlikçi indeks bağlantılı yazdırılabilir HTML rapor.

## Doğrulama Katmanları ve Kanıt Dosyaları

| Katman | Kanıt dosyası | Sonuç |
| --- | --- | --- |
| Undermind + Crossref literatür dosyası | `00_undermind_verified_dossier.md` | 63 aktif-SCIE DOI çözümlendi, 0 geri çekilmiş makale (Kačuráková 2000 5 yazar & Parikh 2014 editör/yayınevi tamamlandı) |
| Paketli biyokütle referansları SHA-256 | `01_verify_sources.json` | 3/3 biyokütle kaynağı geçti (12, 16, 11 tepe) |
| SCIE Biyokütle KB şema & yetim atıf denetimi | `02_verify_kb.json` | 63 kaynak, 54 bant, 6 artefakt, 9 profil, 9 indeks, 7 dar-pencere doğrulama, 0 yetim, 0 non-SCIE |
| Python 3.9.6 birim, KB, şema v1→v2 ve API testleri | `03_tests_py39.txt` | 39/39 test geçti |
| Python 3.11 birim, KB, şema v1→v2 ve API testleri | `04_tests_py311.txt` | 39/39 test geçti |
| Node 22.22.3 durum makinesi regresyon testi (`app.js`) | `05_ui_state.json` | 10/10 test geçti (`app_sha256: 19de8c9e...`) |
| Yorumlayıcılar arası sayısal & KB eşitliği (Py 3.9 ↔ 3.11) | `06_py39_digest.txt`, `06_py311_digest.txt` | Bit düzeyinde özdeş (`4213a8015252...6c49f99`, `window=1` & `window=11`) |
| Gerçek Chrome tarayıcı E2E, CSP, v1→v2 & görsel QA | `07_browser_qa.json`, `browser_qa_kb_desktop_tr.png`, `browser_qa_kb_biochar_en.png`, `browser_qa_kb_mobile_tr.png` | 0 konsol/sayfa/CSP/ağ hatası, 0 satır içi `style`, 0 px mobil taşma, yerelleştirilmiş bileşen sınıfı & Türkçe `İ`/ASCII `SiO2` araması, v1→v2 yükleme & `window=11` indeks doğrulandı |

> **Bilimsel sınır beyanı:** Bu veritabanı hakemli aktif-SCIE biyokütle literatür aday eşleşmesi ve yarı-nicel spektral tanılar sağlar; otomatik kimyasal tanımlama, cihaz kalibrasyonu veya bağımsız deneysel geçerleme yerine geçmez.
