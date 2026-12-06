# OTONOM MASTER-HARNESS: EZFTIR v0.4.0 — 1–2 Tıkla Fizik-Destekli Biyokütle FTIR Yorumlayıcı + ftir.mehmetsolak.cc Canlı Yayın Paketi

## ÇALIŞMA KURALI
Tüm tasarım, mimari ve doğrulama kararları aşağıda kesin olarak kilitlenmiştir. Gereksiz onay veya tercih sorusu sorma; yalnızca gerçek bir dış engel (ağ/izin/sistem çökmesi) olursa dur. Her kapının (Gate 0 → Gate 4) tüm otomatik testlerini ve canlı tarayıcı QA kontrollerini **%100 PASS** görmeden işi bitmiş sayma.

## TEK HEDEF
`/Users/mehmetprom4/Desktop/deconstruction/EZFTIR` deposundaki mevcut sıfır-bağımlılıklı uygulamayı ve doğrulanmış `EZFTIR DB v4.0.0` veritabanını (`2.239` gerçek açık erişim spektrum + `10.029` aktif-SCIE bant gözlemi + `680` kaynak + `103/103` kanonik bant) kullanarak:
1. Kullanıcı bir `.SPA`, `.jdx`/`.dx`, `.csv`, `.tsv` veya `.xlsx` dosyasını sürükleyip **1–2 tıkla "Yorumla"** dediğinde tam bilimsel yorum, fiziksel optik düzeltme önizlemesi, 3-eksenli faz haritası, Top-5 gerçek referans eşleştirmesi ve dergiye hazır tablo+BibTeX üreten **`EZFTIR v0.4.0`** uygulamasını inşa et.
2. `https://ftir.mehmetsolak.cc` adresinde tek komutla yayına alınabilir Docker + Caddy/Nginx üretim paketini oluştur.
3. Tüm Python 3.9 + Python 3.11 + Node UI + canlı tarayıcı QA testlerinden sıfır hatayla geçir.

## KİLİTLİ MÜHENDİSLİK VE BİLİMSEL KURALLAR
- **Sıfır Harici Python Bağımlılığı:** `ftir_app/` yalnızca Python 3.9+ stdlib kullanır; hem `/usr/bin/python3` (3.9) hem `python3.11` ile %100 uyumlu ve bit-pariteli çalışır.
- **Katı Güvenlik & CSP:** Vanilla HTML/CSS/JS; `style-src 'self'` korunur; HTML/JS içinde sıfır inline `style=` ve sıfır inline `<script>`. `--public` canlı modda kullanıcı dosyaları asla diske yazılmaz (RAM-only, 8 MiB limit, IP bazlı rate-limit).
- **Katı Lignoselülozik Kapsam:** `microalgae_aquatic` ve `BIO31` asla geri getirilmez.
- **Bilimsel Dürüstlük & Sıfır Uydurma:**
  - `match_spectrum` çıktısında `optical_mode_match == "cross_mode_caution"` uyarısı ve *"1. türev parmak izi benzerliğidir, kesin kimyasal teşhis değildir"* notu görünür olur.
  - `LOI*` için alpha_L parametresinin taban penceresine ve lignin S/G oranına duyarlı olduğu (XRD `CrI` kalibrasyonu yerine geçmediği) açıkça belirtilir.
  - Ters Fresnel–KK önizlemesinin `C–O` pik kaymasını düzelttiği ancak pürüzlü katıda `LOI`/`LC1` yoğunluk oranlarını tamamen kurtaramadığı dürüstçe gösterilir.
  - Kör optik-mod göstergesi *"sezgisel optik-mod ipucu"* olarak sunulur; kullanıcının açık seçimini asla sessizce ezmez.

## KAPI 0 — Veritabanı & Kod Hijyen Yaması + Faz-Simpleks Ön-Hesaplama (`DB v4.0.1`)
1. `ftir_app/db.py` (`_sampling_family`): `if "mixed" in m: return "mixed"` kontrolünü `"atr"` kontrolünden önceye al.
2. `scripts/build_sqlite_db.py`: `biomass_taxa` tablosundaki 7 hatalı sert ağaç etiketini (`Populus`, `Fagus`, `Quercus`, `Betula`, `Eucalyptus` türlerinin `softwood / G` yazılması) tür-bazlı botanik sınıfla (`hardwood / GS`) düzelt.
3. `precomputed_indices_json` Ön-Hesaplama (`scripts/build_sqlite_db.py`): Her Layer-1 spektrum için 3-eksenli faz koordinatlarını (`phi_lc`, `phi_cond`, `phi_co`) hesaplayıp `spectra.precomputed_indices_json` sütununa yaz.
4. Doğrulama: `build_sqlite_db.py` → `scripts/verify_db.py` (Py 3.11 & 3.9) PASS.

## KAPI 1 — Sıfır-Bağımlılıklı Fizik & Denetim Motoru (`ftir_app/physics.py`)
Pure Python 3.9+ stdlib ile `ftir_app/physics.py` ve `ftir_app/tests/test_physics.py`:
1. `compute_phase_simplex(points, y_mode)` → `(phi_lc, phi_cond, phi_co)` + fiziksel bölge etiketi (TR/EN) + biyokömür `None` koruması.
2. `compute_loi_star(points, y_mode, alpha_l=0.191)` → `LOI`, `TCI`, `LOI*`, tersinme uyarısı ve hassasiyet notu.
3. `inverse_fresnel_kk_atr(points, y_mode, n1=2.40, theta_deg=45.0, n_inf=1.50, n_iter=12)` → transmisyon-eşdeğeri önizleme eğrisi + `C–O`/`O–H` kayma farkı + pürüzlü katı sınır uyarısı (`< 120 ms`).
4. `infer_optical_modality_hint(points, y_mode)` → sezgisel `ATR_likely`/`KBr_likely`/`inconclusive` ipucu.
5. `detect_dark_matter_bands(points, y_mode)` & `audit_ftir_peak_table(rows_or_csv, feedstock_hint=None, sampling_mode=None)` (`BIO06/58/07/62/70` + pik tablosu denetçisi).

## KAPI 2 — Evrensel Format Yükleyici + 1-Tık & DB JSON API (`ftir_app/readers.py`, `ftir_app/server.py`)
1. `auto_parse_spectrum_bytes(raw_bytes, filename)`: `.spa`, `.jdx`/`.dx`, `.csv`/`.tsv`/`.txt` (nokta & virgül ondalık), `.xlsx` sıfır-ayarlı ayrıştırıcı.
2. Persistent `BiomassFTIRDB` singleton + uç noktalar:
   - `POST /api/quick-interpret` (tek yanıtta tam analiz + fizik + Top-5 bindirme + özet TR/EN + CSV/Markdown tablo + BibTeX)
   - `GET /api/db/summary`, `/api/db/spectra`, `/api/db/spectra/<id>`, `POST /api/db/match`, `GET /api/db/observations`, `/api/db/simplex-cloud`, `POST /api/audit-table`, `GET /api/db/export/<name>`, `GET /api/presets`
   - `--public` modu (RAM-only, 8 MiB limit, IP rate-limit, güvenlik başlıkları).
3. `test_api.py` Py 3.9 & 3.11 %100 PASS.

## KAPI 3 — Gerçek 1–2 Tık Web Arayüzü + Veritabanı Tarayıcısı (`ftir_app/static/`)
4 sekme (TR/EN, sıfır inline stil, CSP uyumlu):
1. Hızlı Yorumla (1–2 tık sürükle-bırak + 5 hazır gerçek demo çipi + Yönetici Özeti + Spektrum Grafiği [Ters Fresnel–KK + Top-5 Overlay] + 3-Eksenli Faz Haritası [2.239 bulut] + Top-5 Kartı + İndeks/Bant Tablosu + Tek Tıkla CSV/MD/BibTeX).
2. Veritabanı Tarayıcısı (2.239 spektrum FTS5 + 10.029 gözlem/103 bant/112 karantina).
3. Pik Tablosu Denetçisi (CSV/TSV yapıştır → anında fiziksel hata & kör modalite raporu).
4. Gelişmiş İşleme (mevcut v0.3 pro araçları korunur).

## KAPI 4 — `ftir.mehmetsolak.cc` Üretim Paketi + Tam Doğrulama & Canlı Tarayıcı QA
1. `deploy/{Dockerfile,docker-compose.yml,Caddyfile,nginx-ftir.mehmetsolak.cc.conf,DEPLOY_MEHMETSOLAK_CC.md}`.
2. Py 3.11 & Py 3.9 `verify_db.py`, `biomass_kb --verify`, `unittest discover`, `node test_ui_state.cjs` %100 PASS + `qa/v40_release_qa/benchmark_v04.json`.
3. Canlı sunucu + `browser` alt ajanı ile `.SPA` & `.jdx` yükleme, 1-tık yorumlama, Fresnel–KK, Overlay, Faz Haritası, Database Explorer, Table Auditor, TR/EN & dar ekran QA (sıfır JS/CSP hatası, ekran görüntüleri `qa/v40_release_qa/` altında) ve test sunucusu temiz kapanış.
