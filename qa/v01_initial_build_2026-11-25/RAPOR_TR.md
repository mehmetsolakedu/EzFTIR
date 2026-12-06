# EZFTIR v0.1.0 — İlk Kurulum ve Doğrulama Kanıt Raporu (2026-11-25)

## Özet

**EZFTIR v0.1.0**, OneShot TGA mimarisi ve beş tasarım ilkesi temel alınarak sıfır harici bağımlılıkla (Python ≥ 3.9 standart kütüphanesi + bağımlılıksız HTML/CSS/JS) oluşturuldu.

- **Proje kökü:** `/Users/mehmetprom4/Desktop/deconstruction/EZFTIR`
- **Lisans:** MIT (kod ve paketli sentetik analitik referans spektrumları)
- **Çalışma kipleri:** Yerel geri döngü (`127.0.0.1`) ve ortam değişkenli genel erişim (`FTIR_PUBLIC_ORIGIN`, `FTIR_BIND`, `PORT`, `FTIR_SOURCE_IDS`)
- **Dil desteği:** Anlık TR / EN geçişli arayüz, uyarılar, kural tabanlı bulgular ve yazdırılabilir HTML rapor

## Doğrulama Katmanları ve Kanıt Dosyaları

| Katman | Kanıt dosyası | Sonuç |
| --- | --- | --- |
| Paketli kaynak SHA-256 ve hücre bütünlüğü | `01_verify_sources.json` | 3/3 kaynak, 3/3 seri geçti (12, 11, 7 tepe) |
| Python 3.9.6 birim, analitik referans ve API testleri | `02_tests_py39.txt` | 22/22 test geçti (2,07 s) |
| Python 3.11 birim, analitik referans ve API testleri | `03_tests_py311.txt` | 22/22 test geçti (2,05 s) |
| Yorumlayıcılar arası sayısal eşitlik (Py 3.9 ↔ Py 3.11) | `05_py39_digest.txt`, `05_py311_digest.txt` | Bit düzeyinde özdeş (`3bc15f6e...ca2f62`) |
| Node 22.22.3 durum makinesi regresyon testi (`app.js`) | `04_ui_state.json` | 6/6 test geçti (`app_sha256: 5143ea52...`) |
| Gerçek tarayıcı (1360×850) uçtan uca ve CSP kontrolü | `browser_qa_desktop.png` | 0 konsol/CSP hatası, 0 başarısız ağ isteği |

## Gerçek Tarayıcı Doğrulama Bulguları

1. **CSP ve konsol güvenliği:** `default-src 'self'; script-src 'self'; style-src 'self'; ...` politikası altında sıfır ihlal ve sıfır konsol hatası doğrulandı.
2. **Sayısal ve görsel akışlar:**
   - Lignoselülozik sentetik referans: 12 tepe (`1034,0 cm⁻¹` ana tepe); AsLS (`log10(λ) = 6,5`, `p = 0,01`) geniş `3340 cm⁻¹` bandı altında düz taban çizgisi üretti.
   - 2. türev görünümü (`d²Y/dν̃² (A / cm⁻²)`): mor türev eğrisi ve üst simge etiketleri doğrulandı.
   - Polimer `%T` referansı → `Absorbans (A)` dönüşümü: 11 tepe (`1718,00 cm⁻¹` ana tepe, FWHM `23,91 cm⁻¹`).
   - Bant integrasyonu (`1680–1760 cm⁻¹`): kiriş üstü alan `18,7085`, düzeltilmiş trapez alan `26,3784`, yerel ekstremum `1718,00 cm⁻¹`.
3. **Yakalanıp giderilen ilk tur kusurları:**
   - Dil değişimi sırasında `#status` alanında eski `"Referans spektrumlar yükleniyor…"` metninin yeniden belirmesi düzeltildi ve `test_ui_state.cjs` içine regresyon testi eklendi.
   - AsLS varsayılan $\log_{10}(\lambda)$ değeri `5` → `6.5` olarak iyileştirildi; SVG tepe etiketlerine beyaz hale eklendi; `cm⁻²` üst simgesi ve dosya girişi `aria-label` çevirileri tamamlandı.

## Bilinen Sınırlar (v0.1.0)

- Çoklu spektrum karşılaştırma (2–8 eğri), JCAMP-DX/SPA/DPT cihaz okuyucuları, referans literatür bant kataloğu ve çoklu pik ayrıştırma (Voigt/Gaussian/Lorentzian deconvolution) sonraki sürümler (v0.2+) için planlanmıştır.
- Genel erişim modunda kimlik doğrulama ve hız sınırlaması yoktur; ters vekil (Caddy/Cloud Run) katmanında yapılandırılmalıdır.

> **Uyarı:** Bu kontroller yapay zekâ ajanı tarafından yapılmıştır; güvenlik denetimi, yük testi veya uzman onayı değildir. Yazılım bağımsız deneysel geçerleme veya kimyasal tanımlama iddiasında bulunmaz.
