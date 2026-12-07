# EZFTIR v0.4.2 — `https://ftir.mehmetsolak.cc` Dağıtım Kılavuzu

EZFTIR v0.4.2 sıfır harici Python bağımlılığı (saf Python 3.9+/3.11 standart kütüphanesi) ile çalışır, salt-okunur SQLite DB (`ftir_app/data/biomass_ftir_db.sqlite`, ~41 MiB) kullanır ve kullanıcı yüklemelerini **hiçbir zaman diske yazmaz** (tamamen RAM üzerinde işlenir).

---

## 1. DNS Ayarı

Alan adı panelinizde (`mehmetsolak.cc`) aşağıdaki kaydı ekleyin:

- **Tür:** `A` (ve varsa `AAAA`)
- **Ad / Host:** `ftir`
- **Değer:** Sunucunuzun genel IPv4 (veya IPv6) adresi
- **TTL:** `300` (veya Auto)

Doğrulama:
```bash
dig +short ftir.mehmetsolak.cc
```

---

## 2. Seçenek A (Önerilen): Docker Compose + Caddy (Otomatik HTTPS)

Sunucu üzerinde `80` ve `443` portlarının açık olduğunu doğrulayın, ardından `EZFTIR/` klasöründe çalıştırın:

```bash
cd EZFTIR/deploy
docker compose up -d --build
```

Sağlık ve güvenlik doğrulaması:
```bash
curl -sS https://ftir.mehmetsolak.cc/api/health
curl -sSI https://ftir.mehmetsolak.cc/ | grep -iE 'content-security-policy|strict-transport-security|x-content-type-options'
```

Beklenen `/api/health` çıktısı:
- `"status": "ok"`, `"version": "0.4.2"`, `"mode": "public"`, `"db_version": "4.0.2"`, `"spectra_count": 2239`, `"observations_count": 9076`, `"max_upload_mib": 8`.

Konteyner güvenlik profili:
- Salt-okunur kök dosya sistemi (`read_only: true`, yalnızca 16 MiB `noexec` `/tmp`)
- `uid=10001` (`ezftir`) yetkisiz kullanıcı, `cap_drop: ALL`, `no-new-privileges:true`
- Bellek sınırı `512 MiB` (ısınmış başlangıç belleği ~110–140 MiB; sınırlı WORKBOOKS bellek bütçesi + TTL)
- Kamu erişim modunda `8 MiB` yükleme limiti, IP başına token-bucket hız sınırlayıcı ve dosya adı / IP içermeyen gizlilik logları.

---

## 3. Seçenek B: Doğrudan systemd + Nginx + Certbot (Docker'sız)

Python 3.9+ veya 3.11 bulunan herhangi bir Linux VPS'de `pip` gerekmeden çalıştırabilirsiniz:

```bash
cd /opt/EZFTIR
FTIR_PUBLIC_ORIGIN=https://ftir.mehmetsolak.cc \
FTIR_BIND=127.0.0.1 \
PORT=8766 \
python3 -m ftir_app.server --public --host 127.0.0.1 --port 8766
```

Ardından `deploy/nginx-ftir.mehmetsolak.cc.conf` dosyasını `/etc/nginx/sites-available/ftir.mehmetsolak.cc` yoluna kopyalayıp etkinleştirin ve `sudo certbot --nginx -d ftir.mehmetsolak.cc` çalıştırın.

---

## 4. Güncelleme ve Bakım

```bash
cd EZFTIR/deploy
docker compose build --no-cache ezftir
docker compose up -d
docker compose logs --tail=50 ezftir
```
