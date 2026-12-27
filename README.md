# Türkiye hava paketi

ECMWF IFS tahmininin (yaklaşık 9 km) Türkiye parçasını günde dört kez küçük bir dosyaya çevirir.
Dosyalar `veri` dalındadır: `bilgi.json` son paketi gösterir, bir önceki paket de saklanır.

Bu depo yalnız hava verisi ve onu hazırlayan kodu içerir; kullanıcı bilgisi yoktur.

## Paket biçimi (sürüm 1)

`paket-<koşu>.bin.gz`, gzip ile sıkıştırılmıştır:

1. `DHP1` (4 bayt), başlık uzunluğu (4 bayt, küçük uçlu)
2. Başlık (JSON): `kosu`, `z0` (ilk satırın zamanı, Unix), `saat` (satır sayısı), `katman` listesi
3. Katmanlar, başlıktaki sırayla. Her biri `saat x ny x nx` bayt; satırlar güneyden kuzeye. Her saat, bir önceki saatten farktır (mod 256).

| Katman | Anlamı | Adım |
|---|---|---|
| `y` | o saatte düşecek yağmur, mm | 0,1° |
| `k` | o saatte düşecek kar, cm | 0,1° |
| `t` | sıcaklık, °C | 0,2° |
| `h` | en kuvvetli rüzgâr hamlesi, km/sa | 0,2° |
| `u`, `v` | rüzgâr bileşenleri, km/sa | 0,3° |
| `f` | gök gürültülü fırtına olabilir (0/1), türetilmiş | 0,3° |

Değer: `tur` "kok" ise `(bayt/255)² x olcek`, "dog" ise `(bayt-128) x olcek`.

## Çalıştırma

```
pip install -r requirements.txt
python -m unittest test_paket
python paket.py cikti
```

GitHub, 60 gün hareketsiz kalan açık depolarda zamanlanmış işleri kapatabilir; Actions sayfasından yeniden açılır.

Kaynak ve lisans: [ATIF.md](ATIF.md)
