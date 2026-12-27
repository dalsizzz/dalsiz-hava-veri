#!/usr/bin/env python3
"""ECMWF IFS (yaklaşık 9 km) açık tahmininden Türkiye'yi keser, küçük bir pakete çevirir.

Kaynak: Open-Meteo'nun herkese açık veri deposu (CC BY 4.0), asıl veri ECMWF açık verisi (CC BY 4.0).
Kullanım: paket.py ÇIKTI_KLASÖRÜ [--zorla]
Klasörde bu koşunun paketi zaten varsa bir şey yapmaz. Eksik ya da mantıksız veri varsa hata verip çıkar;
yarım paket yazılmaz, önceki paket olduğu gibi kalır.
"""
import gzip, hashlib, json, os, struct, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone
import numpy as np
import omfiles

KOK = 'https://openmeteo.s3.amazonaws.com/data_spatial/ecmwf_ifs/'
KUTU = (25.4, 35.4, 45.2, 42.6)      # batı, güney, doğu, kuzey
ILK, SAAT = 4, 66                    # koşu başından kaç saat sonra başlar, kaç saatlik satır
SU_KAR = 0.7                         # 1 mm su yaklaşık 0,7 cm kar
DEGISKEN = ['temperature_2m', 'precipitation', 'snowfall_water_equivalent', 'cape', 'wind_u_component_10m', 'wind_v_component_10m', 'wind_gusts_10m']
SINIR = {'temperature_2m': (-60, 60), 'precipitation': (0, 300), 'snowfall_water_equivalent': (0, 300), 'cape': (0, 12000),
         'wind_u_component_10m': (-90, 90), 'wind_v_component_10m': (-90, 90), 'wind_gusts_10m': (0, 120)}
# ad: (adım °, kodlama, ölçek). 'kok': değer = (bayt/255)^2 * ölçek · 'dog': değer = (bayt-128) * ölçek
KATMAN = {'y': (0.1, 'kok', 40), 'k': (0.1, 'kok', 15), 't': (0.2, 'dog', 0.5), 'u': (0.3, 'dog', 2), 'v': (0.3, 'dog', 2), 'h': (0.2, 'dog', 2), 'f': (0.3, 'dog', 1)}


def al(adres, aralik=None, deneme=4):
    for d in range(deneme):
        try:
            i = urllib.request.Request(adres, headers={'User-Agent': 'hava-paketi/1', **({'Range': f'bytes={aralik[0]}-{aralik[1]-1}'} if aralik else {})})
            with urllib.request.urlopen(i, timeout=60) as r: return r.read(), r.headers
        except Exception:
            if d == deneme - 1: raise
            time.sleep(3 * 2 ** d)


class Uzak:
    """omfiles için aralıklı okuyucu: yüzlerce küçük istek yerine 1 MB'lık parçalar okur."""
    PARCA = 1 << 20
    def __init__(s): s.boy, s.on = {}, {}
    def size(s, path):
        if path not in s.boy: s.boy[path] = int(al(path, (0, 1))[1]['Content-Range'].split('/')[1])
        return s.boy[path]
    def cat_file(s, path, start=None, end=None, **_):
        b = start or 0; e = min(end or s.size(path), s.size(path)); o = bytearray()
        while b < e:
            p = b // s.PARCA
            if (path, p) not in s.on: s.on[path, p] = al(path, (p * s.PARCA, min(s.size(path), (p + 1) * s.PARCA)))[0]
            q = s.on[path, p][b - p * s.PARCA:e - p * s.PARCA]
            if not q: raise IOError('kısa okuma')
            o += q; b += len(q)
        return bytes(o)


class Gauss:
    """O1280 indirgenmiş Gauss ızgarası: kuzeyden güneye 2560 satır, satırda 20-5136 nokta."""
    N = 1280
    def __init__(s, kutu):
        r = np.arange(2 * s.N)
        s.nx = np.where(r < s.N, 20 + r * 4, (2 * s.N - r - 1) * 4 + 20)
        s.bas = np.concatenate([[0], np.cumsum(s.nx)])
        s.dy = 180 / (2 * s.N + .5)
        s.enlem = (s.N - r - 1) * s.dy + s.dy / 2
        w = np.where((s.enlem > kutu[1] - .2) & (s.enlem < kutu[3] + .2))[0]
        s.ilk, s.son = int(s.bas[w[0]]), int(s.bas[w[-1] + 1])
    def agirlik(s, boylam, enlem):
        """Her hedef nokta için 4 kaynak sıra numarası ve ağırlığı (iki doğrusal)."""
        X, Y = np.meshgrid(boylam, enlem); X, Y = X.ravel(), Y.ravel()
        a = np.floor((s.enlem[0] - Y) / s.dy).astype(int)   # hemen kuzeydeki satır
        wy = (s.enlem[a] - Y) / s.dy
        I, W = [], []
        for satir, ws in ((a, 1 - wy), (a + 1, wy)):
            x = (X % 360) / 360 * s.nx[satir]; q = np.floor(x).astype(int); f = x - q
            for k, wx in ((q, 1 - f), (q + 1, f)): I.append(s.bas[satir] + k % s.nx[satir] - s.ilk); W.append(ws * wx)
        return np.stack(I), np.stack(W)


def kafes(adim):
    nx, ny = round((KUTU[2] - KUTU[0]) / adim) + 1, round((KUTU[3] - KUTU[1]) / adim) + 1
    return KUTU[0] + np.arange(nx) * adim, KUTU[1] + np.arange(ny) * adim


def saat_oku(adres, gauss, ilk):
    u = Uzak(); r = omfiles.OmFileReader.from_fsspec(u, adres); c = {}
    for v in DEGISKEN:
        if ilk and v in ('precipitation', 'snowfall_water_equivalent'): continue
        d = r.get_child_by_name(v).read_array((slice(0, 1), slice(gauss.ilk, gauss.son)))[0].astype(np.float32)
        a, b = SINIR[v]
        if np.isnan(d).any() or d.min() < a - 1 or d.max() > b: raise ValueError(f'{adres}: {v} mantıksız ({np.nanmin(d)}..{np.nanmax(d)}, boş {int(np.isnan(d).sum())})')
        c[v] = d
    return c


def kodla(a, tur, olcek):
    b = np.sqrt(np.clip(a / olcek, 0, 1)) * 255 if tur == 'kok' else np.clip(a / olcek + 128, 0, 255)
    return np.rint(b).astype(np.uint8)


def paketle(kosu, veri, gauss):
    """veri[i]: ILK+i. saatin dosyası, i = 0..SAAT. Dosyadaki yağış ÖNCEKİ saatin toplamıdır; bir satır geri kaydırılır."""
    agr = {ad: gauss.agirlik(*kafes(ad)) for ad in {k[0] for k in KATMAN.values()}}
    def g(alan, adim): i, w = agr[adim]; return (alan[i] * w).sum(0)
    bas, govde = [], b''
    for ad, (adim, tur, olcek) in KATMAN.items():
        s = []
        for i in range(SAAT):
            v, sonra = veri[i], veri[i + 1]
            kar = np.minimum(sonra['snowfall_water_equivalent'], sonra['precipitation'])
            alan = {'y': lambda: np.maximum(0, sonra['precipitation'] - kar), 'k': lambda: kar * SU_KAR, 't': lambda: v['temperature_2m'],
                    'u': lambda: v['wind_u_component_10m'] * 3.6, 'v': lambda: v['wind_v_component_10m'] * 3.6, 'h': lambda: sonra['wind_gusts_10m'] * 3.6,
                    # Gök gürültüsü kodu dosyada yok: kararsızlık (CAPE) ve yağış birlikteyse "olabilir"
                    'f': lambda: ((v['cape'] >= 400) & (sonra['precipitation'] >= .5)).astype(np.float32)}[ad]()
            q = g(alan, adim); s.append(kodla(q >= .5 if ad == 'f' else q, tur, olcek))
        s = np.stack(s); x, y = kafes(adim)
        fark = np.diff(s.astype(np.int16), axis=0, prepend=0).astype(np.uint8)   # saatler arası fark daha iyi sıkışır
        bas.append({'ad': ad, 'x0': float(round(x[0], 3)), 'y0': float(round(y[0], 3)), 'adim': adim, 'nx': len(x), 'ny': len(y), 'tur': tur, 'olcek': olcek}); govde += fark.tobytes()
    b = json.dumps({'surum': 1, 'model': 'ecmwf_ifs', 'kosu': kosu, 'z0': kosu + ILK * 3600, 'saat': SAAT, 'katman': bas,
                    'kaynak': 'Open-Meteo.com (CC BY 4.0), ECMWF (CC BY 4.0); kesildi ve sadeleştirildi'}, ensure_ascii=False, separators=(',', ':')).encode()
    return gzip.compress(b'DHP1' + struct.pack('<I', len(b)) + b + govde, 9, mtime=0)


def ac(ham):
    """Paketi geri açar (sınama için): (başlık, {ad: [saat][satır güneyden kuzeye][sütun]})"""
    d = gzip.decompress(ham); assert d[:4] == b'DHP1'
    n = struct.unpack('<I', d[4:8])[0]; b = json.loads(d[8:8 + n]); p = 8 + n; c = {}
    for k in b['katman']:
        m = b['saat'] * k['ny'] * k['nx']
        a = np.cumsum(np.frombuffer(d, np.uint8, m, p).reshape(b['saat'], k['ny'], k['nx']), axis=0, dtype=np.uint8).astype(np.float32); p += m
        c[k['ad']] = (a / 255) ** 2 * k['olcek'] if k['tur'] == 'kok' else (a - 128) * k['olcek']
    assert p == len(d); return b, c


def main(cikti, zorla=False):
    son = json.loads(al(KOK + 'latest.json')[0])
    if not son.get('completed'): print('koşu henüz tamamlanmamış'); return
    z = datetime.fromisoformat(son['reference_time'].replace('Z', '+00:00')); kosu = int(z.timestamp())
    bilgi = os.path.join(cikti, 'bilgi.json'); eski = json.load(open(bilgi)) if os.path.exists(bilgi) else {}
    if eski.get('kosu', 0) >= kosu and not zorla: print('bu koşu zaten yayında:', z); return
    if time.time() - kosu > 20 * 3600: raise SystemExit('kaynaktaki koşu çok eski')
    gauss = Gauss(KUTU)
    adres = [f'{KOK}{z:%Y/%m/%d/%H%M}Z/{z + timedelta(hours=ILK + i):%Y-%m-%dT%H%M}.om' for i in range(SAAT + 1)]
    with ThreadPoolExecutor(8) as e: veri = list(e.map(lambda i: saat_oku(adres[i], gauss, False), range(SAAT + 1)))
    ham = paketle(kosu, veri, gauss); b, c = ac(ham)
    assert -45 < c['t'].min() and c['t'].max() < 55 and not (c['y'] < 0).any()
    ad = f'paket-{kosu}.bin.gz'; os.makedirs(cikti, exist_ok=True)
    tut = {ad, eski.get('dosya')}
    for d in os.listdir(cikti):
        if d.startswith('paket-') and d not in tut: os.remove(os.path.join(cikti, d))
    with open(os.path.join(cikti, ad), 'wb') as d: d.write(ham)
    with open(bilgi + '.yeni', 'w') as d: json.dump({'surum': 1, 'model': 'ecmwf_ifs', 'kosu': kosu, 'uretim': int(time.time()), 'z0': b['z0'], 'saat': b['saat'], 'dosya': ad, 'boyut': len(ham), 'sha256': hashlib.sha256(ham).hexdigest(), 'onceki': eski.get('dosya') if eski.get('dosya') != ad else eski.get('onceki')}, d, indent=1)
    os.replace(bilgi + '.yeni', bilgi)
    print(f'{z:%d.%m.%Y %H}Z koşusu, {b["saat"]} saat, {len(ham) / 1024:.0f} KB · en çok yağmur {c["y"].max():.1f} mm/sa, kar {c["k"].max():.1f} cm/sa, sıcaklık {c["t"].min():.0f}..{c["t"].max():.0f}')


if __name__ == '__main__':
    if len(sys.argv) < 2: raise SystemExit(__doc__)
    main(sys.argv[1], '--zorla' in sys.argv)
