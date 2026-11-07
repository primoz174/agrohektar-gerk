#!/usr/bin/env python3
"""GERK za celo Slovenijo → kvadrati za aplikacijo AgroHektar (iOS in Android).

Vir: MKGP, https://rkg.gov.si/razno/portal_analysis/GERK_RKG_30jun_<leto>.zip
(podatki.gov.si; stanje na 30. 6., izide ~septembra).

Uporaba (enkrat na leto, ko izide nova datoteka):
    python3 -m venv .venv && .venv/bin/pip install pyshp pyproj numpy
    .venv/bin/python build_tiles.py GERK_RKG_30jun_2026.shp GERK_RKG_30jun_2026
    git add v1 && git commit -m "GERK 30. 6. 2026" && git push

Izhod v `v1/`:
    index.json            seznam kvadratov z velikostjo (aplikacija ga prebere prva)
    tiles/<lat>_<lon>.bin kvadrat 0,1° × 0,1°, raw deflate (RFC 1951, brez glave)

Zapis kvadrata po razširitvi (little-endian, varint = LEB128 brez predznaka):
    "GKT1"
    varint  število opisov rabe, nato za vsakega: varint dolžina + UTF-8
    varint  število GERK
    za vsak GERK:
        varint pid, varint indeks rabe, varint površina (m², zaokroženo),
        varint število oglišč, nato oglišča kot zigzag varint razlike
        (lat, lon) v mikrostopinjah. Razlika teče od prejšnjega oglišča, tudi
        čez meje GERK-ov; začetek je jugozahodni vogal kvadrata.
GERK pripada kvadratu, v katerem je povprečje njegovih oglišč. Samo zunanji obroč
prvega dela, poenostavljen na 1 m (Douglas–Peucker) — enako kot spletna poizvedba
v aplikaciji (`maxAllowableOffset` ≈ 1 m).
"""
import sys, os, json, math, zlib, collections, datetime
import numpy as np
import shapefile
from pyproj import Transformer

TILE_DEG = 0.1
TOL_M = 1.0
FORMAT = "GKT1"


def dp(pts, tol):
    n = len(pts)
    if n <= 4:
        return pts
    keep = np.zeros(n, bool)
    keep[0] = keep[-1] = True
    stack = [(0, n - 1)]
    while stack:
        a, b = stack.pop()
        if b <= a + 1:
            continue
        p, q = pts[a], pts[b]
        seg = pts[a + 1:b]
        d = q - p
        L = math.hypot(d[0], d[1])
        if L == 0:
            dist = np.hypot(*(seg - p).T)
        else:
            dist = np.abs(d[0] * (seg[:, 1] - p[1]) - d[1] * (seg[:, 0] - p[0])) / L
        i = int(np.argmax(dist))
        if dist[i] > tol:
            m = a + 1 + i
            keep[m] = True
            stack.append((a, m))
            stack.append((m, b))
    out = pts[keep]
    return out if len(out) >= 4 else pts


def varint(v, buf):
    assert v >= 0
    while v >= 0x80:
        buf.append((v & 0x7F) | 0x80)
        v >>= 7
    buf.append(v)


def zigzag(v):
    return (v << 1) ^ (v >> 63)


def main(shp_path, dataset):
    tr = Transformer.from_crs("EPSG:3794", "EPSG:4326", always_xy=True)
    r = shapefile.Reader(shp_path, encoding="cp1250")
    fields = [f[0] for f in r.fields[1:]]
    i_pid, i_area, i_raba = fields.index("GERK_PID"), fields.index("AREA"), fields.index("OPIS_RABE")

    tiles = collections.defaultdict(list)
    for sr in r.iterShapeRecords():
        shp, rec = sr.shape, sr.record
        if not shp.points:
            continue
        end = shp.parts[1] if len(shp.parts) > 1 else len(shp.points)
        ring = dp(np.asarray(shp.points[:end], float), TOL_M)
        if len(ring) < 4:
            continue
        lon, lat = tr.transform(ring[:, 0], ring[:, 1])
        la = np.round(np.asarray(lat) * 1e6).astype(np.int64)
        lo = np.round(np.asarray(lon) * 1e6).astype(np.int64)
        # Zaprt obroč (zadnje = prvo) aplikacija ne potrebuje.
        if la[0] == la[-1] and lo[0] == lo[-1]:
            la, lo = la[:-1], lo[:-1]
        if len(la) < 3:
            continue
        pid = int(rec[i_pid])
        assert 0 < pid < 2**31, pid
        key = (math.floor(la.mean() / 1e6 / TILE_DEG), math.floor(lo.mean() / 1e6 / TILE_DEG))
        tiles[key].append((pid, str(rec[i_raba]).strip(), float(rec[i_area]), la, lo))

    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "v1")
    tile_dir = os.path.join(out_dir, "tiles")
    os.makedirs(tile_dir, exist_ok=True)
    for f in os.listdir(tile_dir):
        os.remove(os.path.join(tile_dir, f))

    index_tiles = {}
    total_bytes = total_gerk = 0
    for (ty, tx), recs in sorted(tiles.items()):
        recs.sort(key=lambda x: x[0])
        rabe = sorted({x[1] for x in recs})
        ridx = {s: i for i, s in enumerate(rabe)}
        b = bytearray(FORMAT.encode())
        varint(len(rabe), b)
        for s in rabe:
            e = s.encode("utf-8")
            varint(len(e), b)
            b += e
        varint(len(recs), b)
        plat, plon = round(ty * TILE_DEG * 1e6), round(tx * TILE_DEG * 1e6)
        for pid, raba, area, la, lo in recs:
            varint(pid, b)
            varint(ridx[raba], b)
            varint(int(round(area)), b)
            varint(len(la), b)
            for a, o in zip(la.tolist(), lo.tolist()):
                varint(zigzag(a - plat), b)
                varint(zigzag(o - plon), b)
                plat, plon = a, o
        c = zlib.compressobj(9, zlib.DEFLATED, -15)
        data = c.compress(bytes(b)) + c.flush()
        name = f"{ty}_{tx}"
        with open(os.path.join(tile_dir, name + ".bin"), "wb") as fh:
            fh.write(data)
        index_tiles[name] = {"bytes": len(data), "count": len(recs)}
        total_bytes += len(data)
        total_gerk += len(recs)

    index = {
        "format": FORMAT,
        "dataset": dataset,
        "source": "MKGP, Register kmetijskih gospodarstev (rkg.gov.si), stanje 30. 6.",
        "generated": datetime.date.today().isoformat(),
        "tileDeg": TILE_DEG,
        "totalBytes": total_bytes,
        "totalCount": total_gerk,
        "tiles": index_tiles,
    }
    with open(os.path.join(out_dir, "index.json"), "w") as fh:
        json.dump(index, fh, ensure_ascii=False, separators=(",", ":"))
    print(f"{len(index_tiles)} kvadratov, {total_gerk} GERK, {total_bytes/1e6:.1f} MB")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
