# agrohektar-gerk

Meje GERK za celo Slovenijo v kvadratih za aplikacijo **AgroHektar** (iOS, Android) — za delo brez signala in kadar spletna storitev GERK (geohub.gov.si) ne deluje.

- **Vir:** Ministrstvo za kmetijstvo, gozdarstvo in prehrano (MKGP), Register kmetijskih gospodarstev — `GERK_RKG_30jun_<leto>.zip` z [podatki.gov.si](https://podatki.gov.si) / rkg.gov.si. Stanje na 30. 6. posameznega leta.
- **Obdelava:** koordinate pretvorjene iz D96/TM (EPSG:3794) v WGS84, meje poenostavljene na ~1 m, samo zunanji obroč; razrez na kvadrate 0,1° × 0,1°. Skripta: [`build_tiles.py`](build_tiles.py).
- **Vsebina:** `v1/index.json` (seznam kvadratov) in `v1/tiles/<lat>_<lon>.bin` (raw DEFLATE, zapis `GKT1` — opis v `build_tiles.py`).

Podatki so informativni; uradni vir je Register kmetijskih gospodarstev.

## Letna posodobitev

```bash
python3 -m venv .venv && .venv/bin/pip install pyshp pyproj numpy
curl -O https://rkg.gov.si/razno/portal_analysis/GERK_RKG_30jun_2027.zip && unzip GERK_RKG_30jun_2027.zip
.venv/bin/python build_tiles.py GERK_RKG_30jun_2027.shp GERK_RKG_30jun_2027
git add v1 && git commit -m "GERK 30. 6. 2027" && git push
```
