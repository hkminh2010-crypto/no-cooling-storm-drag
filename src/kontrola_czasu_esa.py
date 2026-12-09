"""
kontrola_czasu_esa.py — skala czasu w plikach ESA/TU Delft (interpretacja I12), bez danych gęstości w analizie.

Część A (metadane): dla każdego pliku dziennego ESA użytego w tabeli testu potwierdzającego (results/potwierdzajacy_pliki.csv,
  albo wszystkie pliki w data/raw/esa_dns/<produkt>/ dla produktów D025) — atrybut globalny „TIME SYSTEM”, typ danych
  zmiennej „time” (CDF_EPOCH) i jej atrybuty (UNITS, DESCRIPTION itd.).
Część B (sprawdzenie empiryczne): w dniach, dla których są oba zbiory tego samego satelity (Sutton v2.3 z czasem GPS → UTC,
  D011 pkt 2; TU Delft/ESA z czasem „UTC” wg metadanych), szukam przesunięcia δ ∈ [−40 s, +40 s], przy którym szerokość
  z TU Delft w chwili t_Sutton(UTC) + δ najlepiej zgadza się z szerokością Suttona (mediana |Δszer.|, wiersze |szer.| < 70°).
  δ ≈ 0 s: oba zbiory w tej samej skali (UTC). δ ≈ GPS − UTC (14–16 s): pliki TU Delft byłyby w GPS.
  Pliki do części B (CHAMP i GRACE-A TU Delft, kilka dni 2006–2010) zapisuję w data/raw/esa_dns_kontrola_czasu/.

Użycie:  python src/kontrola_czasu_esa.py   →  results/kontrola_czasu_esa.txt
"""

import io
import sys
import urllib.parse
import zipfile
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import inwentaryzacja_2006_2024 as inw  # noqa: E402
from potwierdzajacy_dane import wczytaj_sutton  # noqa: E402

PLIK_RAPORT = Path("results/kontrola_czasu_esa.txt")
PLIK_MANIFEST = Path("results/potwierdzajacy_pliki.csv")
FOLDER_B = Path("data/raw/esa_dns_kontrola_czasu")
PRODUKTY = ("T_GRACE1", "T_GRACEFO1", "T_SWC_POD", "T_SWA_POD")
# dni do części B: różne pory roku i różne GPS − UTC (14 s 2006–2008, 15 s 2009–2012-06, 16 s od 2012-07)
DNI_B = {"T_CHAMP": ("champ", ["2006-03-15", "2007-07-10", "2008-11-20", "2009-05-05", "2010-02-14"]),
         "T_GRACE1": ("graceA", ["2006-04-20", "2007-09-01", "2008-06-15", "2009-10-10", "2010-01-20", "2012-09-15"])}


def odczyt_cdf(dane: bytes, nazwa: str):
    import cdflib
    if nazwa.endswith(".ZIP"):
        with zipfile.ZipFile(io.BytesIO(dane)) as z:
            dane = z.read(next(n for n in z.namelist() if n.endswith(".cdf")))
    tmp = Path("/dev/shm") / f"kc_{nazwa}.cdf"
    tmp.write_bytes(dane)
    try:
        c = cdflib.CDF(str(tmp))
        g = c.globalattsget()
        vi = c.varinq("time")
        va = c.varattsget("time")
        t = cdflib.cdfepoch.to_datetime(c.varget("time")).astype("datetime64[ms]").astype(np.int64) / 1e3
        lat, lon = np.asarray(c.varget("latitude")), np.asarray(c.varget("longitude"))
    finally:
        tmp.unlink()
    ts = g.get("TIME SYSTEM", ["(brak)"])
    meta = {"TIME SYSTEM": ts[0] if ts else "(brak)", "typ": vi.Data_Type_Description,
            "atrybuty_time": "; ".join(f"{k}={v}" for k, v in sorted(va.items()) if k not in ("FILLVAL", "VALIDMIN", "VALIDMAX"))}
    return meta, pd.DataFrame({"t": t, "lat": lat, "lon": lon})


def czesc_a() -> list[str]:
    if PLIK_MANIFEST.exists():
        m = pd.read_csv(PLIK_MANIFEST)
        pliki = [inw.FOLDER_ESA / p / f for p, f in zip(m["produkt"], m["plik"]) if p in PRODUKTY]
        zrodlo = str(PLIK_MANIFEST)
    else:
        pliki = [p for prod in PRODUKTY if (inw.FOLDER_ESA / prod).exists()
                 for p in sorted((inw.FOLDER_ESA / prod).iterdir())]
        zrodlo = "wszystkie pliki w data/raw/esa_dns/<produkt>/"
    L = [f"A. Metadane plików ESA/TU Delft ({zrodlo}): {len(pliki)} plików"]
    for prod in PRODUKTY:
        pp = [p for p in pliki if p.parent.name == prod]
        if not pp:
            continue
        c_ts, c_typ, c_att = Counter(), Counter(), Counter()
        for p in pp:
            meta, _ = odczyt_cdf(p.read_bytes(), p.name)
            c_ts[meta["TIME SYSTEM"]] += 1
            c_typ[meta["typ"]] += 1
            c_att[meta["atrybuty_time"]] += 1
        L.append(f"  {prod} ({len(pp)} plików): TIME SYSTEM {dict(c_ts)}; typ zmiennej time {dict(c_typ)}")
        for a, n in c_att.items():
            L.append(f"      atrybuty zmiennej time ({n} plików): {a}")
    return L


def czesc_b() -> list[str]:
    inw.ESA = {k: v for k, v in inw.ESA.items() if k in DNI_B}
    inw.PLIK_LISTA_ESA = FOLDER_B / "lista_swarm_diss_kontrola_czasu.txt"
    lista = inw.lista_esa()
    L = ["B. Przesunięcie δ: szerokość TU Delft w t_Sutton(UTC) + δ a szerokość Suttona (|szer.| < 70°)"]
    for prod, (sat, dni) in DNI_B.items():
        dni = pd.to_datetime(dni)
        sut = wczytaj_sutton(sat, sorted({d.year for d in dni}))
        for d in dni:
            w = lista[(lista["produkt"] == prod) & (lista["dzien"] == d)]
            if w.empty:
                L.append(f"  {prod} {d:%Y-%m-%d}: brak pliku TU Delft")
                continue
            w = w.iloc[0]
            cel = FOLDER_B / prod / w["plik"]
            if not (cel.exists() and cel.stat().st_size == w["rozmiar"]):
                cel.parent.mkdir(parents=True, exist_ok=True)
                cel.write_bytes(inw.curl([f"{inw.URL}?do=download&file={urllib.parse.quote(w['sciezka'])}"]))
            meta, tud = odczyt_cdf(cel.read_bytes(), cel.name)
            tud = tud.sort_values("t")
            s0 = int(np.datetime64(d.date(), "s").astype(np.int64))
            s = sut[(sut["t"] >= s0 + 600) & (sut["t"] < s0 + 86400 - 600) & (sut["lat"].abs() < 70)]
            if s.empty:
                L.append(f"  {prod} vs Sutton {sat} {d:%Y-%m-%d}: brak wierszy Suttona w tym dniu")
                continue
            ts = s["t"].to_numpy(float) + s["sek_gps"].to_numpy() % 1      # część ułamkowa sekundy z pliku
            delty = np.arange(-40, 40.01, 0.5)
            mad = [np.median(np.abs(np.interp(ts + dd, tud["t"], tud["lat"]) - s["lat"].to_numpy())) for dd in delty]
            k = int(np.argmin(mad))
            gu = int(inw.gps_utc(np.array([s0]))[0])
            L.append(f"  {prod} vs Sutton {sat} {d:%Y-%m-%d} (GPS−UTC = {gu} s; TIME SYSTEM: {meta['TIME SYSTEM']}): "
                     f"δ_min = {delty[k]:+.1f} s, mediana |Δszer.| przy δ_min {mad[k]:.3f}°, przy δ = 0: "
                     f"{mad[np.argmin(np.abs(delty))]:.3f}°, przy δ = +{gu}: {mad[np.argmin(np.abs(delty - gu))]:.3f}° "
                     f"(n = {len(s)})")
    return L


def main():
    L = ["KONTROLA SKALI CZASU W PLIKACH ESA/TU DELFT (I12)", ""] + czesc_a() + [""] + czesc_b()
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
