"""
inwentaryzacja_2006_2024.py — dostępność danych gęstości dla testu potwierdzającego (burze 2006–2024, D012).

Liczy WYŁĄCZNIE dostępność danych: które zbiory i satelity mają dane w jakich latach, na jakiej wysokości
leci satelita i ile burz z katalogu 2002–2024 (t₀ w latach 2006–2024) ma pełne pokrycie każdym z nich.
NIE liczy y (§5.3), żadnej wielkości gęstości w oknach burz ani A_NO; nie czyta pliku A_NO.
Wartość gęstości jest używana tylko do sprawdzenia, czy wiersz jest ważny (skończona, 0 < ρ < 1 kg/m³,
flaga walidacji), wysokość — do opisu orbity.

Źródła:
  S  Sutton v2.3, Zenodo 10.5281/zenodo.13287614 — CHAMP 2001–2010, GRACE-A i GRACE-B 2002–2012, ASCII,
     przedziały 3° szerokości; archiwa 2006–2012 w data/raw/sutton_v2.3/ (MD5 z rekordu Zenodo).
  T  TU Delft (TOLEOS V1 i produkty Swarm DNS, PROCESSING_CENTRE = Delft University of Technology),
     dystrybuowane przez ESA Swarm DISS (https://swarm-diss.eo.esa.int): CHAMP, GRACE 1/2, GOCE, GRACE-FO 1
     (folder Multimission) i Swarm A/B/C (DNSxACC, DNSxPOD; folder Level2daily/Latest_baselines).
     Serwer thermosphere.tudelft.nl w dniu inwentaryzacji: HTTP 503 / zerwane połączenia.

Pełne pokrycie — reguła D011 pkt 8 bez zmian: okno [t₀ − 72 h, t₀ + 72 h) UTC, 48 bloków po 3 h, blok pokryty
przy ≥ 50% nominalnej liczby wierszy (mediana wierszy na dzień / 8), pełne = 48/48. Informacyjnie także
[t₀ − 120 h, t₀) (40 bloków; okno tła −5…−1 z pilotażu).
Wiersz ważny (interpretacja dla zbiorów TU Delft, które — inaczej niż Sutton — mają stałą siatkę czasu
i wartości puste/flagowane):  W1 = gęstość skończona i 0 < ρ < 1;  W2 = W1 i flaga walidacji = 0
(dla DNSxACC Swarm flagi nie ma, więc W2 = W1). Dla Suttona wiersz = wiersz pliku po usunięciu duplikatów
(D011 pkt 4), jak w pilotażu.

Użycie:  python src/inwentaryzacja_2006_2024.py            # pobiera brakujące pliki ESA i liczy
"""

import io
import json
import re
import subprocess
import sys
import tarfile
import urllib.parse
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

PLIK_KATALOG = Path("results/katalog_burz_2002_2024_laczenie24h.csv")
FOLDER_ESA = Path("data/raw/esa_dns")
FOLDER_SUTTON = Path("data/raw/sutton_v2.3")
PLIK_LISTA_ESA = FOLDER_ESA / "lista_swarm_diss.txt"
PLIK_PODSUM = FOLDER_ESA / "podsumowanie_plikow.csv"
PLIK_WYNIK = Path("results/inwentaryzacja_2006_2024_burze.csv")
PLIK_RAPORT = Path("results/inwentaryzacja_2006_2024.txt")
PLIK_MANIFEST = Path("results/inwentaryzacja_2006_2024_pliki.csv")
URL = "https://swarm-diss.eo.esa.int/"
ROK_OD, ROK_DO = 2006, 2024
BLOK_H, N_BLOKOW, N_BLOKOW_M5 = 3, 48, 40
PROG_BLOKU = 0.5

# produkt → (folder na Swarm DISS, wzorzec nazwy, opis)
ESA = {
    "T_CHAMP":    ("swarm/Multimission/CHAMP/DNS", r"CH_OPER_DNS_ACC_2_", "CHAMP (TU Delft, ACC)"),
    "T_GRACE1":   ("swarm/Multimission/GRACE/DNS/Sat_1", r"GR_OPER_DNS1ACC_2_", "GRACE-A (TU Delft, ACC)"),
    "T_GRACE2":   ("swarm/Multimission/GRACE/DNS/Sat_2", r"GR_OPER_DNS2ACC_2_", "GRACE-B (TU Delft, ACC)"),
    "T_GOCE":     ("swarm/Multimission/GOCE/DNS", r"GO_OPER_DNS_ACC_2_", "GOCE (TU Delft, ACC)"),
    "T_GRACEFO1": ("swarm/Multimission/GRACE-FO/DNS/Sat_1", r"GF_OPER_DNS1ACC_2_", "GRACE-FO 1 (TU Delft, ACC)"),
    "T_SWA_ACC":  ("swarm/Level2daily/Latest_baselines/DNS/ACC/Sat_A", r"SW_OPER_DNSAACC_2_", "Swarm A (ACC)"),
    "T_SWB_ACC":  ("swarm/Level2daily/Latest_baselines/DNS/ACC/Sat_B", r"SW_OPER_DNSBACC_2_", "Swarm B (ACC)"),
    "T_SWC_ACC":  ("swarm/Level2daily/Latest_baselines/DNS/ACC/Sat_C", r"SW_OPER_DNSCACC_2_", "Swarm C (ACC)"),
    "T_SWA_POD":  ("swarm/Level2daily/Latest_baselines/DNS/POD/Sat_A", r"SW_OPER_DNSAPOD_2_", "Swarm A (POD)"),
    "T_SWB_POD":  ("swarm/Level2daily/Latest_baselines/DNS/POD/Sat_B", r"SW_OPER_DNSBPOD_2_", "Swarm B (POD)"),
    "T_SWC_POD":  ("swarm/Level2daily/Latest_baselines/DNS/POD/Sat_C", r"SW_OPER_DNSCPOD_2_", "Swarm C (POD)"),
}
SUTTON = {"S_CHAMP": ("champ", "CHAMP (Sutton v2.3)"), "S_GRACEA": ("graceA", "GRACE-A (Sutton v2.3)"),
          "S_GRACEB": ("graceB", "GRACE-B (Sutton v2.3)")}
# Kolejność wyboru satelity dla burzy ze SZKICU D025 pkt 2 (autor): pierwszy z pełnym pokryciem.
# Szkic nie mówi, który produkt Swarm (ACC czy POD) — liczone trzy warianty; krotka = „którykolwiek z”.
KOLEJNOSCI = {
    "ACC_lub_POD": ["S_CHAMP", "S_GRACEA", "T_GRACE1", "T_GRACEFO1", ("T_SWC_ACC", "T_SWC_POD"),
                    ("T_SWA_ACC", "T_SWA_POD")],
    "POD": ["S_CHAMP", "S_GRACEA", "T_GRACE1", "T_GRACEFO1", "T_SWC_POD", "T_SWA_POD"],
    "ACC": ["S_CHAMP", "S_GRACEA", "T_GRACE1", "T_GRACEFO1", "T_SWC_ACC", "T_SWA_ACC"],
}
# GPS − UTC od podanej daty UTC (IERS Bulletin C)
GPS_MINUS_UTC = [("1999-01-01", 13), ("2006-01-01", 14), ("2009-01-01", 15), ("2012-07-01", 16)]


# ---------------------------------------------------------------- katalog i potrzebne dni
def katalog() -> pd.DataFrame:
    kat = pd.read_csv(PLIK_KATALOG, parse_dates=["t0"])
    return kat[(kat["t0"].dt.year >= ROK_OD) & (kat["t0"].dt.year <= ROK_DO)].reset_index(drop=True)


def potrzebne_dni(kat: pd.DataFrame) -> set:
    """Dni UTC zachodzące na [t₀ − 120 h, t₀ + 72 h), z zapasem 1 dnia z obu stron."""
    dni = set()
    for t0 in kat["t0"]:
        dni.update(pd.date_range((t0 - pd.Timedelta(hours=120)).normalize() - pd.Timedelta(days=1),
                                 (t0 + pd.Timedelta(hours=72)).normalize() + pd.Timedelta(days=1), freq="D"))
    return dni


# ---------------------------------------------------------------- ESA Swarm DISS
def curl(args: list[str]) -> bytes:
    for _ in range(4):
        r = subprocess.run(["curl", "-sS", "-f", "--retry", "3", "--max-time", "600"] + args, capture_output=True)
        if r.returncode == 0:
            return r.stdout
    raise RuntimeError(f"curl {args[-1]}: {r.stderr.decode()[:200]}")


def lista_esa() -> pd.DataFrame:
    if not PLIK_LISTA_ESA.exists():
        wiersze = []

        def ls(p):
            u = f"{URL}?do=list&maxfiles=10000&pos=0&file={urllib.parse.quote(p)}"
            for r in json.loads(curl([u]))["results"]:
                if r["is_dir"]:
                    ls(r["path"])
                else:
                    wiersze.append(f"{r['path']} {r['size']}")
        for folder, _, _ in ESA.values():
            ls(folder)
        PLIK_LISTA_ESA.parent.mkdir(parents=True, exist_ok=True)
        PLIK_LISTA_ESA.write_text("\n".join(wiersze) + "\n")
    df = pd.read_csv(PLIK_LISTA_ESA, sep=" ", names=["sciezka", "rozmiar"])
    df["plik"] = df["sciezka"].str.split("/").str[-1]
    m = df["plik"].str.extract(r"^(.+?)_2__(\d{8})T\d{6}_(\d{8})T\d{6}_(\d{4})\.(cdf|ZIP)$")
    df["typ"], df["dzien"], df["wersja"] = m[0], pd.to_datetime(m[1], format="%Y%m%d"), m[3]
    df = df.dropna(subset=["typ"])
    wynik = []
    for prod, (folder, wzor, _) in ESA.items():
        d = df[df["sciezka"].str.startswith(folder + "/") & df["plik"].str.startswith(wzor)].copy()
        d = d.sort_values(["dzien", "wersja"]).drop_duplicates("dzien", keep="last")  # najnowsza wersja dnia
        d["produkt"] = prod
        wynik.append(d)
    return pd.concat(wynik, ignore_index=True)


def czytaj_cdf(dane: bytes, nazwa: str) -> dict:
    import cdflib
    if nazwa.endswith(".ZIP"):
        with zipfile.ZipFile(io.BytesIO(dane)) as z:
            dane = z.read(next(n for n in z.namelist() if n.endswith(".cdf")))
    tmp = Path("/dev/shm" if Path("/dev/shm").exists() else "/tmp") / f"inw_{nazwa}.cdf"
    tmp.write_bytes(dane)
    try:
        c = cdflib.CDF(str(tmp))
        zv = c.cdf_info().zVariables
        t = cdflib.cdfepoch.to_datetime(c.varget("time")).astype("datetime64[s]").astype(np.int64)
        rho = np.asarray(c.varget("density"), dtype=float)
        h = np.asarray(c.varget("altitude"), dtype=float) / 1e3
        flaga = np.asarray(c.varget("validity_flag")) if "validity_flag" in zv else np.zeros(len(t), int)
        system = c.globalattsget().get("TIME SYSTEM", ["?"])
    finally:
        tmp.unlink()
    w1 = np.isfinite(rho) & (rho > 0) & (rho < 1)
    return {"t": t, "w1": w1, "w2": w1 & (flaga == 0), "h": h, "czas": system[0] if system else "?"}


def godzinowo(t: np.ndarray) -> pd.Series:
    """Liczba wierszy w każdej pełnej godzinie UTC (indeks: godziny od 1970-01-01)."""
    return pd.Series(t // 3600).value_counts()


def podsumuj_esa(rekord: dict) -> dict:
    """Pobiera jeden dzień (zapisuje w data/raw/esa_dns/<produkt>/) i zwraca liczby wierszy w 8 blokach 3 h."""
    wiersz = SimpleNamespace(**rekord)
    cel = FOLDER_ESA / wiersz.produkt / wiersz.plik
    if not cel.exists():
        cel.parent.mkdir(parents=True, exist_ok=True)
        dane = curl([f"{URL}?do=download&file={urllib.parse.quote(wiersz.sciezka)}"])
        if len(dane) != wiersz.rozmiar:
            raise RuntimeError(f"rozmiar {wiersz.plik}: {len(dane)} ≠ {wiersz.rozmiar}")
        cel.write_bytes(dane)
    d = czytaj_cdf(cel.read_bytes(), wiersz.plik)
    return {"produkt": wiersz.produkt, "plik": wiersz.plik, "wierszy": len(d["t"]), "czas": d["czas"],
            "g_w1": godzinowo(d["t"][d["w1"]]), "g_w2": godzinowo(d["t"][d["w2"]]),
            "t_h": d["t"][::60], "h": d["h"][::60]}       # wysokość: co 60. wiersz (opis orbity)


# ---------------------------------------------------------------- Sutton v2.3
def gps_utc(t_gps: np.ndarray) -> np.ndarray:
    out = np.full(len(t_gps), -1)
    for od, dt in GPS_MINUS_UTC:
        out[t_gps >= np.datetime64(od, "s").astype(np.int64) + dt] = dt
    assert (out >= 0).all()
    return out


def sutton(sat: str, dni: set) -> dict | None:
    t_all, h_all, dzien_all, pliki = [], [], [], []
    lata = sorted({d.year for d in dni})
    for rok in lata:
        arch = FOLDER_SUTTON / f"Density_{sat}_3deg_{rok}_v2.3.ascii.tar.gz"
        if not arch.exists():
            continue
        pliki.append(arch.name)
        with tarfile.open(arch) as tar:
            for m in tar.getmembers():
                if not m.isfile() or not m.name.endswith(".ascii"):
                    continue
                rr, ddd = Path(m.name).stem.split("_")[-2:]
                dzien = pd.Timestamp(f"20{rr}-01-01") + pd.Timedelta(days=int(ddd) - 1)
                linie = tar.extractfile(m).read().decode("ascii").splitlines()[2:]
                tok = [l.split() for l in linie if l.strip()]
                tok = [t for t in tok if len(t) == 19]
                a = pd.DataFrame(np.array(tok, dtype=float)).drop_duplicates()  # D011 pkt 4
                t_gps = (np.datetime64(dzien.date(), "s").astype(np.int64) + a[2].to_numpy()).astype(np.int64)
                t_all.append(t_gps - gps_utc(t_gps))
                h_all.append(a[6].to_numpy())
                dzien_all.append(np.full(len(a), np.datetime64(dzien.date(), "D")))
    if not t_all:
        return None
    t, h, dz = np.concatenate(t_all), np.concatenate(h_all), np.concatenate(dzien_all)
    o = np.argsort(t)
    return {"t": t[o], "h": h[o], "dzien": dz[o], "pliki": pliki}


# ---------------------------------------------------------------- pokrycie
def pelne(out: pd.DataFrame, prod: str, war: str = "w2") -> pd.Series:
    """Flaga pełnego pokrycia produktu (Sutton: zawsze W1 = W2)."""
    kol = f"pelne_{prod}_{'w1' if prod.startswith('S_') else war}"
    return out[kol].astype(bool) if kol in out else pd.Series(False, index=out.index)


def przypisz(out: pd.DataFrame, kolejnosc: list, war: str = "w2") -> pd.Series:
    """Satelita dla burzy: pierwszy produkt z pełnym pokryciem wg kolejności; NaN, gdy żaden."""
    sat = pd.Series(np.nan, index=out.index, dtype=object)
    for poz in kolejnosc:
        grupa = poz if isinstance(poz, tuple) else (poz,)
        m = np.logical_or.reduce([pelne(out, p, war) for p in grupa]) & sat.isna()
        sat[m] = "|".join(grupa)
    return sat


def bloki(godz: pd.Series, t0s: pd.Series, prog: float, przed_h: int, po_h: int) -> np.ndarray:
    """Liczba pokrytych bloków 3 h w [t₀ − przed_h, t₀ + po_h); godz = wiersze na godzinę (t₀ na pełnej godzinie)."""
    godz = godz.groupby(level=0).sum()
    wynik = []
    for t0 in t0s:
        g0 = np.datetime64(t0, "s").astype(np.int64) // 3600
        h = godz.reindex(np.arange(g0 - przed_h, g0 + po_h), fill_value=0).to_numpy()
        wynik.append(int((h.reshape(-1, BLOK_H).sum(axis=1) >= prog).sum()))
    return np.array(wynik)


def main():
    kat = katalog()
    dni = potrzebne_dni(kat)
    lista = lista_esa()
    potrz = lista[lista["dzien"].isin(dni)].reset_index(drop=True)
    print(f"Burze {ROK_OD}–{ROK_DO}: {len(kat)}; potrzebne dni: {len(dni)}; pliki ESA do użycia: {len(potrz)}",
          flush=True)

    # procesy zamiast wątków: parsowanie CDF jest ograniczone przez GIL (zmiana wyłącznie wydajnościowa)
    with ProcessPoolExecutor(4) as ex:
        wyniki = list(ex.map(podsumuj_esa, potrz.to_dict("records"), chunksize=32))

    out = kat[["id", "t0", "dst_min", "izolowana"]].copy()
    zrodla, manifest = [], []
    for prod, (_, _, opis) in ESA.items():
        w = [r for r in wyniki if r["produkt"] == prod]
        if not w:
            zrodla.append((prod, opis, None))
            continue
        nominal = np.median([r["wierszy"] for r in w]) / (24 / BLOK_H)
        res = {"opis": opis, "nominal": nominal, "czas": sorted({r["czas"] for r in w}), "dni_pobrane": len(w)}
        for war in ("w1", "w2"):
            g = pd.concat([r[f"g_{war}"] for r in w])
            out[f"bloki_{prod}_{war}"] = bloki(g, kat["t0"], PROG_BLOKU * nominal, 72, 72)
            out[f"bloki_m5_{prod}_{war}"] = bloki(g, kat["t0"], PROG_BLOKU * nominal, 120, 0)
            res[f"udzial_{war}"] = g.sum() / sum(r["wierszy"] for r in w)
        t = np.concatenate([r["t_h"] for r in w])
        h = np.concatenate([r["h"] for r in w])
        rok = (t.astype("datetime64[s]").astype("datetime64[Y]").astype(int) + 1970)
        res["h_rok"] = pd.DataFrame({"rok": rok, "h": h}).groupby("rok")["h"].describe(percentiles=[.05, .5, .95])
        zrodla.append((prod, opis, res))
        manifest += [(prod, r["plik"]) for r in w]

    for prod, (sat, opis) in SUTTON.items():
        s = sutton(sat, dni)
        if s is None:
            zrodla.append((prod, opis, None))
            continue
        dzienne = pd.Series(s["dzien"]).value_counts()
        nominal = dzienne.median() / (24 / BLOK_H)
        g = godzinowo(s["t"])
        out[f"bloki_{prod}_w1"] = out[f"bloki_{prod}_w2"] = bloki(g, kat["t0"], PROG_BLOKU * nominal, 72, 72)
        out[f"bloki_m5_{prod}_w1"] = out[f"bloki_m5_{prod}_w2"] = bloki(g, kat["t0"], PROG_BLOKU * nominal, 120, 0)
        rok = s["t"].astype("datetime64[s]").astype("datetime64[Y]").astype(int) + 1970
        res = {"opis": opis, "nominal": nominal, "czas": ["GPS → UTC"], "dni_pobrane": len(dzienne),
               "udzial_w1": 1.0, "udzial_w2": 1.0, "pliki": s["pliki"],
               "h_rok": pd.DataFrame({"rok": rok, "h": s["h"]}).groupby("rok")["h"].describe(
                   percentiles=[.05, .5, .95])}
        zrodla.append((prod, opis, res))
        manifest += [(prod, p) for p in s["pliki"]]

    for prod, _, res in zrodla:
        if res is None:
            continue
        for war in ("w1", "w2"):
            out[f"pelne_{prod}_{war}"] = out[f"bloki_{prod}_{war}"] == N_BLOKOW
            out[f"pelne_m5_{prod}_{war}"] = out[f"bloki_m5_{prod}_{war}"] == N_BLOKOW_M5
    out.to_csv(PLIK_WYNIK, index=False)
    pd.DataFrame(manifest, columns=["produkt", "plik"]).to_csv(PLIK_MANIFEST, index=False)
    raport(kat, lista, zrodla, out, len(dni))


def raport(kat, lista, zrodla, out, n_dni):
    lata = list(range(ROK_OD, ROK_DO + 1))
    L = ["INWENTARYZACJA DANYCH GĘSTOŚCI DLA TESTU POTWIERDZAJĄCEGO (burze 2006–2024, D012)",
         "Liczono wyłącznie dostępność danych i wysokość orbity. NIE liczono y (§5.3), gęstości w oknach burz ani A_NO;",
         "plik A_NO nie był czytany.",
         f"Katalog: {PLIK_KATALOG}; burz z t₀ w {ROK_OD}–{ROK_DO}: {len(kat)} "
         f"(na rok: {', '.join(f'{r}: {(kat.t0.dt.year == r).sum()}' for r in lata)})",
         f"Pełne pokrycie — D011 pkt 8: [t₀ − 72 h, t₀ + 72 h), 48 bloków 3 h, blok ≥ 50% nominalnej liczby wierszy.",
         "W1 = gęstość skończona i 0 < ρ < 1 kg/m³; W2 = W1 i flaga walidacji = 0 (Sutton: W1 = W2 = wiersz pliku po "
         "usunięciu duplikatów; Swarm ACC: brak flagi, W2 = W1).",
         f"Pobrane dni: tylko dni zachodzące na [t₀ − 120 h, t₀ + 72 h) ± 1 dzień ({n_dni} dni); nominalna liczba "
         "wierszy = mediana wierszy na pobrany dzień / 8.", ""]

    L.append("== 1. DOSTĘPNOŚĆ ZBIORÓW (dni z plikiem na rok, z listy serwera / archiwów) ==")
    nag = "  produkt                      | " + " ".join(f"{str(r)[2:]:>3s}" for r in lata)
    L.append(nag)
    for prod, (_, _, opis) in ESA.items():
        d = lista[lista["produkt"] == prod]
        L.append(f"  {opis:28s} | " + " ".join(f"{(d.dzien.dt.year == r).sum():3d}" for r in lata))
    for prod, opis, res in zrodla:
        if prod.startswith("S_"):
            L.append(f"  {opis:28s} | archiwa ASCII na Zenodo dla lat: "
                     + (", ".join(p.split('_')[3] for p in res['pliki']) if res else "brak w 2006–2024"))
    L.append("  (Sutton: liczba dni w roku — patrz kolumna „dni pobrane” w sekcji 2; Zenodo ma CHAMP do 2010, "
             "GRACE-A/B do 2012.)")
    L.append("  TU Delft thermosphere.tudelft.nl: niedostępny (HTTP 503 / zerwane połączenia). Produkty CHAMP, GRACE, GOCE,")
    L.append("  GRACE-FO na ESA Swarm DISS mają w nagłówku CDF PROCESSING_CENTRE = Delft University of Technology (TOLEOS V1),")
    L.append("  a produkty Swarm DNS — Proc_Center = DUT. Gęstość TYLKO na wysokości satelity (brak ρ400 i ρ_MSIS w plikach).")
    L.append("")

    L.append("== 2. WYSOKOŚĆ ORBITY [km] w pobranych dniach (p5 / mediana / p95 na rok) i parametry pokrycia ==")
    for prod, opis, res in zrodla:
        if res is None:
            continue
        L.append(f"  {opis}: dni pobrane {res['dni_pobrane']}; nominalnie {res['nominal']:.0f} wierszy/blok "
                 f"(próg {PROG_BLOKU * res['nominal']:.0f}); czas w plikach: {', '.join(res['czas'])}; "
                 f"udział wierszy W1 {res['udzial_w1']:.1%}, W2 {res['udzial_w2']:.1%}")
        hr = res["h_rok"]
        L.append("    " + "; ".join(f"{r}: {v['5%']:.0f}/{v['50%']:.0f}/{v['95%']:.0f}" for r, v in hr.iterrows()))
    L.append("")

    L.append("== 3. BURZE 2006–2024 Z PEŁNYM POKRYCIEM (D011 pkt 8) ==")
    L.append("  produkt                      | war. | pełne | izol. | [t₀−120h,t₀) też | na rok "
             + " ".join(f"{str(r)[2:]:>3s}" for r in lata))
    for prod, opis, res in zrodla:
        if res is None:
            continue
        for war in (("w1",) if prod.startswith("S_") else ("w1", "w2")):
            m = out[f"pelne_{prod}_{war}"]
            m5 = m & out[f"pelne_m5_{prod}_{war}"]
            L.append(f"  {opis:28s} | {war.upper():4s} | {m.sum():5d} | {(m & out.izolowana).sum():5d} | {m5.sum():16d} | "
                     "       " + " ".join(f"{(m & (out.t0.dt.year == r)).sum():3d}" for r in lata))
    L.append("")
    L.append("  Kombinacje (W2; Sutton = W1):")
    p = {prod: out[f"pelne_{prod}_{'w1' if prod.startswith('S_') else 'w2'}"]
         for prod, _, res in zrodla if res is not None}
    kombi = {
        "Sutton: CHAMP lub GRACE-A": p.get("S_CHAMP", False) | p.get("S_GRACEA", False),
        "TU Delft: CHAMP lub GRACE-A": p["T_CHAMP"] | p["T_GRACE1"],
        "Swarm A, B lub C (ACC lub POD)": np.logical_or.reduce([p[k] for k in p if k.startswith("T_SW")]),
        "Swarm (tylko POD: A, B lub C)": np.logical_or.reduce([p[k] for k in p if k.endswith("_POD")]),
        "GRACE-FO 1": p["T_GRACEFO1"],
        "którykolwiek produkt TU Delft/ESA": np.logical_or.reduce([p[k] for k in p if k.startswith("T_")]),
        "którykolwiek produkt (TU Delft/ESA lub Sutton)": np.logical_or.reduce(list(p.values())),
    }
    for nazwa, m in kombi.items():
        L.append(f"  {nazwa:46s}: {int(np.sum(m)):4d}  (na rok: "
                 + " ".join(f"{int(np.sum(m & (out.t0.dt.year == r)))}" for r in lata) + ")")
    L.append("")
    L.append("== 4. KOLEJNOŚĆ ZE SZKICU D025 pkt 2: CHAMP (Sutton) → GRACE-A (Sutton) → GRACE-A (TU Delft/ESA) → "
             "GRACE-FO 1 → Swarm C → Swarm A ==")
    L.append("  Burza dostaje pierwszy satelita z pełnym pokryciem (D011 pkt 8). Produkt Swarm (ACC/POD) nie jest w szkicu")
    L.append("  ustalony — trzy warianty. Kolumna „pełne” = wszystkie burze z pełnym pokryciem tego produktu (niezależnie")
    L.append("  od kolejności); „przypisane” = burze, które dostały ten produkt. Cykle: t₀ < 2019-12-01 / ≥ 2019-12-01.")
    cyk2 = out.t0 >= "2019-12-01"
    for war in ("w2", "w1"):
        for nazwa, kol in KOLEJNOSCI.items():
            sat = przypisz(out, kol, war)
            L.append(f"  -- wariant Swarm {nazwa}, wiersze {war.upper()} --")
            for poz in kol:
                grupa = poz if isinstance(poz, tuple) else (poz,)
                klucz = "|".join(grupa)
                pel = np.logical_or.reduce([pelne(out, p, war) for p in grupa])
                L.append(f"    {klucz:24s}  pełne {int(pel.sum()):4d}   przypisane {int((sat == klucz).sum()):4d}")
            m = sat.notna()
            L.append(f"    ŁĄCZNIE przypisanych: {int(m.sum())} z {len(out)}  (2006–2019: {int((m & ~cyk2).sum())}, "
                     f"2020–2024: {int((m & cyk2).sum())}; izolowane: {int((m & out.izolowana).sum())})")
            L.append("    na rok: " + " ".join(f"{str(r)[2:]}:{int((m & (out.t0.dt.year == r)).sum())}" for r in lata))
    L.append("")
    L.append(f"Tabela burza × produkt (liczby bloków i flagi pełnego pokrycia): {PLIK_WYNIK}")
    L.append(f"Lista użytych plików: {PLIK_MANIFEST}; lista serwera ESA: {PLIK_LISTA_ESA} (nie w Git)")
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    sys.exit(main())
