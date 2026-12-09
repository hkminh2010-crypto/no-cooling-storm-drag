"""
potwierdzenie_dane.py — tabela wejściowa TESTU POTWIERDZAJĄCEGO: jeden wiersz na burzę z t₀ w 2006–2024 (D025).

Buduje results/potwierdzenie_tabela.csv oraz raport results/potwierdzenie_dane_kontrole.txt.
Raport zawiera WYŁĄCZNIE kontrole jakości: liczności, braki, odrzucone burze z powodem, rozkłady POJEDYNCZYCH
zmiennych. Skrypt nie liczy żadnej statystyki łączącej y z A_NO i nie dopasowuje modeli A ani B.

Reguły (notes/decyzje.md) — jak src/pilotaz_dane.py (D011 pkt 4 i 8, D019–D022, I1–I7 z D021), ze zmianami D025:
  D025 pkt 1  burze z katalogu 2002–2024 (D004) z t₀ w 2006–2024; pełne pokrycie wg D011 pkt 8 na wierszach W2.
  D025 pkt 2  satelita = pierwszy produkt z pełnym pokryciem: CHAMP (Sutton) → GRACE-A (Sutton) → GRACE-A (TU Delft)
              → GRACE-FO 1 (TU Delft) → Swarm C (POD) → Swarm A (POD); kategorie CHAMP-Sutton, GRACE-A-Sutton,
              GRACE-A-TUD, GRACE-FO, Swarm. Przypisanie z inwentaryzacji (results/inwentaryzacja_2006_2024_burze.csv),
              pokrycie przeliczane tu ponownie i porównywane.
  D025 pkt 3  y, tło i średnie orbitalne z gęstości NA WYSOKOŚCI SATELITY (kolumna ρ_obs, nie ρ400);
              h_sr_km = średnia wysokość orbit w [t₀, t₀+72 h); anom_tlo = ln(mediany po orbitach tła średniej
              orbitalnej r = ρ_obs/ρ_MSIS) — Sutton: kolumna MSIS z pliku (D022); TU Delft/ESA: pymsis NRLMSISE-00
              (version=0) w położeniu i czasie każdego wiersza, indeksy z zamrożonego data/raw/SW-All.csv.
  D014        A_NO = wariant lnAp (results/anomalia_no_v4_2006_2024.csv, src/potwierdzenie_a_no.py).
  D025 pkt 5  cykl: t₀ < 2019-12-01 → 2006–2019, inaczej 2020–2024 (granica jak w inwentaryzacji).

Interpretacje NOWE (dane TU Delft / ESA o kroku 10 s i 30 s zamiast przedziałów 3° Suttona) — opisane w raporcie:
  I8  wiersz W2 = gęstość skończona, 0 < ρ < 1 kg/m³ i validity_flag = 0 (jak w inwentaryzacji);
  I9  przedziały 3°: wiersze dzielę na orbity od węzła wstępującego (przejście szerokości przez 0 na północ;
      czas węzła interpolowany liniowo między sąsiednimi wierszami, gdy dzieli je ≤ 60 s, inaczej = czas pierwszego
      wiersza po przejściu); w orbicie przedział k = ⌊120·(t − t_węzła)/T⌋, gdzie T = czas do następnego węzła,
      jeśli mieści się w [0,9; 1,1] × mediana dla produktu, inaczej mediana. Przedział 3° = średnia wierszy
      (ρ, r, wysokość, szerokość; LT i czas — pierwszy wiersz / środek). Dalej przedziały traktuję jak wiersze
      Suttona: te same reguły orbity (≥ 108 ze 120, I1–I3, I7).
  I10 Swarm (A i C razem): burza używa Swarm C (POD), jeśli ma pełne pokrycie, inaczej Swarm A (POD).

Użycie:  PYMSIS_SPACE_WEATHER_FILE=data/raw/SW-All.csv python src/potwierdzenie_dane.py
"""

import io
import os
import sys
import tarfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import inwentaryzacja_2006_2024 as inw  # noqa: E402
from omni import wczytaj_omni  # noqa: E402
from pilotaz_dane import (BLOK_H, MAKS_CZAS_ORBITY, MIN_DNI_F107, MIN_GODZIN_OMNI, OKNA_TLA,  # noqa: E402
                          OKNO_BURZY_H, PROG_BLOKU, PROG_ORBITY, PRZEDZIALY_NOMINALNIE, bloki_pokryte, energia,
                          f107, rozklad)

PLIK_KATALOG = Path("results/katalog_burz_2002_2024_laczenie24h.csv")
PLIK_A_NO = Path("results/anomalia_no_v4_2006_2024.csv")
PLIK_INW = Path("results/inwentaryzacja_2006_2024_burze.csv")
PLIK_WYNIK = Path("results/potwierdzenie_tabela.csv")
PLIK_RAPORT = Path("results/potwierdzenie_dane_kontrole.txt")

KOLEJNOSC_D025 = ["S_CHAMP", "S_GRACEA", "T_GRACE1", "T_GRACEFO1", ("T_SWC_POD", "T_SWA_POD")]
KATEGORIA = {"S_CHAMP": "CHAMP-Sutton", "S_GRACEA": "GRACE-A-Sutton", "T_GRACE1": "GRACE-A-TUD",
             "T_GRACEFO1": "GRACE-FO", "T_SWC_POD": "Swarm", "T_SWA_POD": "Swarm"}
OPIS = {"S_CHAMP": "CHAMP (Sutton v2.3)", "S_GRACEA": "GRACE-A (Sutton v2.3)", "T_GRACE1": "GRACE-A (TU Delft)",
        "T_GRACEFO1": "GRACE-FO 1 (TU Delft)", "T_SWC_POD": "Swarm C (POD)", "T_SWA_POD": "Swarm A (POD)"}
GRANICA_CYKLU = pd.Timestamp("2019-12-01")
MAKS_PRZERWA_WEZLA_S = 60
LATA_OMNI = range(2005, 2025)                  # 2005: F10.7_81 wstecz dla początku 2006
MIN_KAT_CYKL = 5                               # D025 pkt 2 (informacyjnie w raporcie)

KOLUMNY_MODELU = ["energia_newell", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt",
                  "h_sr_km", "burza_po_burzy", "A_NO"]


# ---------------------------------------------------------------- odczyt danych
def dni_okien(t0s) -> list:
    dni = set()
    for t0 in t0s:
        dni.update(pd.date_range((t0 - pd.Timedelta(hours=120)).normalize() - pd.Timedelta(days=1),
                                 (t0 + pd.Timedelta(hours=72)).normalize() + pd.Timedelta(days=1), freq="D"))
    return sorted(dni)


def sutton(sat: str, dni: list) -> tuple[pd.DataFrame, dict]:
    """Wiersze Suttona v2.3 (przedziały 3°) z potrzebnych dni; czas GPS → UTC; duplikaty usunięte (D011 pkt 4)."""
    potrzebne = {(d.year, d.dayofyear) for d in dni}
    czesci, n_wszystkie = [], 0
    for rok in sorted({d.year for d in dni}):
        arch = inw.FOLDER_SUTTON / f"Density_{sat}_3deg_{rok}_v2.3.ascii.tar.gz"
        if not arch.exists():
            continue
        with tarfile.open(arch) as tar:
            for m in tar.getmembers():
                if not m.isfile() or not m.name.endswith(".ascii"):
                    continue
                rr, ddd = Path(m.name).stem.split("_")[-2:]
                if (2000 + int(rr), int(ddd)) not in potrzebne:
                    continue
                linie = tar.extractfile(m).read().decode("ascii").splitlines()[2:]
                tok = [l.split() for l in linie if l.strip()]
                tok = [t for t in tok if len(t) == 19]
                a = pd.DataFrame(np.array(tok, dtype=float))
                n_wszystkie += len(a)
                a = a.drop_duplicates()
                dzien = np.datetime64(f"{2000 + int(rr)}-01-01", "s").astype(np.int64) + (int(ddd) - 1) * 86400
                t_gps = (dzien + a[2].to_numpy()).astype(np.int64)
                czesci.append(pd.DataFrame({"t": t_gps - inw.gps_utc(t_gps), "lat": a[4].to_numpy(),
                                            "h_km": a[6].to_numpy(), "lt_h": a[7].to_numpy(),
                                            "rho": a[11].to_numpy(), "rho_msis": a[14].to_numpy()}))
    df = pd.concat(czesci, ignore_index=True).sort_values("t", kind="stable").reset_index(drop=True)
    return df, {"wierszy": n_wszystkie, "duplikatow": n_wszystkie - len(df), "W2": len(df)}


def esa(prod: str, dni: list) -> tuple[pd.DataFrame, dict]:
    """Wiersze W2 (I8) z dziennych plików ESA/TU Delft; r liczone z pymsis NRLMSISE-00."""
    import cdflib
    import pymsis
    lista = inw.lista_esa()
    lista = lista[(lista["produkt"] == prod) & lista["dzien"].isin(dni)]
    czesci, n_wszystkie, n_w1, systemy = [], 0, 0, set()
    for r in lista.itertuples():
        dane = (inw.FOLDER_ESA / prod / r.plik).read_bytes()
        if r.plik.endswith(".ZIP"):
            with zipfile.ZipFile(io.BytesIO(dane)) as z:
                dane = z.read(next(n for n in z.namelist() if n.endswith(".cdf")))
        tmp = Path("/dev/shm" if Path("/dev/shm").exists() else "/tmp") / f"pot_{r.plik}.cdf"
        tmp.write_bytes(dane)
        try:
            c = cdflib.CDF(str(tmp))
            systemy.add(c.globalattsget().get("TIME SYSTEM", ["?"])[0])
            t = cdflib.cdfepoch.to_datetime(c.varget("time")).astype("datetime64[s]").astype(np.int64)
            v = {k: np.asarray(c.varget(k), dtype=float) for k in
                 ("density", "altitude", "latitude", "longitude", "local_solar_time", "validity_flag")}
        finally:
            tmp.unlink()
        w1 = np.isfinite(v["density"]) & (v["density"] > 0) & (v["density"] < 1)
        w2 = w1 & (v["validity_flag"] == 0)
        n_wszystkie += len(t)
        n_w1 += int(w1.sum())
        czesci.append(pd.DataFrame({"t": t[w2], "lat": v["latitude"][w2], "lon": v["longitude"][w2],
                                    "h_km": v["altitude"][w2] / 1e3, "lt_h": v["local_solar_time"][w2],
                                    "rho": v["density"][w2]}))
    df = pd.concat(czesci, ignore_index=True).sort_values("t", kind="stable")
    df = df.drop_duplicates("t").reset_index(drop=True)
    msis = pymsis.calculate(df["t"].to_numpy().astype("datetime64[s]"), df["lon"].to_numpy(),
                            df["lat"].to_numpy(), df["h_km"].to_numpy(), version=0)
    df["rho_msis"] = msis[:, 0]
    return df, {"wierszy": n_wszystkie, "W1": n_w1, "W2": len(df), "plikow": len(lista),
                "czas": ",".join(sorted(systemy))}


# ---------------------------------------------------------------- przedziały 3° dla danych 10 s / 30 s (I9)
def przedzialy_3st(df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    t = df["t"].to_numpy().astype(float)
    lat = df["lat"].to_numpy()
    i = np.flatnonzero((lat[:-1] < 0) & (lat[1:] >= 0))           # węzeł między i a i+1
    dt = t[i + 1] - t[i]
    interp = dt <= MAKS_PRZERWA_WEZLA_S
    t_w = np.where(interp, t[i] + dt * (-lat[i]) / np.where(lat[i + 1] - lat[i] == 0, 1, lat[i + 1] - lat[i]),
                   t[i + 1])
    okres = np.diff(t_w)
    T_med = float(np.median(okres[(okres > 0.5 * np.median(okres)) & (okres < 1.5 * np.median(okres))]))
    T = np.r_[okres, np.nan]
    T = np.where((T >= 0.9 * T_med) & (T <= 1.1 * T_med), T, T_med)
    orb = np.searchsorted(i + 1, np.arange(len(t)), side="right")  # 0 = przed pierwszym węzłem
    k = np.full(len(t), -1, dtype=np.int64)
    m = orb > 0
    k[m] = np.floor(PRZEDZIALY_NOMINALNIE * (t[m] - t_w[orb[m] - 1]) / T[orb[m] - 1]).astype(np.int64)
    if (~m).any():                                                # wiersze przed pierwszym węzłem
        k[~m] = np.floor(PRZEDZIALY_NOMINALNIE * (t[~m] - t_w[0]) / T_med).astype(np.int64)
    d = df.assign(orbita=orb, k=k)
    g = d.groupby(["orbita", "k"], sort=True)
    b = pd.DataFrame({"t": g["t"].mean().round().astype(np.int64), "lat": g["lat"].mean(),
                      "h_km": g["h_km"].mean(), "lt_h": g["lt_h"].first(), "rho": g["rho"].mean(),
                      "r": (d["rho"] / d["rho_msis"]).groupby([d["orbita"], d["k"]]).mean(),
                      "wierszy": g.size()}).reset_index()
    return b, {"okres_med_min": T_med / 60, "wezly": len(i), "wezly_bez_interpolacji": int((~interp).sum())}


# ---------------------------------------------------------------- orbity (D019, I1–I3; jak pilotaz_dane.orbity)
def orbity(b: pd.DataFrame) -> pd.DataFrame:
    lat = b["lat"].to_numpy()
    if "orbita" in b:                                              # dane ESA: orbity z I9
        orb = b["orbita"].to_numpy()
        wezel = np.r_[False, orb[1:] != orb[:-1]]
        zaczyna = pd.Series(orb > 0, index=b.index).groupby(orb).first()
    else:
        wezel = np.r_[False, (lat[:-1] < 0) & (lat[1:] >= 0)]
        orb = np.cumsum(wezel)
        zaczyna = None
    b = b.assign(orbita=orb)
    g = b.groupby("orbita")
    o = pd.DataFrame({"n": g.size(), "t_pierwszy": g["t"].first(), "t_ostatni": g["t"].last(),
                      "rho": g["rho"].mean(), "r": g["r"].mean(), "h_km": g["h_km"].mean(),
                      "lt_wezla": g["lt_h"].first(), "lat_pierwszy": g["lat"].first()})
    o["zaczyna_od_wezla"] = zaczyna if zaczyna is not None else (g["lat"].first() >= 0)
    if zaczyna is None:
        o.loc[o.index == 0, "zaczyna_od_wezla"] = bool(wezel[0])
    o["czas_min"] = (o["t_ostatni"] - o["t_pierwszy"]) / 60
    o["srodek"] = o["t_pierwszy"] + (o["t_ostatni"] - o["t_pierwszy"]) / 2
    med = o.loc[o["n"] >= PROG_ORBITY, "czas_min"].median()
    o["powod_odrzucenia"] = ""
    o.loc[o["n"] < PROG_ORBITY, "powod_odrzucenia"] = f"< {PROG_ORBITY:.0f} przedziałów"
    za_dluga = (o["n"] >= PROG_ORBITY) & (o["czas_min"] > MAKS_CZAS_ORBITY * med)
    o.loc[za_dluga, "powod_odrzucenia"] = "ukryte przejście przez węzeł (czas > 1,1 × mediana)"
    o.loc[(o["powod_odrzucenia"] == "") & ~o["zaczyna_od_wezla"].astype(bool), "powod_odrzucenia"] = "początek danych"
    o["wazna"] = o["powod_odrzucenia"] == ""
    o.attrs["mediana_czasu_min"] = med
    return o


# ---------------------------------------------------------------- zmienne gęstości dla burz jednego produktu
def zmienne_gestosci(o: pd.DataFrame, t0_s: np.ndarray, odrzucone: dict) -> pd.DataFrame:
    srodek = o["srodek"].to_numpy()
    waz = o["wazna"].to_numpy()
    wiersze = []
    for s in t0_s:
        r = {}
        w_b = (srodek >= s) & (srodek < s + OKNO_BURZY_H * 3600)
        for p, n in o.loc[w_b & ~waz, "powod_odrzucenia"].value_counts().items():
            odrzucone[("burza", p)] = odrzucone.get(("burza", p), 0) + n
        ob = o.loc[w_b & waz]
        r["n_orbit_burza"] = len(ob)
        r["n_orbit_burza_odrzuc"] = int((w_b & ~waz).sum())
        maks = ob["rho"].max() if len(ob) else np.nan
        r["sin_lt"] = np.sin(2 * np.pi * ob["lt_wezla"] / 24).mean() if len(ob) else np.nan
        r["cos_lt"] = np.cos(2 * np.pi * ob["lt_wezla"] / 24).mean() if len(ob) else np.nan
        r["lt_wezla_sr_h"] = ob["lt_wezla"].mean() if len(ob) else np.nan
        r["h_sr_km"] = ob["h_km"].mean() if len(ob) else np.nan
        for k, dni in OKNA_TLA.items():
            w_t = (srodek >= s - 24 * dni * 3600) & (srodek < s)
            for p, n in o.loc[w_t & ~waz, "powod_odrzucenia"].value_counts().items():
                odrzucone[(f"tło {k}", p)] = odrzucone.get((f"tło {k}", p), 0) + n
            ot = o.loc[w_t & waz]
            r[f"n_orbit_tlo_{k}"] = len(ot)
            tlo = ot["rho"].median() if len(ot) else np.nan
            r_tlo = ot["r"].median() if len(ot) else np.nan
            r[f"tlo_{k}"], r[f"r_tlo_{k}"] = tlo, r_tlo
            r[f"anom_tlo_{k}"] = np.log(r_tlo)
            r[f"y_{k}"] = np.log(maks / tlo)
        wiersze.append(r)
    return pd.DataFrame(wiersze)


def main() -> None:
    if "PYMSIS_SPACE_WEATHER_FILE" not in os.environ:
        sys.exit("Ustaw PYMSIS_SPACE_WEATHER_FILE=data/raw/SW-All.csv")
    kat = pd.read_csv(PLIK_KATALOG, parse_dates=["t0"])
    kat = kat[kat["t0"].dt.year >= 2006].reset_index(drop=True)
    a = pd.read_csv(PLIK_A_NO)[["id", "A_NO_lnAp", "A_NO_splAp"]].rename(
        columns={"A_NO_lnAp": "A_NO", "A_NO_splAp": "A_NO_splAp_odpornosc"})
    kat = kat.merge(a, on="id", how="left", validate="one_to_one")
    inwb = pd.read_csv(PLIK_INW, parse_dates=["t0"])
    inwb["grupa"] = inw.przypisz(inwb, KOLEJNOSC_D025, "w2")
    swc = inwb["pelne_T_SWC_POD_w2"].astype(bool)
    inwb["produkt"] = inwb["grupa"].where(inwb["grupa"] != "T_SWC_POD|T_SWA_POD",
                                          np.where(swc, "T_SWC_POD", "T_SWA_POD"))
    kat = kat.merge(inwb[["id", "produkt"]], on="id", how="left", validate="one_to_one")
    kat["kategoria"] = kat["produkt"].map(KATEGORIA)
    kat["cykl"] = np.where(kat["t0"] < GRANICA_CYKLU, "2006–2019", "2020–2024")

    # --- gęstość: osobno dla każdego produktu, tylko burze do niego przypisane
    czesci, info, odrzucone, orbity_prod = [], {}, {}, {}
    for prod in OPIS:
        m = kat["produkt"] == prod
        if not m.any():
            continue
        sub = kat[m]
        dni = dni_okien(sub["t0"])
        print(f"{OPIS[prod]}: {m.sum()} burz, {len(dni)} dni", flush=True)
        if prod.startswith("S_"):
            df, inf = sutton("champ" if prod == "S_CHAMP" else "graceA", dni)
            df["r"] = df["rho"] / df["rho_msis"]
            b, inf_b = df, {}
        else:
            df, inf = esa(prod, dni)
            b, inf_b = przedzialy_3st(df)
        dzien = df["t"] // 86400
        nominal = df.groupby(dzien).size().median() / (24 / BLOK_H)
        t_w = df["t"].to_numpy()
        t0_s = sub["t0"].to_numpy().astype("datetime64[s]").astype(np.int64)
        bl = bloki_pokryte(t_w, t0_s - 72 * 3600, 48, PROG_BLOKU * nominal)
        bl5 = bloki_pokryte(t_w, t0_s - 120 * 3600, 40, PROG_BLOKU * nominal)
        o = orbity(b)
        orbity_prod[prod] = o
        g = zmienne_gestosci(o, t0_s, odrzucone)
        g.insert(0, "id", sub["id"].to_numpy())
        g["bloki_glowne"], g["bloki_m5"] = bl, bl5
        czesci.append(g)
        info[prod] = {**inf, **inf_b, "nominal_blok": nominal, "burz": int(m.sum()), "dni": len(dni),
                      "pokrycie_zgodne": int((bl == 48).sum()),
                      "msis": "kolumna pliku (D022)" if prod.startswith("S_") else "pymsis NRLMSISE-00 (D025 pkt 3)"}
    gest = pd.concat(czesci, ignore_index=True)
    tab = kat[["id", "t0", "dst_min", "izolowana", "A_NO", "A_NO_splAp_odpornosc", "produkt", "kategoria", "cykl",
               "po_poprz_od_konca"]].merge(gest, on="id", how="left")
    tab["pokrycie_glowne"] = tab["bloki_glowne"] == 48
    tab["pokrycie_m5"] = tab["bloki_m5"] == 40

    # --- OMNI (D020)
    omni = wczytaj_omni(LATA_OMNI)
    tab = pd.concat([tab, energia(omni, tab["t0"]), f107(omni, tab["t0"])], axis=1)
    doy = tab["t0"].dt.normalize().dt.day_of_year
    tab["sin_rok"] = np.sin(2 * np.pi * doy / 365.25)
    tab["cos_rok"] = np.cos(2 * np.pi * doy / 365.25)
    tab["burza_po_burzy"] = tab.pop("po_poprz_od_konca").astype(bool).astype(int)

    # --- próby i powody odrzucenia
    powody = {k: [] for k in OKNA_TLA}
    for i, r in tab.iterrows():
        wsp = []
        if pd.isna(r["produkt"]):
            wsp.append("brak satelity z pełnym pokryciem wg D025 pkt 2 (inwentaryzacja)")
        else:
            if not r["pokrycie_glowne"]:
                wsp.append(f"pokrycie przeliczone {r['bloki_glowne']}/48 bloków ({OPIS[r['produkt']]})")
            if r["n_orbit_burza"] == 0:
                wsp.append("brak ważnej orbity w [t₀, t₀+72 h)")
        if pd.isna(r["A_NO"]):
            wsp.append("brak A_NO (metoda etapu 3d)")
        if pd.isna(r["energia_newell"]):
            wsp.append(f"energia Newell: {r['godz_newell']} z 72 h < {MIN_GODZIN_OMNI}")
        if pd.isna(r["F107_81"]):
            wsp.append(f"F10.7_81: {r['F107_81_dni']:.0f} dni < {MIN_DNI_F107}")
        if pd.isna(r["F107_t0"]):
            wsp.append("brak F10.7(t₀)")
        for k in OKNA_TLA:
            p = list(wsp)
            if pd.notna(r["produkt"]):
                if k == "m5" and not r["pokrycie_m5"]:
                    p.append(f"brak pokrycia [t₀−120 h, t₀) ({r['bloki_m5']:.0f}/40 bloków)")
                if r[f"n_orbit_tlo_{k}"] == 0:
                    p.append(f"brak ważnej orbity w oknie tła {k}")
            potrzebne = KOLUMNY_MODELU + [f"y_{k}", f"anom_tlo_{k}"]
            if not p and tab.loc[i, potrzebne].isna().any():
                p.append("brak w kolumnach: " + ", ".join(c for c in potrzebne if pd.isna(tab.loc[i, c])))
            powody[k].append("; ".join(p))
    for k in OKNA_TLA:
        tab[f"proba_{k}"] = [p == "" for p in powody[k]]
        tab[f"powod_{k}"] = powody[k]
    tab["proba_glowna"] = tab["proba_m3"]
    tab["proba_wspolna"] = tab["proba_m3"] & tab["proba_m2"] & tab["proba_m5"]
    tab.to_csv(PLIK_WYNIK, index=False, float_format="%.6g")

    # ------------------------------------------------------------ raport (tylko kontrole jakości)
    gl = tab["proba_glowna"]
    L = ["TEST POTWIERDZAJĄCY — KONTROLE JAKOŚCI DANYCH WEJŚCIOWYCH (D025; reguły D011, D019–D022)",
         "Raport zawiera wyłącznie liczności, braki, rozkłady POJEDYNCZYCH zmiennych i odrzucenia.",
         "Nie liczono żadnej statystyki łączącej y z A_NO; modele A i B nie były dopasowywane.", "",
         f"Katalog: {PLIK_KATALOG} — {len(tab)} burz z t₀ w 2006–2024 (D025 pkt 1, 8)",
         f"A_NO: {PLIK_A_NO} (lnAp, D014; metoda etapu 3d odtwarza pilotaż 1:1 — src/potwierdzenie_a_no.py)",
         f"Satelita: {PLIK_INW} (kolejność D025 pkt 2, W2), pokrycie przeliczone tutaj", ""]

    L.append("== PRODUKTY GĘSTOŚCI ==")
    for prod, d in info.items():
        L.append(f"  {OPIS[prod]:22s} burz {d['burz']:3d}, dni {d['dni']:4d}; wierszy {d['wierszy']}, W2 {d['W2']}"
                 + (f" (W1 {d['W1']}; plików {d['plikow']}; czas w plikach: {d['czas']})" if "W1" in d else
                    f" (duplikatów usuniętych {d['duplikatow']}; czas GPS → UTC)"))
        L.append(f"  {'':22s} nominalnie {d['nominal_blok']:.1f} wierszy/blok 3 h (próg {PROG_BLOKU * d['nominal_blok']:.1f}); "
                 f"pełne pokrycie po przeliczeniu: {d['pokrycie_zgodne']} z {d['burz']}; MSIS: {d['msis']}")
        if "okres_med_min" in d:
            L.append(f"  {'':22s} I9: okres (mediana) {d['okres_med_min']:.2f} min; węzłów {d['wezly']}, "
                     f"bez interpolacji (przerwa > {MAKS_PRZERWA_WEZLA_S} s): {d['wezly_bez_interpolacji']}")
        o = orbity_prod[prod]
        L.append(f"  {'':22s} orbit {len(o)}, ważnych {int(o['wazna'].sum())}; mediana czasu orbity "
                 f"{o.attrs['mediana_czasu_min']:.2f} min; odrzucone: " +
                 ", ".join(f"{p}: {n}" for p, n in o.loc[~o['wazna'], 'powod_odrzucenia'].value_counts().items()))
        L.append(f"  {'':22s} przedziały w orbitach ważnych: " + rozklad(o.loc[o['wazna'], 'n']))
        L.append(f"  {'':22s} ln(średnia orbitalna r), ważne orbity: " + rozklad(np.log(o.loc[o['wazna'], 'r'])))
        L.append(f"  {'':22s} wysokość orbit ważnych [km]: " + rozklad(o.loc[o['wazna'], 'h_km']))

    L.append("\n== LICZNOŚCI PRÓB ==")
    L.append(f"  burze 2006–2024: {len(tab)}; z A_NO: {tab['A_NO'].notna().sum()}; z przypisanym satelitą: "
             f"{tab['produkt'].notna().sum()}; z pełnym pokryciem po przeliczeniu: {int(tab['pokrycie_glowne'].sum())}")
    for nazwa, kol in [("próba główna (tło −3…−1)", "proba_m3"), ("wariant tła −2…−1", "proba_m2"),
                       ("wariant tła −5…−1", "proba_m5"), ("próba wspólna (3 warianty)", "proba_wspolna")]:
        m = tab[kol]
        L.append(f"  {nazwa:28s}: {m.sum():3d}   (2006–2019: {(m & (tab.cykl == '2006–2019')).sum()}, "
                 f"2020–2024: {(m & (tab.cykl == '2020–2024')).sum()}; burza po burzy: {(m & (tab.burza_po_burzy == 1)).sum()})")
    L.append("\n  Kategorie satelitów w próbie głównej (kategoria × cykl; D025 pkt 2: < 5 w cyklu → łączona w K4"
             " z najliczniejszą w tym cyklu):")
    ct = pd.crosstab(tab.loc[gl, "kategoria"], tab.loc[gl, "cykl"])
    for kat_, w in ct.iterrows():
        L.append(f"    {kat_:16s} " + "   ".join(f"{c}: {int(v):3d}" + (" (<5)" if 0 < v < MIN_KAT_CYKL else "")
                                               for c, v in w.items()))
    sw = tab[gl & (tab.kategoria == "Swarm")]
    L.append(f"    Swarm wg produktu: C {int((sw.produkt == 'T_SWC_POD').sum())}, A {int((sw.produkt == 'T_SWA_POD').sum())}")
    L.append("  na rok (próba główna): " + " ".join(f"{str(y)[2:]}:{int((gl & (tab.t0.dt.year == y)).sum())}"
                                                  for y in range(2006, 2025)))

    L.append("\n== BURZE ODRZUCONE (próba główna, potem tylko dodatkowe w wariantach) ==")
    for _, r in tab[~gl].iterrows():
        L.append(f"  {r['id']:3d} {r['t0']:%Y-%m-%d %H}h: {r['powod_m3']}")
    for k in ("m2", "m5"):
        dod = tab[(tab[f"powod_{k}"] != "") & (tab["powod_m3"] == "")]
        L.append(f"  — tylko w wariancie {k}: {len(dod)}")
        for _, r in dod.iterrows():
            L.append(f"  {r['id']:3d} {r['t0']:%Y-%m-%d %H}h: {r[f'powod_{k}']}")
    L.append("  odrzucone orbity ze środkiem w oknach burz (suma po burzach):")
    for (okno, p), n in sorted(odrzucone.items()):
        L.append(f"    {okno:9s} — {p}: {n}")
    L.append("  liczba ważnych orbit na burzę (próba główna):")
    for c in ["n_orbit_burza", "n_orbit_tlo_m2", "n_orbit_tlo_m3", "n_orbit_tlo_m5", "n_orbit_burza_odrzuc"]:
        L.append(f"    {c:22s} " + rozklad(tab.loc[gl, c]))

    L.append("\n== BRAKI W KOLUMNACH (wszystkie burze / próba główna / próba wspólna) ==")
    kol_rap = ["A_NO", "y_m3", "y_m2", "y_m5", "anom_tlo_m3", "anom_tlo_m2", "anom_tlo_m5", "energia_newell",
               "energia_ap", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt", "h_sr_km",
               "burza_po_burzy"]
    for c in kol_rap:
        L.append(f"  {c:16s} {tab[c].isna().sum():3d} / {tab.loc[gl, c].isna().sum():3d} / "
                 f"{tab.loc[tab['proba_wspolna'], c].isna().sum():3d}")
    L.append(f"  godziny OMNI w oknie (próba główna): Newell {rozklad(tab.loc[gl, 'godz_newell'])}")

    L.append("\n== ROZKŁADY POJEDYNCZYCH ZMIENNYCH (próba główna) ==")
    for c in kol_rap + ["tlo_m3", "r_tlo_m3", "lt_wezla_sr_h", "dst_min"]:
        L.append(f"  {c:16s} {rozklad(tab.loc[gl, c])}")
    L.append("  w podziale na kategorie satelitów (każda zmienna osobno):")
    for c in ["y_m3", "anom_tlo_m3", "h_sr_km", "A_NO"]:
        for kat_ in ct.index:
            L.append(f"    {c:12s} {kat_:16s} {rozklad(tab.loc[gl & (tab.kategoria == kat_), c])}")

    L.append("\n== INTERPRETACJE ==")
    L += ["  I1–I7 jak w pilotażu (D021; I6 zastąpione przez D022 / D025 pkt 3).",
          "  I8  wiersz W2 TU Delft/ESA: 0 < ρ < 1 kg/m³, skończona, validity_flag = 0.",
          f"  I9  dane 10 s / 30 s → przedziały 3° = 1/120 czasu od węzła do węzła (czas węzła interpolowany przy"
          f" przerwie ≤ {MAKS_PRZERWA_WEZLA_S} s;",
          "      okres orbity własny, jeśli w [0,9; 1,1] × mediana, inaczej mediana); przedział = średnia wierszy, dalej",
          "      reguły orbity jak dla Suttona (≥ 108 przedziałów, I1–I3, I7). r = ρ_obs/ρ_MSIS liczone dla wiersza.",
          "  I10 Swarm: C (POD), jeśli ma pełne pokrycie, inaczej A (POD).",
          "  Granica cykli: t₀ < 2019-12-01 → 2006–2019 (jak w inwentaryzacji i symulacjach D025)."]
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_RAPORT}")


if __name__ == "__main__":
    main()
