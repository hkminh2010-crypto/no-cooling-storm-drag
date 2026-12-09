"""
pilotaz_dane.py — tabela wejściowa pilotażu (§6): jeden wiersz na burzę 2002–2005 (D012, D019, D020).

Buduje results/pilotaz_tabela.csv oraz raport results/pilotaz_dane_kontrole.txt.
Raport zawiera WYŁĄCZNIE kontrole jakości: liczności prób, braki, rozkłady POJEDYNCZYCH zmiennych,
odrzucone orbity i burze z powodem. Skrypt nie liczy żadnej statystyki łączącej y z A_NO
i nie dopasowuje modeli A ani B (to robi src/pilotaz_modele.py, osobnym poleceniem).

Reguły (notes/decyzje.md):
  D011 pkt 4  — duplikaty wierszy usuwane; pkt 8 — pełne pokrycie: 48 bloków 3 h w [t₀−72 h, t₀+72 h),
               blok pokryty przy ≥ 50% nominalnej liczby wierszy (mediana wierszy na dzień / 8).
  D016        — satelita: CHAMP (GRACE-A tylko w odporności, tu nie używany).
  D019        — okna w godzinach od t₀ (UTC); orbita od węzła wstępującego do następnego (z kolumny
               szerokości); orbita ważna przy ≥ 90% ze 120 przedziałów 3°; czas orbity = środek;
               tło = mediana średnich orbitalnych ρ400 w oknie tła; y = ln(maks. średnia orbitalna w
               [t₀, t₀+72 h) / tło); okna tła −3…−1 (główne), −2…−1, −5…−1; dla −5…−1 dodatkowo
               pokrycie [t₀−120 h, t₀) regułą bloków 3 h.
  D020        — energia Newell (≥ 66 z 72 h, suma × 72/n), całka Ap (odporność); F10.7_81 wstecz
               (d−80…d, min. 40 dni) i F10.7(t₀); sin/cos pory roku; sin/cos LT węzła wstępującego i
               średnia wysokość z orbit w [t₀, t₀+72 h); burza_po_burzy = po_poprz_od_konca; A_NO lnAp;
               anom_tlo = ln(tło / tło_MSIS), tło_MSIS z pymsis NRLMSISE-00 na 400 km (pliki Suttona
               nie mają kolumny MSIS na 400 km, tylko na wysokości satelity).

Wybory spoza reguł (opisane też w raporcie, sekcja „Interpretacje”):
  I1  orbita ważna wymaga też, żeby nie obejmowała ukrytego przejścia przez węzeł: czas od pierwszego do
      ostatniego wiersza ≤ 1,1 × mediana tego czasu dla wszystkich orbit (przerwa w danych może zakryć
      przejście — wtedy „orbita” trwa ok. 2 okresów i może mieć > 108 wierszy);
  I2  środek orbity = połowa między czasem pierwszego i ostatniego wiersza orbity;
  I3  LT węzła wstępującego = LT pierwszego wiersza orbity (pierwszy przedział po przejściu na północ);
  I4  Newell: |sin(θ_c/2)|^(8/3) (moduł, bo θ_c = atan2(By, Bz) ∈ (−π, π]); godzina ważna, gdy są V, By, Bz;
      jednostki surowe: (km/s)^(4/3)·nT^(2/3)·h; całka Ap w nT·h;
  I5  dzień t₀ = data UTC t₀; dzień roku całkowity (jak w etapie 3c); F10.7 dzienne = średnia godzinowych z OMNI;
  I6  pymsis: indeksy F10.7/ap z pliku CelesTrak SW-All.csv (domyślne źródło pymsis, jak w kontroli D011),
      zamrożona kopia data/raw/SW-All.csv; opcje pymsis domyślne;
  I7  y, tło, LT i wysokość liczone tylko z orbit ważnych; brak ważnej orbity w oknie → burza odpada
      z tego wariantu z podanym powodem.

Użycie:  PYMSIS_SPACE_WEATHER_FILE=data/raw/SW-All.csv python src/pilotaz_dane.py
"""

import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from gestosc_sutton import KOLUMNY, wczytaj  # noqa: E402
from omni import wczytaj_omni  # noqa: E402

PLIK_KATALOG = Path("results/katalog_burz_2002_2005_laczenie24h.csv")
PLIK_A_NO = Path("results/anomalia_no_v4_2002_2005.csv")
PLIK_POKRYCIE = Path("results/pokrycie_gestosci_2002_2005.csv")
PLIK_SW = Path("data/raw/SW-All.csv")
PLIK_WYNIK = Path("results/pilotaz_tabela.csv")
PLIK_RAPORT = Path("results/pilotaz_dane_kontrole.txt")

SAT = "champ"
OKNA_TLA = {"m3": 3, "m2": 2, "m5": 5}       # dni −k…−1; m3 = główne (D015, D019)
OKNO_BURZY_H = 72                             # [t₀, t₀ + 72 h)
BLOK_H = 3
PROG_BLOKU = 0.5
PRZEDZIALY_NOMINALNIE = 120
PROG_ORBITY = 0.9 * PRZEDZIALY_NOMINALNIE      # 108
MAKS_CZAS_ORBITY = 1.1                         # × mediana (I1)
MIN_GODZIN_OMNI = 66
OKNO_F107 = 81
MIN_DNI_F107 = 40
LATA_OMNI = range(2001, 2006)                  # 2001: F10.7_81 wstecz dla początku 2002

KOLUMNY_MODELU = ["energia_newell", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt",
                  "h_sr_km", "burza_po_burzy", "A_NO"]


# ---------------------------------------------------------------- pokrycie (D011 pkt 8)
def bloki_pokryte(t_wiersze: np.ndarray, start: np.ndarray, n_blokow: int, prog: float) -> np.ndarray:
    """Liczba pokrytych bloków 3 h od chwili start (sekundy), dla każdej burzy."""
    wynik = []
    for s in start:
        granice = s + np.arange(n_blokow + 1) * BLOK_H * 3600
        liczby = np.diff(np.searchsorted(t_wiersze, granice, side="left"))
        wynik.append(int((liczby >= prog).sum()))
    return np.array(wynik)


# ---------------------------------------------------------------- orbity (D019)
def orbity(df: pd.DataFrame) -> pd.DataFrame:
    """Dzieli wiersze (posortowane w czasie) na orbity od węzła wstępującego do następnego."""
    lat = df["lat"].to_numpy()
    wezel = np.r_[False, (lat[:-1] < 0) & (lat[1:] >= 0)]
    df = df.assign(orbita=np.cumsum(wezel))
    g = df.groupby("orbita")
    o = pd.DataFrame({
        "n": g.size(),
        "t_pierwszy": g["t_utc"].first(),
        "t_ostatni": g["t_utc"].last(),
        "rho400": g["rho400"].mean(),
        "msis400": g["msis400"].mean(),
        "msis400_plik": g["msis400_plik"].mean(),
        "h_km": g["h_km"].mean(),
        "lt_wezla": g["lt_h"].first(),
        "lat_pierwszy": g["lat"].first(),
        "zaczyna_od_wezla": g["lat"].first() >= 0,
    })
    o["czas_min"] = (o["t_ostatni"] - o["t_pierwszy"]).dt.total_seconds() / 60
    o["srodek"] = o["t_pierwszy"] + (o["t_ostatni"] - o["t_pierwszy"]) / 2
    # pierwsza „orbita” przed pierwszym węzłem w danych nie zaczyna się od węzła
    o.loc[o.index == 0, "zaczyna_od_wezla"] = bool(wezel[0])
    med = o.loc[o["n"] >= PROG_ORBITY, "czas_min"].median()
    o["powod_odrzucenia"] = ""
    o.loc[o["n"] < PROG_ORBITY, "powod_odrzucenia"] = f"< {PROG_ORBITY:.0f} przedziałów"
    za_dluga = (o["n"] >= PROG_ORBITY) & (o["czas_min"] > MAKS_CZAS_ORBITY * med)
    o.loc[za_dluga, "powod_odrzucenia"] = "ukryte przejście przez węzeł (czas > 1,1 × mediana)"
    o.loc[(o["powod_odrzucenia"] == "") & ~o["zaczyna_od_wezla"], "powod_odrzucenia"] = "początek danych"
    o["wazna"] = o["powod_odrzucenia"] == ""
    o.attrs["mediana_czasu_min"] = med
    return o


def msis400_pymsis(df: pd.DataFrame) -> np.ndarray:
    import pymsis
    t = df["t_utc"].to_numpy().astype("datetime64[s]")
    out = pymsis.calculate(t, df["lon"].to_numpy(), df["lat"].to_numpy(),
                           np.full(len(df), 400.0), version=0)
    return out[..., pymsis.Variable.MASS_DENSITY].ravel()


# ---------------------------------------------------------------- OMNI (D020)
def energia(omni: pd.DataFrame, t0s: pd.Series) -> pd.DataFrame:
    by, bz, v = omni["By_GSM"], omni["Bz_GSM"], omni["V"]
    bt = np.sqrt(by ** 2 + bz ** 2)
    theta = np.arctan2(by, bz)
    newell = v ** (4 / 3) * bt ** (2 / 3) * np.abs(np.sin(theta / 2)) ** (8 / 3)
    wiersze = []
    for t0 in t0s:
        okno = slice(t0, t0 + pd.Timedelta(hours=OKNO_BURZY_H - 1))
        nw, ap = newell.loc[okno], omni["ap"].loc[okno]
        if len(nw) != OKNO_BURZY_H:
            raise ValueError(f"OMNI: okno {t0} ma {len(nw)} godzin zamiast {OKNO_BURZY_H}")
        r = {"godz_newell": int(nw.notna().sum()), "godz_ap": int(ap.notna().sum())}
        r["energia_newell"] = (nw.sum() * OKNO_BURZY_H / r["godz_newell"]
                               if r["godz_newell"] >= MIN_GODZIN_OMNI else np.nan)
        r["energia_ap"] = (ap.sum() * OKNO_BURZY_H / r["godz_ap"]
                           if r["godz_ap"] >= MIN_GODZIN_OMNI else np.nan)
        wiersze.append(r)
    return pd.DataFrame(wiersze)


def f107(omni: pd.DataFrame, t0s: pd.Series) -> pd.DataFrame:
    dz = omni["F107"].resample("D").mean()
    f81 = dz.rolling(OKNO_F107, min_periods=MIN_DNI_F107).mean()
    dni = t0s.dt.normalize()
    return pd.DataFrame({"F107_t0": dz.reindex(dni).to_numpy(), "F107_81": f81.reindex(dni).to_numpy(),
                         "F107_81_dni": dz.rolling(OKNO_F107, min_periods=1).count().reindex(dni).to_numpy()})


# ---------------------------------------------------------------- opis rozkładu
def rozklad(x: pd.Series) -> str:
    x = x.dropna().astype(float)
    if x.empty:
        return "brak wartości"
    p = np.percentile(x, [0, 5, 25, 50, 75, 95, 100])
    return (f"n={len(x):3d}  min {p[0]:.4g}  p5 {p[1]:.4g}  p25 {p[2]:.4g}  med {p[3]:.4g}  "
            f"p75 {p[4]:.4g}  p95 {p[5]:.4g}  max {p[6]:.4g}  śr {x.mean():.4g}  SD {x.std():.4g}")


def main():
    if "PYMSIS_SPACE_WEATHER_FILE" not in os.environ:
        sys.exit(f"Ustaw PYMSIS_SPACE_WEATHER_FILE={PLIK_SW} (zamrożona kopia indeksów, I6).")
    kat = pd.read_csv(PLIK_KATALOG, parse_dates=["t0"])
    a = pd.read_csv(PLIK_A_NO)[["id", "A_NO_lnAp"]].rename(columns={"A_NO_lnAp": "A_NO"})
    kat = kat.merge(a, on="id", how="left", validate="one_to_one")
    t0 = kat["t0"]
    t0_s = t0.to_numpy().astype("datetime64[s]").astype(np.int64)

    # --- gęstość CHAMP
    df = wczytaj(SAT)
    n_wszystkie = len(df)
    df = df.drop_duplicates(KOLUMNY)
    n_dupl = n_wszystkie - len(df)
    nominal = df.groupby(df["t_gps"].dt.normalize()).size().median() / (24 / BLOK_H)
    prog_bloku = PROG_BLOKU * nominal
    df = df.sort_values("t_utc", kind="stable").reset_index(drop=True)
    t_w = df["t_utc"].to_numpy().astype("datetime64[s]").astype(np.int64)

    bl_glowne = bloki_pokryte(t_w, t0_s - 72 * 3600, 48, prog_bloku)
    bl_m5 = bloki_pokryte(t_w, t0_s - 120 * 3600, 40, prog_bloku)
    kat["pokrycie_glowne"] = bl_glowne == 48
    kat["pokrycie_m5"] = bl_m5 == 40
    # zgodność z wynikiem D011 pkt 8 (results/pokrycie_gestosci_2002_2005.csv)
    pok = pd.read_csv(PLIK_POKRYCIE)
    zgodnosc_pokrycia = bool((pok["pelne_champ"].to_numpy() == kat["pokrycie_glowne"].to_numpy()).all())

    # MSIS na 400 km: tylko dla wierszy w pobliżu okien burz (±3 h zapasu na orbitę)
    blisko = np.zeros(len(df), bool)
    for s in t0_s:
        i0, i1 = np.searchsorted(t_w, [s - 123 * 3600, s + 75 * 3600])
        blisko[i0:i1] = True
    df["msis400"] = np.nan
    df.loc[blisko, "msis400"] = msis400_pymsis(df.loc[blisko])
    # kontrola: MSIS(400) wynikający z kolumn pliku = ρ400 · MSIS(h) / ρ
    df["msis400_plik"] = df["rho400"] * df["rho_msis"] / df["rho"]

    orb = orbity(df)
    srodek_s = orb["srodek"].to_numpy().astype("datetime64[s]").astype(np.int64)
    waz = orb["wazna"].to_numpy()

    # --- zmienne gęstości dla każdej burzy
    wiersze = []
    odrzucone_orbity_w_oknach = {}
    for i, s in enumerate(t0_s):
        r = {}
        w_burzy = (srodek_s >= s) & (srodek_s < s + OKNO_BURZY_H * 3600)
        for powod, n in orb.loc[w_burzy & ~waz, "powod_odrzucenia"].value_counts().items():
            odrzucone_orbity_w_oknach[("burza", powod)] = odrzucone_orbity_w_oknach.get(("burza", powod), 0) + n
        ob = orb.loc[w_burzy & waz]
        r["n_orbit_burza"] = len(ob)
        r["n_orbit_burza_odrzuc"] = int((w_burzy & ~waz).sum())
        maks = ob["rho400"].max() if len(ob) else np.nan
        r["sin_lt"] = np.sin(2 * np.pi * ob["lt_wezla"] / 24).mean() if len(ob) else np.nan
        r["cos_lt"] = np.cos(2 * np.pi * ob["lt_wezla"] / 24).mean() if len(ob) else np.nan
        r["lt_wezla_sr_h"] = ob["lt_wezla"].mean() if len(ob) else np.nan  # tylko do kontroli
        r["h_sr_km"] = ob["h_km"].mean() if len(ob) else np.nan
        for k, dni in OKNA_TLA.items():
            w_tla = (srodek_s >= s - 24 * dni * 3600) & (srodek_s < s)
            for powod, n in orb.loc[w_tla & ~waz, "powod_odrzucenia"].value_counts().items():
                odrzucone_orbity_w_oknach[(f"tło {k}", powod)] = odrzucone_orbity_w_oknach.get((f"tło {k}", powod), 0) + n
            ot = orb.loc[w_tla & waz]
            r[f"n_orbit_tlo_{k}"] = len(ot)
            tlo = ot["rho400"].median() if len(ot) else np.nan
            tlo_msis = ot["msis400"].median() if len(ot) else np.nan
            r[f"tlo_{k}"] = tlo
            r[f"tlo_msis_{k}"] = tlo_msis
            r[f"anom_tlo_{k}"] = np.log(tlo / tlo_msis)
            r[f"y_{k}"] = np.log(maks / tlo)
        wiersze.append(r)
    gest = pd.DataFrame(wiersze)

    # --- OMNI
    omni = wczytaj_omni(LATA_OMNI)
    en = energia(omni, t0)
    fx = f107(omni, t0)

    tab = pd.concat([kat[["id", "t0", "dst_min", "A_NO", "pokrycie_glowne", "pokrycie_m5"]],
                     pd.Series(bl_glowne, name="bloki_glowne"), pd.Series(bl_m5, name="bloki_m5"),
                     gest, en, fx], axis=1)
    doy = tab["t0"].dt.normalize().dt.day_of_year
    tab["sin_rok"] = np.sin(2 * np.pi * doy / 365.25)
    tab["cos_rok"] = np.cos(2 * np.pi * doy / 365.25)
    tab["burza_po_burzy"] = kat["po_poprz_od_konca"].astype(bool).astype(int)

    # --- próby (D019) i powody odrzucenia
    powody = {k: [] for k in OKNA_TLA}
    for i, r in tab.iterrows():
        wspolne = []
        if pd.isna(r["A_NO"]):
            wspolne.append("brak A_NO (etap 3d)")
        if not r["pokrycie_glowne"]:
            wspolne.append(f"brak pełnego pokrycia CHAMP [t₀−72 h, t₀+72 h) ({r['bloki_glowne']}/48 bloków)")
        if pd.isna(r["energia_newell"]):
            wspolne.append(f"energia Newell: {r['godz_newell']} z 72 h < {MIN_GODZIN_OMNI}")
        if pd.isna(r["F107_81"]):
            wspolne.append(f"F10.7_81: {r['F107_81_dni']:.0f} dni < {MIN_DNI_F107}")
        if pd.isna(r["F107_t0"]):
            wspolne.append("brak F10.7(t₀)")
        if r["n_orbit_burza"] == 0:
            wspolne.append("brak ważnej orbity w [t₀, t₀+72 h)")
        for k in OKNA_TLA:
            p = list(wspolne)
            if k == "m5" and not r["pokrycie_m5"]:
                p.append(f"brak pokrycia [t₀−120 h, t₀) ({r['bloki_m5']}/40 bloków)")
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
    L = ["PILOTAŻ — KONTROLE JAKOŚCI DANYCH WEJŚCIOWYCH (D012, D016, D019, D020)",
         "Raport zawiera wyłącznie liczności, braki, rozkłady POJEDYNCZYCH zmiennych i odrzucenia.",
         "Nie liczono żadnej statystyki łączącej y z A_NO; modele A i B nie były dopasowywane.", "",
         f"Katalog: {PLIK_KATALOG} ({len(tab)} burz 2002–2005); A_NO: {PLIK_A_NO} (A_NO_lnAp, D014)",
         f"Gęstość: Sutton v2.3 CHAMP; wierszy {n_wszystkie}, duplikatów usuniętych {n_dupl}",
         f"Pokrycie: nominalnie {nominal:.1f} wierszy na blok 3 h, próg bloku {prog_bloku:.1f}; "
         f"zgodność flagi głównej z {PLIK_POKRYCIE}: {'TAK' if zgodnosc_pokrycia else 'NIE'}", ""]

    L.append("== LICZNOŚCI PRÓB ==")
    L.append(f"  burze w katalogu: {len(tab)}; z A_NO: {tab['A_NO'].notna().sum()}; "
             f"z pełnym pokryciem CHAMP: {tab['pokrycie_glowne'].sum()}; z pokryciem [t₀−120 h, t₀): {tab['pokrycie_m5'].sum()}")
    for nazwa, kol in [("próba główna (tło −3…−1; kryterium RMSE)", "proba_m3"),
                       ("wariant tła −2…−1", "proba_m2"), ("wariant tła −5…−1", "proba_m5"),
                       ("próba WSPÓLNA (stabilność znaku, decyzja GO)", "proba_wspolna")]:
        m = tab[kol]
        lata = "/".join(str((m & (tab["t0"].dt.year == y)).sum()) for y in range(2002, 2006))
        L.append(f"  {nazwa:47s}: {m.sum():3d}   (2002/2003/2004/2005: {lata}; "
                 f"burza po burzy: {(m & (tab['burza_po_burzy'] == 1)).sum()})")

    L.append("\n== BURZE ODRZUCONE (z powodem; próba główna, potem tylko dodatkowe w wariantach) ==")
    for i, r in tab.iterrows():
        if r["powod_m3"]:
            L.append(f"  {r['id']:3d} {r['t0']:%Y-%m-%d %H}h: {r['powod_m3']}")
    for k in ("m2", "m5"):
        dod = tab[(tab[f"powod_{k}"] != "") & (tab["powod_m3"] == "")]
        L.append(f"  — tylko w wariancie {k}: " + ("brak" if dod.empty else ""))
        for i, r in dod.iterrows():
            L.append(f"  {r['id']:3d} {r['t0']:%Y-%m-%d %H}h: {r[f'powod_{k}']}")
    tylko = tab[tab["proba_glowna"] & ~tab["proba_wspolna"]]
    L.append(f"  w próbie głównej, ale nie we wspólnej: {len(tylko)} "
             + (f"(id: {', '.join(map(str, tylko['id']))})" if len(tylko) else ""))

    L.append("\n== ORBITY CHAMP (cały zbiór 2002–2005) ==")
    L.append(f"  orbit: {len(orb)}; ważnych: {orb['wazna'].sum()}; mediana czasu pierwszy→ostatni wiersz "
             f"(orbity ≥ {PROG_ORBITY:.0f} przedziałów): {orb.attrs['mediana_czasu_min']:.2f} min")
    for powod, n in orb.loc[~orb["wazna"], "powod_odrzucenia"].value_counts().items():
        L.append(f"  odrzucone — {powod}: {n}")
    L.append("  rozkład liczby przedziałów w orbitach ważnych: "
             + ", ".join(f"{k}: {v}" for k, v in orb.loc[orb['wazna'], 'n'].value_counts().sort_index().items()))
    L.append("  ważne orbity, pierwszy wiersz — szerokość [°]: " + rozklad(orb.loc[orb['wazna'], 'lat_pierwszy']))
    L.append("  odrzucone orbity ze środkiem w oknach burz (suma po burzach, okna mogą się nakładać):")
    for (okno, powod), n in sorted(odrzucone_orbity_w_oknach.items()):
        L.append(f"    {okno:9s} — {powod}: {n}")
    gl = tab["proba_glowna"]
    L.append("  liczba ważnych orbit na burzę (próba główna):")
    for c in ["n_orbit_burza", "n_orbit_tlo_m2", "n_orbit_tlo_m3", "n_orbit_tlo_m5", "n_orbit_burza_odrzuc"]:
        L.append(f"    {c:22s} " + rozklad(tab.loc[gl, c]))

    L.append("\n== KONTROLA MSIS na 400 km (orbity ważne w oknach burz) ==")
    w = orb["wazna"] & orb["msis400"].notna()
    d = np.log(orb.loc[w, "msis400"] / orb.loc[w, "msis400_plik"])
    L.append("  ln(MSIS00_pymsis(400) / [ρ400·Dmsis/ρ z pliku]), średnie orbitalne: " + rozklad(d))
    L.append("  (różnica wynika z indeksów F10.7/ap: CelesTrak w pymsis, inne u Suttona; anom_tlo używa pymsis, D020)")

    L.append("\n== BRAKI W KOLUMNACH (wszystkie burze / próba główna / próba wspólna) ==")
    kol_rap = (["A_NO", "y_m3", "y_m2", "y_m5", "anom_tlo_m3", "anom_tlo_m2", "anom_tlo_m5", "energia_newell",
                "energia_ap", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt", "h_sr_km", "burza_po_burzy"])
    for c in kol_rap:
        L.append(f"  {c:16s} {tab[c].isna().sum():3d} / {tab.loc[gl, c].isna().sum():3d} / "
                 f"{tab.loc[tab['proba_wspolna'], c].isna().sum():3d}")
    L.append(f"  godziny OMNI w oknie (próba główna): Newell {rozklad(tab.loc[gl, 'godz_newell'])}")
    L.append(f"                                       Ap     {rozklad(tab.loc[gl, 'godz_ap'])}")

    L.append("\n== ROZKŁADY POJEDYNCZYCH ZMIENNYCH (próba główna) ==")
    for c in kol_rap + ["tlo_m3", "tlo_msis_m3", "lt_wezla_sr_h"]:
        L.append(f"  {c:16s} {rozklad(tab.loc[gl, c])}")
    L.append(f"  burza_po_burzy = 1: {int(tab.loc[gl, 'burza_po_burzy'].sum())} z {gl.sum()}")

    L.append("\n== INTERPRETACJE (wybory spoza reguł D001–D020; opis w nagłówku src/pilotaz_dane.py) ==")
    L += ["  I1 orbita z ukrytym przejściem przez węzeł (czas > 1,1 × mediana) jest nieważna",
          "  I2 środek orbity = połowa między pierwszym i ostatnim wierszem",
          "  I3 LT węzła wstępującego = LT pierwszego wiersza orbity",
          "  I4 Newell z |sin(θ_c/2)|; godzina ważna przy V, By, Bz; jednostki surowe",
          "  I5 dzień t₀ = data UTC; dzień roku całkowity; F10.7 dzienne = średnia godzinowych OMNI",
          f"  I6 pymsis NRLMSISE-00, indeksy z {PLIK_SW} (CelesTrak), opcje domyślne",
          "  I7 y, tło, LT, wysokość tylko z orbit ważnych"]
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_RAPORT}")


if __name__ == "__main__":
    main()
