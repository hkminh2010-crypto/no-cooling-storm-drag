"""
potwierdzajacy_dane.py — tabela wejściowa testu potwierdzającego (D025): jeden wiersz na burzę z t₀ w 2006–2024.

Buduje results/potwierdzajacy_tabela.csv i raport results/potwierdzajacy_dane_kontrole.txt.
Raport zawiera WYŁĄCZNIE kontrole jakości: liczności, braki, odrzucone burze z powodami, rozkłady POJEDYNCZYCH
zmiennych. Skrypt nie liczy żadnej statystyki łączącej y z A_NO i nie dopasowuje modeli A ani B.

Reguły (notes/decyzje.md):
  D025 pkt 1  burze z katalogu 2002–2024 (D004), t₀ w 2006–2024, pełne pokrycie wg D011 pkt 8 (48/48 bloków 3 h
              w [t₀−72 h, t₀+72 h), blok ≥ 50% nominalnej liczby wierszy), wiersze W2 (gęstość skończona,
              0 < ρ < 1 kg/m³, flaga walidacji = 0; Sutton: wiersz pliku po usunięciu duplikatów).
  D025 pkt 2  satelita = pierwszy z pełnym pokryciem: CHAMP (Sutton) → GRACE-A (Sutton) → GRACE-A (TUD) →
              GRACE-FO 1 → Swarm C (POD) → Swarm A (POD); kategorie CHAMP-Sutton, GRACE-A-Sutton,
              GRACE-A-TUD, GRACE-FO, Swarm.
  D025 pkt 3  y na wysokości satelity (ρ_obs, nie ρ400); średnia wysokość orbit w [t₀, t₀+72 h) jako zmienna;
              anom_tlo = ln(ρ_obs/ρ_MSIS) na wysokości satelity: Sutton — kolumna MSIS pliku (D022);
              TU Delft/ESA — pymsis NRLMSISE-00 (version=0), indeksy z data/raw/SW-All.csv (kopia w Git).
  D025 pkt 4  reszta metody bez zmian: D013 (Newell), D014 (A_NO lnAp), D019 (okna, orbity, tło, y),
              D020 (zmienne), D021 (I1–I7), D022.
  D025 pkt 5  cykle 2006–2019 / 2020–2024 (rok t₀).

Wybory spoza reguł (opisane też w raporcie, sekcja „Interpretacje”):
  I8  Orbity w zbiorach TU Delft/ESA (wiersze co 10 s lub 30 s, nie przedziały 3°): orbitę wyznacza węzeł
      wstępujący z kolumny szerokości (D019) na WSZYSTKICH wierszach (geometria jest ważna także przy fladze);
      orbita dzielona na 120 równych przedziałów czasu (odpowiednik 120 przedziałów 3° argumentu szerokości;
      długość orbity = czas do pierwszego wiersza następnej orbity, gdy ta nie jest odrzucona przez I1,
      inaczej mediana); orbita ważna, gdy ≥ 108 przedziałów ma ≥ 1 wiersz W2 (odpowiednik D019).
      Średnia orbitalna ρ, r i wysokości = średnia średnich z przedziałów (jak średnia z przedziałów 3° u Suttona).
  I9  pymsis liczony dla wierszy W2 w [t₀ − 122 h, t₀ + 2 h) (okna tła z zapasem na orbity na granicy okna).
  I10 Kontrola pymsis: na próbce wierszy Suttona (2006–2012) porównanie pymsis NRLMSISE-00 z kolumną MSIS pliku.
  I12 Skala czasu ESA/TU Delft: zmienna „time” (CDF_EPOCH) traktowana jako UTC, bez przeliczania; każdy plik musi mieć
      atrybut globalny TIME SYSTEM = „UTC” (inaczej błąd). Sutton: GPS → UTC (D011 pkt 2). Sprawdzenie empiryczne
      (CHAMP i GRACE-A: TU Delft a Sutton, te same dni): src/kontrola_czasu_esa.py, results/kontrola_czasu_esa.txt.

Użycie:  python src/potwierdzajacy_pobierz.py   (dane)
         python src/potwierdzajacy_a_no.py       (A_NO)
         python src/potwierdzajacy_dane.py
"""

import io
import sys
import tarfile
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import inwentaryzacja_2006_2024 as inw  # noqa: E402
from gestosc_sutton import KOLUMNY  # noqa: E402
from omni import wczytaj_omni  # noqa: E402
from pilotaz_dane import (MIN_DNI_F107, MIN_GODZIN_OMNI, OKNA_TLA, OKNO_BURZY_H, PROG_ORBITY,  # noqa: E402
                          bloki_pokryte, energia, f107, orbity, rozklad)
from potwierdzajacy_pobierz import KOLEJNOSC, dni_burzy  # noqa: E402

PLIK_INW = Path("results/inwentaryzacja_2006_2024_burze.csv")
PLIK_KATALOG = Path("results/katalog_burz_2002_2024_laczenie24h.csv")
PLIK_A_NO = Path("results/anomalia_no_v4_2006_2024.csv")
PLIK_SW = Path("data/raw/SW-All.csv")
PLIK_WYNIK = Path("results/potwierdzajacy_tabela.csv")
PLIK_RAPORT = Path("results/potwierdzajacy_dane_kontrole.txt")
PLIK_MANIFEST = Path("results/potwierdzajacy_pliki.csv")
LATA_OMNI = range(2005, 2025)
BLOK_H = 3
PRZEDZIALY = 120
MAKS_CZAS_ORBITY = 1.1
KATEGORIA = {"S_CHAMP": "CHAMP-Sutton", "S_GRACEA": "GRACE-A-Sutton", "T_GRACE1": "GRACE-A-TUD",
             "T_GRACEFO1": "GRACE-FO", "T_SWC_POD": "Swarm", "T_SWA_POD": "Swarm"}
OPIS = {"S_CHAMP": "CHAMP (Sutton v2.3)", "S_GRACEA": "GRACE-A (Sutton v2.3)", "T_GRACE1": "GRACE-A (TU Delft/ESA)",
        "T_GRACEFO1": "GRACE-FO 1 (TU Delft/ESA)", "T_SWC_POD": "Swarm C (POD)", "T_SWA_POD": "Swarm A (POD)"}
SUTTON_SAT = {"S_CHAMP": ("champ", range(2006, 2011)), "S_GRACEA": ("graceA", range(2006, 2013))}
KOLUMNY_MODELU = ["energia_newell", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt",
                  "h_sr_km", "burza_po_burzy", "A_NO"]


# ---------------------------------------------------------------- wczytywanie gęstości
def wczytaj_sutton(sat: str, lata) -> pd.DataFrame:
    """Wszystkie wiersze Suttona v2.3 z archiwów tar (bez rozpakowywania); czas GPS → UTC (inw.gps_utc)."""
    czesci = []
    for rok in lata:
        with tarfile.open(inw.FOLDER_SUTTON / f"Density_{sat}_3deg_{rok}_v2.3.ascii.tar.gz") as tar:
            for m in tar.getmembers():
                if not (m.isfile() and m.name.endswith(".ascii")):
                    continue
                linie = tar.extractfile(m).read().decode("ascii").splitlines()[2:]
                tok = [t for t in (l.split() for l in linie if l.strip()) if len(t) == len(KOLUMNY)]
                czesci.append(pd.DataFrame(np.array(tok, dtype=float), columns=KOLUMNY))
    df = pd.concat(czesci, ignore_index=True)
    n_wszystkie = len(df)
    df = df.drop_duplicates(KOLUMNY).reset_index(drop=True)            # D011 pkt 4
    rok = 2000 + df["rok2"].astype(int)
    dzien = pd.to_datetime(rok.astype(str), format="%Y") + pd.to_timedelta(df["doy"] - 1, unit="D")
    t_gps = (dzien + pd.to_timedelta(df["sek_gps"], unit="s")).to_numpy().astype("datetime64[s]").astype(np.int64)
    df["t"] = t_gps - inw.gps_utc(t_gps)
    df["dzien"] = dzien.to_numpy()
    df["w2"] = True
    df = df.sort_values("t", kind="stable").reset_index(drop=True)
    df.attrs.update(n_wszystkie=n_wszystkie, n_dupl=n_wszystkie - len(df))
    return df


def wczytaj_cdf(p: Path) -> pd.DataFrame:
    import cdflib
    dane = p.read_bytes()
    if p.name.endswith(".ZIP"):
        with zipfile.ZipFile(io.BytesIO(dane)) as z:
            dane = z.read(next(n for n in z.namelist() if n.endswith(".cdf")))
    tmp = Path("/dev/shm") / f"pd_{p.name}.cdf"
    tmp.write_bytes(dane)
    try:
        c = cdflib.CDF(str(tmp))
        ts = (c.globalattsget().get("TIME SYSTEM") or ["(brak)"])[0]
        if ts != "UTC":                                                # I12
            raise ValueError(f"{p.name}: TIME SYSTEM = {ts!r}, oczekiwano 'UTC' (I12)")
        t = cdflib.cdfepoch.to_datetime(c.varget("time")).astype("datetime64[s]").astype(np.int64)
        d = pd.DataFrame({"t": t, "lat": c.varget("latitude"), "lon": c.varget("longitude"),
                          "lt_h": c.varget("local_solar_time"), "h_km": np.asarray(c.varget("altitude")) / 1e3,
                          "rho": np.asarray(c.varget("density"), float),
                          "flaga": np.asarray(c.varget("validity_flag"))})
    finally:
        tmp.unlink()
    d["w2"] = np.isfinite(d["rho"]) & (d["rho"] > 0) & (d["rho"] < 1) & (d["flaga"] == 0)
    d["plik"] = p.name
    return d


def wczytaj_esa(prod: str, dni: set) -> pd.DataFrame:
    folder = inw.FOLDER_ESA / prod
    pliki = {}
    for p in sorted(folder.iterdir()):
        dz = pd.Timestamp(p.name.split("__")[1][:8])
        if dz in dni:
            pliki[dz] = p          # sorted → ostatnia (najnowsza) wersja dnia wygrywa
    brak = sorted(d for d in dni if d not in pliki)
    df = pd.concat([wczytaj_cdf(p) for p in pliki.values()], ignore_index=True)
    n = len(df)
    df = df.sort_values("t", kind="stable").drop_duplicates("t").reset_index(drop=True)
    df.attrs.update(pliki=[p.name for p in pliki.values()], n_dni=len(pliki), dni_bez_pliku=brak, n_dupl_czasu=n - len(df),
                    nominal=float(np.median(df.groupby("plik").size())) / (24 / BLOK_H))
    return df


# ---------------------------------------------------------------- orbity TU Delft/ESA (I8)
def orbity_esa(df: pd.DataFrame) -> pd.DataFrame:
    lat = df["lat"].to_numpy()
    wezel = np.r_[False, (lat[:-1] < 0) & (lat[1:] >= 0)]
    orb_id = np.cumsum(wezel)
    t = df["t"].to_numpy()
    g = pd.DataFrame({"orbita": orb_id, "t": t}).groupby("orbita")["t"]
    t_pocz, t_kon = g.min(), g.max()
    czas = (t_kon - t_pocz).to_numpy() / 60.0
    nastepny = np.r_[t_pocz.to_numpy()[1:], np.nan]
    med = np.median(czas[czas > 60])          # do mediany tylko orbity, które nie są fragmentami
    dl = nastepny - t_pocz.to_numpy()
    dl = np.where(np.isfinite(dl) & (dl <= MAKS_CZAS_ORBITY * med * 60 * 1.02), dl, med * 60)
    # przedział czasu w orbicie (0…119)
    poz = (t - t_pocz.to_numpy()[orb_id]) / dl[orb_id]
    prz = np.clip((poz * PRZEDZIALY).astype(int), 0, PRZEDZIALY - 1)
    w2 = df["w2"].to_numpy()
    b = pd.DataFrame({"orbita": orb_id[w2], "prz": prz[w2], "rho": df["rho"].to_numpy()[w2],
                      "h_km": df["h_km"].to_numpy()[w2],
                      "r": (df["rho"] / df["rho_msis"]).to_numpy()[w2] if "rho_msis" in df else np.nan})
    pb = b.groupby(["orbita", "prz"]).mean()                       # średnia w przedziale
    po = pb.groupby(level=0).agg(rho=("rho", "mean"), h_km=("h_km", "mean"), r=("r", "mean"),
                                 n=("rho", "size"))
    pierwszy = pd.DataFrame({"orbita": orb_id, "lt": df["lt_h"].to_numpy(), "lat": lat}).groupby("orbita").first()
    o = pd.DataFrame({"t_pierwszy": pd.to_datetime(t_pocz.to_numpy(), unit="s"),
                      "t_ostatni": pd.to_datetime(t_kon.to_numpy(), unit="s"),
                      "czas_min": czas, "lt_wezla": pierwszy["lt"].to_numpy(),
                      "lat_pierwszy": pierwszy["lat"].to_numpy()}, index=t_pocz.index)
    o = o.join(po.rename(columns={"rho": "rho_orb"}))
    o["n"] = o["n"].fillna(0).astype(int)
    o["srodek"] = o["t_pierwszy"] + (o["t_ostatni"] - o["t_pierwszy"]) / 2
    o["powod_odrzucenia"] = ""
    o.loc[o["n"] < PROG_ORBITY, "powod_odrzucenia"] = f"< {PROG_ORBITY:.0f} przedziałów z wierszem W2"
    za_dluga = (o["powod_odrzucenia"] == "") & (o["czas_min"] > MAKS_CZAS_ORBITY * med)
    o.loc[za_dluga, "powod_odrzucenia"] = "ukryte przejście przez węzeł (czas > 1,1 × mediana)"
    o.loc[(o["powod_odrzucenia"] == "") & (o.index == 0) & (not wezel[0]), "powod_odrzucenia"] = "początek danych"
    o["wazna"] = o["powod_odrzucenia"] == ""
    o.attrs["mediana_czasu_min"] = med
    return o


def msis(df: pd.DataFrame, maska: np.ndarray) -> np.ndarray:
    import pymsis
    from pymsis.utils import use_space_weather_file
    use_space_weather_file(str(PLIK_SW))
    wynik = np.full(len(df), np.nan)
    idx = np.flatnonzero(maska)
    for s in range(0, len(idx), 500_000):
        i = idx[s:s + 500_000]
        out = pymsis.calculate(df["t"].to_numpy()[i].astype("datetime64[s]"), df["lon"].to_numpy()[i],
                               df["lat"].to_numpy()[i], df["h_km"].to_numpy()[i], version=0)
        wynik[i] = out[:, pymsis.Variable.MASS_DENSITY]
    return wynik


def kontrola_msis(sutton: dict) -> list[str]:
    """I10: pymsis NRLMSISE-00 a kolumna MSIS pliku Suttona, próbka 3000 wierszy na satelitę."""
    import pymsis
    from pymsis.utils import use_space_weather_file
    use_space_weather_file(str(PLIK_SW))
    L = []
    rng = np.random.default_rng(20261209)
    for prod, df in sutton.items():
        p = df.iloc[np.sort(rng.choice(len(df), 3000, replace=False))]
        out = pymsis.calculate(p["t"].to_numpy().astype("datetime64[s]"), p["lon"].to_numpy(), p["lat"].to_numpy(),
                               p["h_km"].to_numpy(), version=0)[:, pymsis.Variable.MASS_DENSITY]
        d = np.log(out / p["rho_msis"].to_numpy())
        q = np.percentile(d, [5, 50, 95])
        L.append(f"  {OPIS[prod]:24s} ln(pymsis/MSIS_pliku): p5 {q[0]:+.4f}  mediana {q[1]:+.4f}  p95 {q[2]:+.4f}  (n = 3000)")
    return L


# ---------------------------------------------------------------- zmienne gęstości jednej burzy
def zmienne_burzy(orb: pd.DataFrame, s: int, kol_rho: str) -> dict:
    srodek = orb["srodek"].to_numpy().astype("datetime64[s]").astype(np.int64)
    waz = orb["wazna"].to_numpy()
    r = {}
    w_burzy = (srodek >= s) & (srodek < s + OKNO_BURZY_H * 3600)
    ob = orb.loc[w_burzy & waz]
    r["n_orbit_burza"] = len(ob)
    r["n_orbit_burza_odrzuc"] = int((w_burzy & ~waz).sum())
    r["powody_orbit_burza"] = "; ".join(f"{k}: {v}" for k, v in orb.loc[w_burzy & ~waz, "powod_odrzucenia"]
                                        .value_counts().items())
    maks = ob[kol_rho].max() if len(ob) else np.nan
    r["rho_maks_burza"] = maks
    r["sin_lt"] = np.sin(2 * np.pi * ob["lt_wezla"] / 24).mean() if len(ob) else np.nan
    r["cos_lt"] = np.cos(2 * np.pi * ob["lt_wezla"] / 24).mean() if len(ob) else np.nan
    r["lt_wezla_sr_h"] = ob["lt_wezla"].mean() if len(ob) else np.nan
    r["h_sr_km"] = ob["h_km"].mean() if len(ob) else np.nan
    for k, dni in OKNA_TLA.items():
        w_tla = (srodek >= s - 24 * dni * 3600) & (srodek < s)
        ot = orb.loc[w_tla & waz]
        r[f"n_orbit_tlo_{k}"] = len(ot)
        tlo = ot[kol_rho].median() if len(ot) else np.nan
        r_tlo = ot["r"].median() if len(ot) else np.nan
        r[f"tlo_{k}"] = tlo
        r[f"r_tlo_{k}"] = r_tlo
        r[f"anom_tlo_{k}"] = np.log(r_tlo)
        r[f"y_{k}"] = np.log(maks / tlo)
    return r


def main():
    inwt = pd.read_csv(PLIK_INW, parse_dates=["t0"])
    kat = pd.read_csv(PLIK_KATALOG, parse_dates=["t0"])
    kat = kat[(kat["t0"].dt.year >= 2006) & (kat["t0"].dt.year <= 2024)].reset_index(drop=True)
    assert (kat["id"].to_numpy() == inwt["id"].to_numpy()).all()
    kat["produkt"] = inw.przypisz(inwt, KOLEJNOSC, "w2").to_numpy()
    kat["kategoria"] = kat["produkt"].map(KATEGORIA)
    kat["cykl"] = np.where(kat["t0"].dt.year <= 2019, "2006–2019", "2020–2024")
    a = pd.read_csv(PLIK_A_NO)[["id", "A_NO_lnAp", "A_NO_splAp"]].rename(columns={"A_NO_lnAp": "A_NO"})
    kat = kat.merge(a, on="id", how="left", validate="one_to_one")
    t0_s = kat["t0"].to_numpy().astype("datetime64[s]").astype(np.int64)

    gest = pd.DataFrame(index=kat.index)
    info = {}
    sutton_df = {}
    for prod in KOLEJNOSC:
        m = (kat["produkt"] == prod).to_numpy()
        if not m.any():
            continue
        if prod.startswith("S_"):
            sat, lata = SUTTON_SAT[prod]
            df = wczytaj_sutton(sat, lata)
            df["lt_h"] = df["lt_h"]
            sutton_df[prod] = df
            nominal = df.groupby("dzien").size().median() / (24 / BLOK_H)
            df["r"] = df["rho"] / df["rho_msis"]                       # D022
            df["t_utc"] = pd.to_datetime(df["t"], unit="s")
            orb = orbity(df)                                           # pilotaż (D019, I1–I3)
            orb = orb.rename(columns={"rho400": "rho400_orb"})
            orb["rho_orb"] = df.groupby(np.cumsum(np.r_[False, (df["lat"].to_numpy()[:-1] < 0)
                                                        & (df["lat"].to_numpy()[1:] >= 0)]))["rho"].mean()
            t_w2 = df["t"].to_numpy()
            info[prod] = {"wierszy": df.attrs["n_wszystkie"], "dupl": df.attrs["n_dupl"], "nominal": nominal,
                          "msis": "kolumna pliku (D022)",
                          "pliki": [f"Density_{sat}_3deg_{r}_v2.3.ascii.tar.gz" for r in lata]}
        else:
            dni = set()
            for t0 in kat.loc[m, "t0"]:
                dni.update(dni_burzy(t0))
            df = wczytaj_esa(prod, dni)
            nominal = df.attrs["nominal"]
            tla = np.zeros(len(df), bool)
            t = df["t"].to_numpy()
            for s in t0_s[m]:
                tla |= (t >= s - 122 * 3600) & (t < s + 2 * 3600)
            df["rho_msis"] = msis(df, tla & df["w2"].to_numpy())
            orb = orbity_esa(df)
            t_w2 = t[df["w2"].to_numpy()]
            info[prod] = {"pliki": df.attrs["pliki"], "wierszy": len(df), "dni": df.attrs["n_dni"], "dni_bez_pliku": df.attrs["dni_bez_pliku"],
                          "dupl": df.attrs["n_dupl_czasu"], "nominal": nominal, "w2": float(df["w2"].mean()),
                          "msis": f"pymsis NRLMSISE-00, {int(np.isfinite(df['rho_msis']).sum())} wierszy (I9)"}
        prog = 0.5 * nominal
        info[prod].update(prog=prog, orbit=len(orb), waznych=int(orb["wazna"].sum()),
                          med_czas=orb.attrs["mediana_czasu_min"],
                          odrzucone=orb.loc[~orb["wazna"], "powod_odrzucenia"].value_counts().to_dict())
        bl = bloki_pokryte(t_w2, t0_s[m] - 72 * 3600, 48, prog)
        bl5 = bloki_pokryte(t_w2, t0_s[m] - 120 * 3600, 40, prog)
        gest.loc[m, "bloki_glowne"] = bl
        gest.loc[m, "bloki_m5"] = bl5
        wiersze = [zmienne_burzy(orb, s, "rho_orb") for s in t0_s[m]]
        for kol in wiersze[0]:
            gest.loc[m, kol] = [w[kol] for w in wiersze]
        # orbity ważne w oknach burz tego produktu (do raportu)
        sr = orb["srodek"].to_numpy().astype("datetime64[s]").astype(np.int64)
        w_okn = np.zeros(len(orb), bool)
        for s in t0_s[m]:
            w_okn |= (sr >= s - 120 * 3600) & (sr < s + 72 * 3600)
        info[prod]["orb_okna"] = orb.loc[w_okn]
        print(f"{prod}: {m.sum()} burz, orbit {len(orb)}", flush=True)

    pd.DataFrame([(p, f) for p, d in info.items() for f in d["pliki"]], columns=["produkt", "plik"]).to_csv(
        PLIK_MANIFEST, index=False)
    tab = pd.concat([kat[["id", "t0", "dst_min", "izolowana", "produkt", "kategoria", "cykl", "A_NO", "A_NO_splAp"]],
                     gest], axis=1)
    tab["pokrycie_glowne"] = tab["bloki_glowne"] == 48
    tab["pokrycie_m5"] = tab["bloki_m5"] == 40

    omni = wczytaj_omni(LATA_OMNI)
    en = energia(omni, kat["t0"])
    fx = f107(omni, kat["t0"])
    tab = pd.concat([tab, en, fx], axis=1)
    doy = tab["t0"].dt.normalize().dt.day_of_year
    tab["sin_rok"] = np.sin(2 * np.pi * doy / 365.25)
    tab["cos_rok"] = np.cos(2 * np.pi * doy / 365.25)
    tab["burza_po_burzy"] = kat["po_poprz_od_konca"].astype(bool).astype(int)

    powody = {k: [] for k in OKNA_TLA}
    for i, r in tab.iterrows():
        wsp = []
        if pd.isna(r["produkt"]):
            wsp.append("brak pełnego pokrycia (W2) żadnym satelitą z D025 pkt 2")
        else:
            if not r["pokrycie_glowne"]:
                wsp.append(f"pokrycie {r['produkt']} przeliczone: {r['bloki_glowne']:.0f}/48 bloków")
            if r["n_orbit_burza"] == 0:
                wsp.append("brak ważnej orbity w [t₀, t₀+72 h)")
        if pd.isna(r["A_NO"]):
            wsp.append("brak A_NO (dni −3…−1: < 2 dni z kompletnym modelem ln P)")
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
    tab.drop(columns=["powody_orbit_burza"]).to_csv(PLIK_WYNIK, index=False, float_format="%.6g")
    raport(tab, info, kontrola_msis(sutton_df))


def raport(tab, info, msis_kontrola):
    gl = tab["proba_glowna"]
    L = ["TEST POTWIERDZAJĄCY — KONTROLE JAKOŚCI DANYCH WEJŚCIOWYCH (D025; burze z t₀ w 2006–2024)",
         "Raport zawiera wyłącznie liczności, braki, rozkłady POJEDYNCZYCH zmiennych i odrzucenia.",
         "Nie liczono żadnej statystyki łączącej y z A_NO; modele A i B nie były dopasowywane.", "",
         f"Katalog: {PLIK_KATALOG} (t₀ w 2006–2024: {len(tab)} burz); A_NO: {PLIK_A_NO} (A_NO_lnAp, D014)",
         f"Przypisanie satelity: flagi pełnego pokrycia z {PLIK_INW} (W2; Sutton = W1 = W2), kolejność D025 pkt 2;",
         "pokrycie przypisanego satelity przeliczone tu ponownie z pobranych plików.", ""]

    L.append("== 1. ŹRÓDŁA GĘSTOŚCI (przypisany satelita) ==")
    for prod, d in info.items():
        L.append(f"  {OPIS[prod]}: burz {int((tab['produkt'] == prod).sum())}; wierszy {d['wierszy']}"
                 + (f" (duplikatów usuniętych {d['dupl']})" if prod.startswith("S_") else
                    f" z {d['dni']} plików dziennych; dni bez pliku: {len(d['dni_bez_pliku'])}; powtórzonych czasów {d['dupl']}; "
                    f"udział wierszy W2 {d['w2']:.1%}"))
        L.append(f"    nominalnie {d['nominal']:.1f} wierszy/blok 3 h, próg {d['prog']:.1f}; MSIS: {d['msis']}")
        L.append(f"    orbit {d['orbit']}, ważnych {d['waznych']}; mediana czasu orbity {d['med_czas']:.2f} min; odrzucone: "
                 + (", ".join(f"{k}: {v}" for k, v in d["odrzucone"].items()) or "brak"))
        oo = d["orb_okna"]
        L.append(f"    w oknach [t₀−120 h, t₀+72 h) tych burz: orbit {len(oo)}, ważnych {int(oo['wazna'].sum())}"
                 + "".join(f"; {k}: {v}" for k, v in oo.loc[~oo['wazna'], 'powod_odrzucenia'].value_counts().items()))
        L.append("    ważne orbity w oknach — liczba przedziałów z danymi: " + rozklad(oo.loc[oo["wazna"], "n"]))
        L.append("    ważne orbity w oknach — szerokość pierwszego wiersza [°]: " + rozklad(oo.loc[oo["wazna"], "lat_pierwszy"]))
    L.append("  Kontrola pymsis (I10) na wierszach Suttona 2006–2012:")
    L += msis_kontrola
    L.append("")

    L.append("== 2. LICZNOŚCI PRÓB ==")
    lata = range(2006, 2025)
    L.append(f"  burze: {len(tab)}; z przypisanym satelitą: {tab['produkt'].notna().sum()}; z A_NO: {tab['A_NO'].notna().sum()}; "
             f"z przeliczonym pełnym pokryciem: {int(tab['pokrycie_glowne'].sum())}; z pokryciem [t₀−120 h, t₀): {int(tab['pokrycie_m5'].sum())}")
    for nazwa, kol in [("próba główna (tło −3…−1)", "proba_m3"), ("wariant tła −2…−1", "proba_m2"),
                       ("wariant tła −5…−1", "proba_m5"), ("próba WSPÓLNA (3 okna tła)", "proba_wspolna")]:
        m = tab[kol]
        L.append(f"  {nazwa:28s}: {m.sum():3d}  (2006–2019: {(m & (tab.cykl == '2006–2019')).sum()}, "
                 f"2020–2024: {(m & (tab.cykl == '2020–2024')).sum()}; burza po burzy: {(m & (tab.burza_po_burzy == 1)).sum()})")
    L.append("  próba główna na rok: " + " ".join(f"{str(r)[2:]}:{int((gl & (tab.t0.dt.year == r)).sum())}" for r in lata))
    L.append("  próba główna — kategoria × cykl (K4: kategoria z < 5 burzami w cyklu łączona z najliczniejszą w cyklu):")
    kt = pd.crosstab(tab.loc[gl, "kategoria"], tab.loc[gl, "cykl"], margins=True, margins_name="razem")
    L += ["    " + l for l in kt.to_string().splitlines()]
    L.append("  próba główna — produkt: " + ", ".join(f"{OPIS[p]}: {n}" for p, n in tab.loc[gl, "produkt"].value_counts().items()))
    L.append(f"  burze w grudniu 2019 (granica cyklu wg roku t₀ a wg 2019-12-01): "
             f"{int((gl & (tab.t0 >= '2019-12-01') & (tab.t0.dt.year == 2019)).sum())}")

    L.append("\n== 3. BURZE ODRZUCONE (próba główna; potem tylko dodatkowe w wariantach) ==")
    for i, r in tab[tab["powod_m3"] != ""].iterrows():
        L.append(f"  {r['id']:3d} {r['t0']:%Y-%m-%d %H}h [{r['kategoria'] if pd.notna(r['kategoria']) else '—'}]: {r['powod_m3']}")
    for k in ("m2", "m5"):
        dod = tab[(tab[f"powod_{k}"] != "") & (tab["powod_m3"] == "")]
        L.append(f"  — tylko w wariancie {k}: " + ("brak" if dod.empty else ""))
        for i, r in dod.iterrows():
            L.append(f"  {r['id']:3d} {r['t0']:%Y-%m-%d %H}h [{r['kategoria']}]: {r[f'powod_{k}']}")
    L.append("  odrzucone orbity w [t₀, t₀+72 h) burz z próby głównej (suma): " + (
        "; ".join(f"{k}: {v}" for k, v in pd.Series(
            [p for s in tab.loc[gl, "powody_orbit_burza"] if s for p in s.split("; ")]).str.split(": ").str[0]
            .value_counts().items()) or "brak"))

    L.append("\n== 4. BRAKI W KOLUMNACH (wszystkie burze / z przypisanym satelitą / próba główna / próba wspólna) ==")
    kol_rap = ["A_NO", "y_m3", "y_m2", "y_m5", "anom_tlo_m3", "anom_tlo_m2", "anom_tlo_m5", "energia_newell",
               "energia_ap", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt", "h_sr_km", "burza_po_burzy"]
    zp = tab["produkt"].notna()
    for c in kol_rap:
        L.append(f"  {c:16s} {tab[c].isna().sum():3d} / {tab.loc[zp, c].isna().sum():3d} / "
                 f"{tab.loc[gl, c].isna().sum():3d} / {tab.loc[tab['proba_wspolna'], c].isna().sum():3d}")
    L.append(f"  godziny OMNI w oknie (próba główna): Newell {rozklad(tab.loc[gl, 'godz_newell'])}")
    L.append(f"                                       Ap     {rozklad(tab.loc[gl, 'godz_ap'])}")
    L.append("  liczba ważnych orbit na burzę (próba główna):")
    for c in ["n_orbit_burza", "n_orbit_tlo_m2", "n_orbit_tlo_m3", "n_orbit_tlo_m5", "n_orbit_burza_odrzuc"]:
        L.append(f"    {c:22s} " + rozklad(tab.loc[gl, c]))

    L.append("\n== 5. ROZKŁADY POJEDYNCZYCH ZMIENNYCH (próba główna) ==")
    for c in kol_rap + ["A_NO_splAp", "tlo_m3", "r_tlo_m3", "lt_wezla_sr_h", "dst_min"]:
        L.append(f"  {c:16s} {rozklad(tab.loc[gl, c])}")
    L.append(f"  burza_po_burzy = 1: {int(tab.loc[gl, 'burza_po_burzy'].sum())} z {gl.sum()}")
    L.append("  Osobno w kategoriach satelity (każda zmienna osobno):")
    for c in ["y_m3", "anom_tlo_m3", "h_sr_km", "tlo_m3", "lt_wezla_sr_h"]:
        for kat_, g in tab[gl].groupby("kategoria"):
            L.append(f"    {c:12s} {kat_:15s} {rozklad(g[c])}")
    L.append("  Osobno w cyklach (każda zmienna osobno):")
    for c in ["A_NO", "y_m3", "energia_newell", "F107_81"]:
        for cyk, g in tab[gl].groupby("cykl"):
            L.append(f"    {c:14s} {cyk:10s} {rozklad(g[c])}")

    L.append("\n== 6. INTERPRETACJE (nowe w tym kroku; I1–I7 z D021 bez zmian) ==")
    L += ["  I8  TU Delft/ESA (wiersze co 10 s / 30 s): orbita od węzła wstępującego (szerokość, wszystkie wiersze);",
          "      120 równych przedziałów czasu orbity (odpowiednik przedziałów 3°); ważna przy ≥ 108 przedziałach",
          "      z wierszem W2; średnia orbitalna = średnia średnich z przedziałów (ρ, r, wysokość).",
          "  I9  pymsis NRLMSISE-00 (version=0, indeksy z data/raw/SW-All.csv) dla wierszy W2 w [t₀−122 h, t₀+2 h).",
          "  I10 kontrola zgodności pymsis z kolumną MSIS Suttona na próbce (sekcja 1).",
          "  I11 cykl = rok t₀ (2006–2019 / 2020–2024), dosłownie wg D025 pkt 5.",
          "  I12 czas w plikach ESA/TU Delft = UTC (atrybut TIME SYSTEM = UTC sprawdzany w każdym pliku; bez przeliczania);",
          "      Sutton GPS → UTC (D011 pkt 2). Sprawdzenie empiryczne: results/kontrola_czasu_esa.txt.",
          "  y (D025 pkt 3) = ln(maks. średniej orbitalnej ρ_obs w [t₀, t₀+72 h) / mediana średnich orbitalnych ρ_obs",
          "  w oknie tła); u Suttona kolumna ρ (wysokość satelity), nie ρ400 jak w pilotażu."]
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_RAPORT}")


if __name__ == "__main__":
    main()
