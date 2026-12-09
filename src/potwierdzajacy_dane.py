"""
potwierdzajacy_dane.py — tabela wejściowa TESTU POTWIERDZAJĄCEGO (D012, D025): jeden wiersz na burzę 2006–2024.

Buduje results/potwierdzajacy_tabela.csv, results/anomalia_no_v4_2006_2024.csv oraz raport
results/potwierdzajacy_dane_kontrole.txt. Raport zawiera WYŁĄCZNIE kontrole jakości: liczności prób, braki,
odrzucone orbity i burze z powodem, rozkłady POJEDYNCZYCH zmiennych. Skrypt nie liczy żadnej statystyki
łączącej y z A_NO i nie dopasowuje modeli A ani B.

Reguły (notes/decyzje.md):
  D025 pkt 1  — burze z katalogu 2002–2024 (D004), t₀ w 2006–2024; pełne pokrycie wg D011 pkt 8
               (48 bloków 3 h w [t₀−72 h, t₀+72 h), blok pokryty przy ≥ 50% nominalnej liczby wierszy =
               mediana wierszy na dzień / 8); wiersze z flagą jakości W2 (TU Delft/ESA: gęstość skończona,
               0 < ρ < 1 i validity_flag = 0; Sutton: wiersz pliku po usunięciu duplikatów, D011 pkt 4).
  D025 pkt 2  — satelita = pierwszy z pełnym pokryciem: CHAMP (Sutton) → GRACE-A (Sutton) → GRACE-A (TU Delft/ESA)
               → GRACE-FO 1 → Swarm C (POD) → Swarm A (POD). Kategorie: CHAMP-Sutton, GRACE-A-Sutton, GRACE-A-TUD,
               GRACE-FO, Swarm. Łączenie kategorii < 5 burz w cyklu (K4) — tu tylko raportowane (liczności).
  D025 pkt 3  — y na wysokości satelity: y = ln(maks. średnia orbitalna ρ_obs w [t₀, t₀+72 h) / tło), tło =
               mediana średnich orbitalnych ρ_obs w oknie tła; średnia wysokość orbit w [t₀, t₀+72 h) jako
               zmienna (h_sr_km); anom_tlo = ln(mediana po orbitach tła średniej orbitalnej r), r = ρ_obs/ρ_MSIS
               na wysokości satelity: Sutton — kolumna MSIS z pliku (D022), TU Delft/ESA — pymsis NRLMSISE-00
               (version=0) z indeksami z zamrożonej kopii data/raw/SW-All.csv.
  D025 pkt 4  — reszta bez zmian: D013 (energia Newell), D014 (A_NO lnAp), D019 (orbity, okna tła −3…−1 główne,
               −2…−1, −5…−1; −5…−1 wymaga pokrycia [t₀−120 h, t₀)), D020 (zmienne), I1–I7 (D021).
  D009/D014   — A_NO: model ln P na wszystkich dniach 2002–2024, wariant lnAp, poza próbą (model bez roku t₀);
               funkcje z src/etap3d_anomalia.py bez zmian. Kontrola: ten sam kod dla burz 2002–2005 musi
               odtworzyć results/anomalia_no_v4_2002_2005.csv.

Wybory spoza reguł (do akceptacji autora; opisane też w raporcie):
  I8  orbita ważna (D019: ≥ 90% nominalnej liczby przedziałów 3°): dla Suttona nominalnie 120 przedziałów jak
      w pilotażu; dla TU Delft/ESA (stały krok czasu, 10 s ACC / 30 s POD) nominalna liczba wierszy orbity =
      mediana liczby wierszy W2 w orbitach danego produktu zaczynających się od węzła; ważna przy ≥ 90% tej mediany.
      I1 (czas > 1,1 × mediana) bez zmian, osobno dla każdego produktu.
  I9  LT węzła wstępującego: Sutton — kolumna LT; TU Delft/ESA — zmienna local_solar_time pierwszego wiersza
      orbity (I3).
  I10 cykle w raporcie liczności: rok t₀ ≤ 2019 / ≥ 2020 (D025 pkt 5: 2006–2019 / 2020–2024); kategoria
      odniesienia w cyklu = najliczniejsza w próbie głównej tego cyklu (D025 pkt 2).
  I11 sekundy przestępne dla Suttona 2006–2012: GPS − UTC = 14 s od 2006-01-01, 15 s od 2009-01-01,
      16 s od 2012-07-01 (IERS Bulletin C).

Użycie:  python src/potwierdzajacy_dane.py
"""

import io
import sys
import tarfile
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from omni import wczytaj_omni  # noqa: E402
from pilotaz_dane import energia, f107, rozklad  # noqa: E402

PLIK_KATALOG = Path("results/katalog_burz_2002_2024_laczenie24h.csv")
PLIK_INWENT = Path("results/inwentaryzacja_2006_2024_burze.csv")
PLIK_A_NO_PILOT = Path("results/anomalia_no_v4_2002_2005.csv")
PLIK_A_NO = Path("results/anomalia_no_v4_2006_2024.csv")
PLIK_WYNIK = Path("results/potwierdzajacy_tabela.csv")
PLIK_RAPORT = Path("results/potwierdzajacy_dane_kontrole.txt")
PLIK_SW = Path("data/raw/SW-All.csv")
FOLDER_ESA = Path("data/raw/esa_dns")
FOLDER_SUTTON = Path("data/raw/sutton_v2.3")

ROK_OD, ROK_DO = 2006, 2024
OKNA_TLA = {"m3": 3, "m2": 2, "m5": 5}
OKNO_BURZY_H = 72
BLOK_H = 3
PROG_BLOKU = 0.5
PROG_ORBITY = 0.9
PRZEDZIALY_SUTTON = 120
MAKS_CZAS_ORBITY = 1.1
LATA_OMNI = range(2005, 2025)          # 2005: F10.7_81 wstecz dla początku 2006
PODZIAL_CYKLI = 2020                   # I10

# D025 pkt 2: kolejność i kategorie
KOLEJNOSC = ["S_CHAMP", "S_GRACEA", "T_GRACE1", "T_GRACEFO1", "T_SWC_POD", "T_SWA_POD"]
KATEGORIA = {"S_CHAMP": "CHAMP-Sutton", "S_GRACEA": "GRACE-A-Sutton", "T_GRACE1": "GRACE-A-TUD",
             "T_GRACEFO1": "GRACE-FO", "T_SWC_POD": "Swarm", "T_SWA_POD": "Swarm"}
KATEGORIE = ["CHAMP-Sutton", "GRACE-A-Sutton", "GRACE-A-TUD", "GRACE-FO", "Swarm"]
OPIS = {"S_CHAMP": "CHAMP (Sutton v2.3)", "S_GRACEA": "GRACE-A (Sutton v2.3)", "T_GRACE1": "GRACE-A (TU Delft/ESA)",
        "T_GRACEFO1": "GRACE-FO 1 (TU Delft/ESA)", "T_SWC_POD": "Swarm C (POD)", "T_SWA_POD": "Swarm A (POD)"}
SUTTON_SAT = {"S_CHAMP": ("champ", range(2006, 2011)), "S_GRACEA": ("graceA", range(2006, 2013))}
GPS_MINUS_UTC = [("1999-01-01", 13), ("2006-01-01", 14), ("2009-01-01", 15), ("2012-07-01", 16)]   # I11

KOLUMNY_MODELU = ["energia_newell", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt",
                  "h_sr_km", "burza_po_burzy", "A_NO"]


# ---------------------------------------------------------------- wczytywanie gęstości
def _gps_utc(t_gps: np.ndarray) -> np.ndarray:
    out = np.full(len(t_gps), np.nan)
    for od, dt in GPS_MINUS_UTC:
        out[t_gps >= np.datetime64(od, "s").astype(np.int64) + dt] = dt
    assert np.isfinite(out).all()
    return out


def wczytaj_sutton(prod: str) -> dict:
    """Wszystkie wiersze Suttona (po usunięciu duplikatów w obrębie pliku dnia, D011 pkt 4), posortowane w UTC."""
    sat, lata = SUTTON_SAT[prod]
    cz, dzienne, pliki = [], [], []
    for rok in lata:
        arch = FOLDER_SUTTON / f"Density_{sat}_3deg_{rok}_v2.3.ascii.tar.gz"
        if not arch.exists():
            raise FileNotFoundError(f"Brak {arch} (instrukcja w data/README.md)")
        pliki.append(arch.name)
        with tarfile.open(arch) as tar:
            for m in tar.getmembers():
                if not m.isfile() or not m.name.endswith(".ascii"):
                    continue
                rr, ddd = Path(m.name).stem.split("_")[-2:]
                dzien = np.datetime64(f"20{rr}-01-01") + np.timedelta64(int(ddd) - 1, "D")
                linie = tar.extractfile(m).read().decode("ascii").splitlines()[2:]
                tok = [l.split() for l in linie if l.strip()]
                tok = [t for t in tok if len(t) == 19]
                if not tok:
                    continue
                a = pd.DataFrame(np.array(tok, dtype=float)).drop_duplicates().to_numpy()
                t_gps = dzien.astype("datetime64[s]").astype(np.int64) + a[:, 2]
                cz.append(np.column_stack([t_gps - _gps_utc(t_gps), a[:, 4], a[:, 5], a[:, 6], a[:, 7],
                                           a[:, 11], a[:, 14]]))
                dzienne.append(len(a))
    a = np.concatenate(cz)
    a = a[np.argsort(a[:, 0], kind="stable")]
    return {"t": a[:, 0], "lat": a[:, 1], "lon": a[:, 2], "h": a[:, 3], "lt": a[:, 4], "rho": a[:, 5],
            "rho_msis": a[:, 6], "nominal_dzien": float(np.median(dzienne)), "n_wszystkie": len(a),
            "n_dni": len(dzienne), "pliki": pliki}


def _czytaj_cdf(sciezka: str) -> dict:
    import cdflib
    p = Path(sciezka)
    dane = p.read_bytes()
    if p.suffix == ".ZIP":
        with zipfile.ZipFile(io.BytesIO(dane)) as z:
            dane = z.read(next(n for n in z.namelist() if n.endswith(".cdf")))
    tmp = Path("/dev/shm" if Path("/dev/shm").exists() else "/tmp") / f"pt_{p.name}.cdf"
    tmp.write_bytes(dane)
    try:
        c = cdflib.CDF(str(tmp))
        zv = c.cdf_info().zVariables
        t = cdflib.cdfepoch.to_datetime(c.varget("time")).astype("datetime64[ms]").astype(np.int64) / 1e3
        rho = np.asarray(c.varget("density"), float)
        flaga = np.asarray(c.varget("validity_flag")) if "validity_flag" in zv else np.zeros(len(t), int)
        out = {"t": t, "lat": np.asarray(c.varget("latitude"), float), "lon": np.asarray(c.varget("longitude"), float),
               "h": np.asarray(c.varget("altitude"), float) / 1e3,
               "lt": np.asarray(c.varget("local_solar_time"), float), "rho": rho}
        system = c.globalattsget().get("TIME SYSTEM", ["?"])
    finally:
        tmp.unlink()
    w2 = np.isfinite(rho) & (rho > 0) & (rho < 1) & (flaga == 0)
    return {k: v[w2] for k, v in out.items()} | {"n_wiersze": len(t), "czas": system[0] if system else "?"}


def wczytaj_esa(prod: str) -> dict:
    pliki = sorted(str(p) for p in (FOLDER_ESA / prod).glob("*") if p.suffix in (".cdf", ".ZIP"))
    if not pliki:
        raise FileNotFoundError(f"Brak plików {prod} w {FOLDER_ESA}")
    with ProcessPoolExecutor(4) as ex:
        wyn = list(ex.map(_czytaj_cdf, pliki, chunksize=16))
    d = {k: np.concatenate([w[k] for w in wyn]) for k in ("t", "lat", "lon", "h", "lt", "rho")}
    o = np.argsort(d["t"], kind="stable")
    d = {k: v[o] for k, v in d.items()}
    n_dzien = [w["n_wiersze"] for w in wyn]
    d |= {"rho_msis": None, "nominal_dzien": float(np.median(n_dzien)), "n_wszystkie": int(sum(n_dzien)),
          "n_w2": len(d["t"]), "n_dni": len(pliki), "czas": sorted({w["czas"] for w in wyn})}
    # duplikaty czasu (pliki dni nie powinny się nakładać)
    d["n_dupl_czasu"] = int((np.diff(d["t"]) == 0).sum())
    return d


# ---------------------------------------------------------------- pokrycie (D011 pkt 8)
def bloki_pokryte(t: np.ndarray, start: np.ndarray, n_blokow: int, prog: float) -> np.ndarray:
    wynik = []
    for s in start:
        granice = s + np.arange(n_blokow + 1) * BLOK_H * 3600
        liczby = np.diff(np.searchsorted(t, granice, side="left"))
        wynik.append(int((liczby >= prog).sum()))
    return np.array(wynik)


# ---------------------------------------------------------------- orbity (D019, I1–I3, I8)
def orbity(d: dict, sutton: bool) -> dict:
    t, lat = d["t"], d["lat"]
    wezel = np.r_[False, (lat[:-1] < 0) & (lat[1:] >= 0)]
    oid = np.cumsum(wezel)
    starty = np.r_[0, np.flatnonzero(np.diff(oid)) + 1]
    konce = np.r_[starty[1:], len(t)]
    n = konce - starty
    o = {"start": starty, "koniec": konce, "n": n,
         "t_pierwszy": t[starty], "t_ostatni": t[konce - 1],
         "rho": np.add.reduceat(d["rho"], starty) / n,
         "h": np.add.reduceat(d["h"], starty) / n,
         "lt_wezla": d["lt"][starty],
         "zaczyna_od_wezla": wezel[starty]}
    o["czas_min"] = (o["t_ostatni"] - o["t_pierwszy"]) / 60
    o["srodek"] = o["t_pierwszy"] + (o["t_ostatni"] - o["t_pierwszy"]) / 2
    nominal = PRZEDZIALY_SUTTON if sutton else float(np.median(n[o["zaczyna_od_wezla"]]))
    prog_n = PROG_ORBITY * nominal
    med = float(np.median(o["czas_min"][n >= prog_n]))
    powod = np.full(len(n), "", dtype=object)
    powod[n < prog_n] = f"< {prog_n:.0f} wierszy (90% z {nominal:.0f})"
    powod[(n >= prog_n) & (o["czas_min"] > MAKS_CZAS_ORBITY * med)] = "ukryte przejście przez węzeł (czas > 1,1 × mediana)"
    powod[(powod == "") & ~o["zaczyna_od_wezla"]] = "początek danych"
    o["powod"] = powod
    o["wazna"] = powod == ""
    o["r"] = np.full(len(n), np.nan)
    if d["rho_msis"] is not None:                                   # Sutton: D022
        o["r"] = np.add.reduceat(d["rho"] / d["rho_msis"], starty) / n
    o["nominal"], o["prog_n"], o["mediana_czasu_min"] = nominal, prog_n, med
    return o


def r_msis(d: dict, o: dict, ktore: np.ndarray) -> np.ndarray:
    """Średnia orbitalna r = ρ_obs / ρ_MSIS (NRLMSISE-00, pymsis) dla wskazanych orbit (D025 pkt 3)."""
    import pymsis
    import pymsis.utils
    pymsis.utils.use_space_weather_file(PLIK_SW)
    idx = np.concatenate([np.arange(o["start"][k], o["koniec"][k]) for k in ktore])
    t = (d["t"][idx] * 1e3).astype(np.int64).astype("datetime64[ms]")
    m = np.empty(len(idx))
    for a in range(0, len(idx), 500_000):
        b = slice(a, a + 500_000)
        out = pymsis.calculate(t[b], d["lon"][idx][b], d["lat"][idx][b], d["h"][idx][b], version=0)
        m[b] = out[..., pymsis.Variable.MASS_DENSITY].ravel()
    r = d["rho"][idx] / m
    granice = np.r_[0, np.cumsum(o["n"][ktore])[:-1]]
    return np.add.reduceat(r, granice) / o["n"][ktore], int(np.isnan(m).sum())


# ---------------------------------------------------------------- A_NO (D009, D014)
def policz_a_no(kat_pelny: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    from etap3c_anomalia import dane_dzienne
    from etap3d_anomalia import a_no, modele_bez_roku
    df = dane_dzienne()
    lata = sorted(set(df.index.year))
    mod = modele_bez_roku(df, "lnAp", lata)
    dni = pd.DatetimeIndex(kat_pelny["t0"].dt.normalize())
    wyn = kat_pelny[["id", "t0"]].copy()
    wyn["A_NO_lnAp"] = [a_no(mod[d.year][0], d) for d in dni]
    pil = pd.read_csv(PLIK_A_NO_PILOT)
    por = pil[["id", "A_NO_lnAp"]].merge(wyn[["id", "A_NO_lnAp"]], on="id", suffixes=("_plik", "_teraz"))
    roz = (por["A_NO_lnAp_plik"] - por["A_NO_lnAp_teraz"]).abs()
    kontrola = {"n": len(por), "maks_roznica": float(roz.max()),
                "braki_zgodne": bool((por["A_NO_lnAp_plik"].isna() == por["A_NO_lnAp_teraz"].isna()).all())}
    return wyn, kontrola


# ---------------------------------------------------------------- główna procedura
def main():
    kat_pelny = pd.read_csv(PLIK_KATALOG, parse_dates=["t0"])
    kat = kat_pelny[(kat_pelny["t0"].dt.year >= ROK_OD) & (kat_pelny["t0"].dt.year <= ROK_DO)].reset_index(drop=True)
    t0 = kat["t0"]
    t0_s = t0.to_numpy().astype("datetime64[s]").astype(np.int64).astype(float)
    inw = pd.read_csv(PLIK_INWENT)
    assert (inw["id"].to_numpy() == kat["id"].to_numpy()).all()

    # --- A_NO dla wszystkich burz 2002–2024 (zapis tylko 2006–2024)
    a_all, kontrola_a = policz_a_no(kat_pelny)
    a_all[a_all["t0"].dt.year >= ROK_OD].to_csv(PLIK_A_NO, index=False, float_format="%.5g")
    kat = kat.merge(a_all[["id", "A_NO_lnAp"]].rename(columns={"A_NO_lnAp": "A_NO"}), on="id", how="left",
                    validate="one_to_one")

    # --- pokrycie każdego produktu i przypisanie satelity (D025 pkt 1–2)
    dane, orb, info = {}, {}, {}
    pokrycie = pd.DataFrame({"id": kat["id"]})
    for prod in KOLEJNOSC:
        sutton = prod.startswith("S_")
        d = wczytaj_sutton(prod) if sutton else wczytaj_esa(prod)
        prog = PROG_BLOKU * d["nominal_dzien"] / (24 / BLOK_H)
        pokrycie[f"bloki_{prod}"] = bloki_pokryte(d["t"], t0_s - 72 * 3600, 48, prog)
        pokrycie[f"bloki_m5_{prod}"] = bloki_pokryte(d["t"], t0_s - 120 * 3600, 40, prog)
        pokrycie[f"pelne_{prod}"] = pokrycie[f"bloki_{prod}"] == 48
        info[prod] = {k: v for k, v in d.items() if not isinstance(v, np.ndarray) and k != "rho_msis"}
        info[prod]["prog_bloku"] = prog
        kol_inw = f"pelne_{prod}_w2"
        info[prod]["zgodnosc_inw"] = int((pokrycie[f"pelne_{prod}"].to_numpy() == inw[kol_inw].to_numpy()).sum())
        dane[prod] = d
        orb[prod] = orbity(d, sutton)
        print(f"{prod}: wierszy {len(d['t'])}, orbit {len(orb[prod]['n'])}, pełne pokrycie {pokrycie[f'pelne_{prod}'].sum()}",
              flush=True)

    sat = pd.Series(np.nan, index=kat.index, dtype=object)
    for prod in KOLEJNOSC:
        sat[pokrycie[f"pelne_{prod}"] & sat.isna()] = prod
    kat["produkt"] = sat
    kat["kategoria"] = sat.map(KATEGORIA)

    # --- zmienne gęstości dla burz (na przypisanym satelicie)
    wiersze, odrz_orbit = [], {}
    braki_msis = 0
    for i, s in enumerate(t0_s):
        prod = sat[i]
        r = {}
        if pd.isna(prod):
            wiersze.append(r)
            continue
        o, d = orb[prod], dane[prod]
        sr, waz = o["srodek"], o["wazna"]
        r["bloki_m5"] = int(pokrycie.loc[i, f"bloki_m5_{prod}"])
        w_b = (sr >= s) & (sr < s + OKNO_BURZY_H * 3600)
        for p_, n_ in pd.Series(o["powod"][w_b & ~waz]).value_counts().items():
            odrz_orbit[(prod, "burza", p_)] = odrz_orbit.get((prod, "burza", p_), 0) + n_
        ob = np.flatnonzero(w_b & waz)
        r["n_orbit_burza"] = len(ob)
        r["n_orbit_burza_odrzuc"] = int((w_b & ~waz).sum())
        maks = o["rho"][ob].max() if len(ob) else np.nan
        r["maks_rho_burza"] = maks
        lt = o["lt_wezla"][ob]
        r["sin_lt"] = np.sin(2 * np.pi * lt / 24).mean() if len(ob) else np.nan
        r["cos_lt"] = np.cos(2 * np.pi * lt / 24).mean() if len(ob) else np.nan
        r["lt_wezla_sr_h"] = lt.mean() if len(ob) else np.nan
        r["h_sr_km"] = o["h"][ob].mean() if len(ob) else np.nan
        # orbity tła (wszystkie okna) — r z MSIS liczone raz dla [t₀ − 120 h, t₀)
        w_all = (sr >= s - 120 * 3600) & (sr < s) & waz
        if d["rho_msis"] is None:
            k = np.flatnonzero(w_all & np.isnan(o["r"]))
            if len(k):
                o["r"][k], nb = r_msis(d, o, k)
                braki_msis += nb
        for kk, dni in OKNA_TLA.items():
            w_t = (sr >= s - 24 * dni * 3600) & (sr < s)
            for p_, n_ in pd.Series(o["powod"][w_t & ~waz]).value_counts().items():
                odrz_orbit[(prod, f"tło {kk}", p_)] = odrz_orbit.get((prod, f"tło {kk}", p_), 0) + n_
            ot = np.flatnonzero(w_t & waz)
            r[f"n_orbit_tlo_{kk}"] = len(ot)
            tlo = np.median(o["rho"][ot]) if len(ot) else np.nan
            r_tlo = np.median(o["r"][ot]) if len(ot) else np.nan
            r[f"tlo_{kk}"] = tlo
            r[f"r_tlo_{kk}"] = r_tlo
            r[f"anom_tlo_{kk}"] = np.log(r_tlo)
            r[f"y_{kk}"] = np.log(maks / tlo)
            r[f"h_tlo_{kk}"] = o["h"][ot].mean() if len(ot) else np.nan
        wiersze.append(r)
    gest = pd.DataFrame(wiersze, index=kat.index)

    # --- OMNI
    omni = wczytaj_omni(LATA_OMNI)
    en = energia(omni, t0)
    fx = f107(omni, t0)

    tab = pd.concat([kat[["id", "t0", "dst_min", "A_NO", "produkt", "kategoria"]], gest, en, fx], axis=1)
    doy = tab["t0"].dt.normalize().dt.day_of_year
    tab["sin_rok"] = np.sin(2 * np.pi * doy / 365.25)
    tab["cos_rok"] = np.cos(2 * np.pi * doy / 365.25)
    tab["burza_po_burzy"] = kat["po_poprz_od_konca"].astype(bool).astype(int)
    tab["cykl"] = np.where(tab["t0"].dt.year < PODZIAL_CYKLI, "2006–2019", "2020–2024")
    for kat_ in KATEGORIE:
        tab[f"sat_{kat_}"] = (tab["kategoria"] == kat_).astype(int)

    # --- próby i powody odrzucenia
    powody = {k: [] for k in OKNA_TLA}
    for i, r in tab.iterrows():
        wsp = []
        if pd.isna(r["produkt"]):
            wsp.append("brak satelity z pełnym pokryciem [t₀−72 h, t₀+72 h) (D025 pkt 1–2)")
        if pd.isna(r["A_NO"]):
            wsp.append("brak A_NO (D009: < 2 dni z resztą w −3…−1)")
        if pd.isna(r["energia_newell"]):
            wsp.append(f"energia Newell: {r['godz_newell']} z 72 h < 66")
        if pd.isna(r["F107_81"]):
            wsp.append(f"F10.7_81: {r['F107_81_dni']:.0f} dni < 40")
        if pd.isna(r["F107_t0"]):
            wsp.append("brak F10.7(t₀)")
        if pd.notna(r["produkt"]) and r["n_orbit_burza"] == 0:
            wsp.append("brak ważnej orbity w [t₀, t₀+72 h)")
        for k in OKNA_TLA:
            p = list(wsp)
            if pd.notna(r["produkt"]):
                if k == "m5" and r["bloki_m5"] != 40:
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

    raport(tab, pokrycie, info, orb, odrz_orbit, kontrola_a, a_all, braki_msis)


# ---------------------------------------------------------------- raport (tylko kontrole jakości)
def raport(tab, pokrycie, info, orb, odrz_orbit, kontrola_a, a_all, braki_msis):
    gl = tab["proba_glowna"]
    L = ["TEST POTWIERDZAJĄCY — KONTROLE JAKOŚCI DANYCH WEJŚCIOWYCH (D012, D025)",
         "Raport zawiera wyłącznie liczności, braki, rozkłady POJEDYNCZYCH zmiennych i odrzucenia.",
         "Nie liczono żadnej statystyki łączącej y z A_NO; modele A i B nie były dopasowywane.", "",
         f"Katalog: {PLIK_KATALOG}; burz z t₀ w {ROK_OD}–{ROK_DO}: {len(tab)}",
         f"A_NO (D009/D014, lnAp, model bez roku t₀): {PLIK_A_NO}",
         f"  kontrola kodu: burze 2002–2005 przeliczone teraz a {PLIK_A_NO_PILOT}: n = {kontrola_a['n']}, "
         f"maks. |różnica| = {kontrola_a['maks_roznica']:.2e}, braki zgodne: {'TAK' if kontrola_a['braki_zgodne'] else 'NIE'}",
         ""]

    L.append("== 1. ŹRÓDŁA GĘSTOŚCI I POKRYCIE (D011 pkt 8, wiersze W2) ==")
    for prod in KOLEJNOSC:
        f = info[prod]
        o = orb[prod]
        L.append(f"  {OPIS[prod]}: dni {f['n_dni']}; wierszy {f['n_wszystkie']}"
                 + (f", W2 {f['n_w2']} ({f['n_w2'] / f['n_wszystkie']:.1%})" if "n_w2" in f else " (po usunięciu duplikatów)")
                 + f"; nominalnie {f['nominal_dzien'] / 8:.0f} wierszy/blok, próg {f['prog_bloku']:.0f}"
                 + (f"; czas w plikach: {', '.join(f['czas'])}; powtórzone chwile: {f['n_dupl_czasu']}" if "czas" in f else "; czas GPS → UTC (I11)"))
        L.append(f"    pełne pokrycie: {int(pokrycie[f'pelne_{prod}'].sum())} burz; zgodność flagi z {PLIK_INWENT}: "
                 f"{f['zgodnosc_inw']}/{len(tab)}")
        L.append(f"    orbity: {len(o['n'])}, ważne {int(o['wazna'].sum())}; nominalnie {o['nominal']:.0f} wierszy/orbitę, "
                 f"próg {o['prog_n']:.0f}; mediana czasu orbity {o['mediana_czasu_min']:.2f} min")
        for p_, n_ in pd.Series(o["powod"][~o["wazna"]]).value_counts().items():
            L.append(f"      odrzucone — {p_}: {n_}")

    L.append("\n== 2. PRZYPISANIE SATELITY (D025 pkt 2: pierwszy z pełnym pokryciem) ==")
    for prod in KOLEJNOSC:
        L.append(f"  {OPIS[prod]:28s} pełne {int(pokrycie[f'pelne_{prod}'].sum()):4d}   przypisane {int((tab['produkt'] == prod).sum()):4d}")
    L.append(f"  bez satelity: {int(tab['produkt'].isna().sum())}")

    L.append("\n== 3. LICZNOŚCI PRÓB ==")
    for nazwa, kol in [("próba główna (tło −3…−1)", "proba_m3"), ("wariant tła −2…−1", "proba_m2"),
                       ("wariant tła −5…−1", "proba_m5"), ("próba WSPÓLNA (3 warianty tła)", "proba_wspolna")]:
        m = tab[kol]
        L.append(f"  {nazwa:32s}: {int(m.sum()):3d}   (2006–2019: {int((m & (tab.cykl == '2006–2019')).sum())}, "
                 f"2020–2024: {int((m & (tab.cykl == '2020–2024')).sum())}; burza po burzy: {int((m & (tab.burza_po_burzy == 1)).sum())})")
    lata = range(ROK_OD, ROK_DO + 1)
    L.append("  próba główna na rok: " + " ".join(f"{str(r)[2:]}:{int((gl & (tab.t0.dt.year == r)).sum())}" for r in lata))

    L.append("\n  Kategorie satelitów w próbie głównej (D025 pkt 2) — cały okres / 2006–2019 / 2020–2024:")
    for k in KATEGORIE:
        m = gl & (tab["kategoria"] == k)
        L.append(f"    {k:16s} {int(m.sum()):4d} / {int((m & (tab.cykl == '2006–2019')).sum()):4d} / "
                 f"{int((m & (tab.cykl == '2020–2024')).sum()):4d}")
    L.append("  Łączenie w modelach K4 (kategoria < 5 burz w cyklu → kategoria odniesienia = najliczniejsza w cyklu, I10):")
    for c in ("2006–2019", "2020–2024"):
        lic = tab.loc[gl & (tab.cykl == c), "kategoria"].value_counts()
        ref = lic.idxmax() if len(lic) else "—"
        mal = [f"{k} ({v})" for k, v in lic.items() if v < 5]
        L.append(f"    {c}: odniesienie {ref} ({lic.max() if len(lic) else 0}); łączone z odniesieniem: "
                 + (", ".join(mal) if mal else "brak"))
    for c in ("wspólna",):
        m = tab["proba_wspolna"]
        L.append("  próba wspólna, kategorie: " + ", ".join(f"{k} {int((m & (tab.kategoria == k)).sum())}" for k in KATEGORIE))

    L.append("\n== 4. BURZE ODRZUCONE (z powodem; próba główna, potem tylko dodatkowe w wariantach) ==")
    for i, r in tab.iterrows():
        if r["powod_m3"]:
            L.append(f"  {r['id']:3d} {r['t0']:%Y-%m-%d %H}h: {r['powod_m3']}")
    for k in ("m2", "m5"):
        dod = tab[(tab[f"powod_{k}"] != "") & (tab["powod_m3"] == "")]
        L.append(f"  — tylko w wariancie {k}: " + ("brak" if dod.empty else ""))
        for i, r in dod.iterrows():
            L.append(f"  {r['id']:3d} {r['t0']:%Y-%m-%d %H}h: {r[f'powod_{k}']}")

    L.append("\n== 5. ORBITY W OKNACH BURZ ==")
    L.append("  odrzucone orbity ze środkiem w oknach (suma po burzach przypisanych do produktu):")
    for (prod, okno, p_), n_ in sorted(odrz_orbit.items()):
        L.append(f"    {OPIS[prod]:26s} {okno:7s} — {p_}: {n_}")
    L.append("  liczba ważnych orbit na burzę (próba główna):")
    for c in ["n_orbit_burza", "n_orbit_tlo_m2", "n_orbit_tlo_m3", "n_orbit_tlo_m5", "n_orbit_burza_odrzuc"]:
        L.append(f"    {c:22s} " + rozklad(tab.loc[gl, c]))
        for k in KATEGORIE:
            L.append(f"      {k:20s} " + rozklad(tab.loc[gl & (tab.kategoria == k), c]))
    L.append(f"  pymsis: wartości NaN w ρ_MSIS: {braki_msis}")

    kol_rap = ["A_NO", "y_m3", "y_m2", "y_m5", "anom_tlo_m3", "anom_tlo_m2", "anom_tlo_m5", "energia_newell",
               "energia_ap", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt", "h_sr_km", "burza_po_burzy"]
    L.append("\n== 6. BRAKI W KOLUMNACH (wszystkie burze / z satelitą / próba główna / próba wspólna) ==")
    zs = tab["produkt"].notna()
    for c in kol_rap:
        L.append(f"  {c:16s} {tab[c].isna().sum():3d} / {tab.loc[zs, c].isna().sum():3d} / {tab.loc[gl, c].isna().sum():3d} / "
                 f"{tab.loc[tab['proba_wspolna'], c].isna().sum():3d}")
    L.append(f"  godziny OMNI w oknie (próba główna): Newell {rozklad(tab.loc[gl, 'godz_newell'])}")
    L.append(f"                                       Ap     {rozklad(tab.loc[gl, 'godz_ap'])}")

    L.append("\n== 7. ROZKŁADY POJEDYNCZYCH ZMIENNYCH (próba główna) ==")
    for c in kol_rap + ["tlo_m3", "r_tlo_m3", "h_tlo_m3", "lt_wezla_sr_h"]:
        L.append(f"  {c:16s} {rozklad(tab.loc[gl, c])}")
    L.append(f"  burza_po_burzy = 1: {int(tab.loc[gl, 'burza_po_burzy'].sum())} z {int(gl.sum())}")
    L.append("\n  Zmienne gęstości i wysokości osobno w kategoriach satelitów (próba główna):")
    for c in ["y_m3", "anom_tlo_m3", "h_sr_km", "tlo_m3"]:
        L.append(f"  {c}:")
        for k in KATEGORIE:
            L.append(f"    {k:16s} {rozklad(tab.loc[gl & (tab.kategoria == k), c])}")
    a = a_all[a_all["t0"].dt.year >= ROK_OD]["A_NO_lnAp"]
    L.append(f"\n  A_NO, wszystkie burze 2006–2024 (n z wartością {a.notna().sum()} z {len(a)}): {rozklad(a)}")

    L.append("\n== INTERPRETACJE (pilotaż: I1–I7, D021; nowe I8–I11 — do akceptacji autora) ==")
    L += ["  I1–I7 jak w pilotażu (I6 zastąpione przez D022 / D025 pkt 3)",
          "  I8  orbita ważna: Sutton ≥ 90% ze 120 przedziałów; TU Delft/ESA ≥ 90% mediany liczby wierszy W2 w orbitach",
          "      produktu zaczynających się od węzła; I1 osobno dla każdego produktu",
          "  I9  LT węzła: Sutton — kolumna LT; TU Delft/ESA — local_solar_time pierwszego wiersza orbity",
          "  I10 cykl wg roku t₀ (≤ 2019 / ≥ 2020); kategoria odniesienia w cyklu = najliczniejsza w próbie głównej cyklu",
          "  I11 Sutton 2006–2012: GPS − UTC = 14 s (od 2006-01-01), 15 s (od 2009-01-01), 16 s (od 2012-07-01)",
          "  pymsis: NRLMSISE-00 (version=0), indeksy F10.7/ap z data/raw/SW-All.csv (kopia w Git), wysokość, szer., dł. z pliku"]
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_A_NO}, {PLIK_RAPORT}")


if __name__ == "__main__":
    main()
