"""
kontrola_msis_burze.py — kontrola MSIS na poziomie burz (D026 pkt 3), PRZED budową tabeli testu potwierdzającego.

Dla burz przypisanych wg D025 pkt 2 do CHAMP-Sutton i GRACE-A-Sutton liczy anom_tlo dwiema drogami na tych samych
wierszach i orbitach:
  (a) r = ρ_obs / kolumna MSIS pliku Suttona (D022, D025 pkt 3),
  (b) r = ρ_obs / ρ_pymsis (NRLMSISE-00, version=0, indeksy data/raw/SW-All.csv; czas UTC, dł., szer., wysokość z pliku).
Średnia r w orbicie, mediana po ważnych orbitach okna tła (D019, I1–I3), anom_tlo = ln(mediany).
Podaje korelację Pearsona, SD różnicy (b − a) i SD anom_tlo (a); reguła z D026 pkt 3 (okno −3…−1, każda kategoria osobno):
r ≥ 0,95 i SD różnicy < 1/3 SD anom_tlo → D025 bez zmian; inaczej STOP.

Skrypt czyta tylko gęstość w oknach tła (środek orbity w [t₀ − 120 h, t₀)); nie liczy y, nie czyta A_NO.

Użycie:  python src/kontrola_msis_burze.py   →  results/kontrola_msis_burze.txt, results/kontrola_msis_burze.csv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import inwentaryzacja_2006_2024 as inw  # noqa: E402
from pilotaz_dane import OKNA_TLA, orbity  # noqa: E402
from potwierdzajacy_dane import KATEGORIA, PLIK_INW, PLIK_SW, SUTTON_SAT, wczytaj_sutton  # noqa: E402
from potwierdzajacy_pobierz import KOLEJNOSC  # noqa: E402

PLIK_WYNIK = Path("results/kontrola_msis_burze.csv")
PLIK_RAPORT = Path("results/kontrola_msis_burze.txt")
PROG_R, PROG_SD = 0.95, 1 / 3


def pymsis_wiersze(df: pd.DataFrame, maska: np.ndarray) -> np.ndarray:
    import pymsis
    from pymsis.utils import use_space_weather_file
    use_space_weather_file(str(PLIK_SW))
    wynik = np.full(len(df), np.nan)
    i = np.flatnonzero(maska)
    out = pymsis.calculate(df["t"].to_numpy()[i].astype("datetime64[s]"), df["lon"].to_numpy()[i],
                           df["lat"].to_numpy()[i], df["h_km"].to_numpy()[i], version=0)
    wynik[i] = out[:, pymsis.Variable.MASS_DENSITY]
    return wynik


def statystyki(a: np.ndarray, b: np.ndarray) -> dict:
    m = np.isfinite(a) & np.isfinite(b)
    a, b = a[m], b[m]
    d = b - a
    sd_a = a.std(ddof=1)
    return {"n": len(a), "r": np.corrcoef(a, b)[0, 1], "sd_anom": sd_a, "sd_roznicy": d.std(ddof=1),
            "iloraz": d.std(ddof=1) / sd_a, "sr_roznicy": d.mean(), "maks_abs_roznicy": np.abs(d).max(),
            "sd_anom_b": b.std(ddof=1)}


def main():
    inwt = pd.read_csv(PLIK_INW, parse_dates=["t0"])
    inwt["produkt"] = inw.przypisz(inwt, KOLEJNOSC, "w2").to_numpy()
    wiersze = []
    info = []
    for prod in ("S_CHAMP", "S_GRACEA"):
        burze = inwt[inwt["produkt"] == prod]
        sat, lata = SUTTON_SAT[prod]
        lata = sorted(set(burze["t0"].dt.year) | set((burze["t0"] - pd.Timedelta(hours=122)).dt.year))
        df = wczytaj_sutton(sat, [r for r in lata if r in SUTTON_SAT[prod][1]])
        t = df["t"].to_numpy()
        t0s = burze["t0"].to_numpy().astype("datetime64[s]").astype(np.int64)
        maska = np.zeros(len(df), bool)
        for s in t0s:
            maska |= (t >= s - 122 * 3600) & (t < s + 2 * 3600)
        df["rho_pymsis"] = pymsis_wiersze(df, maska)
        df["r"] = df["rho"] / df["rho_msis"]                      # (a) D022
        df["r_b"] = df["rho"] / df["rho_pymsis"]                  # (b)
        df["t_utc"] = pd.to_datetime(df["t"], unit="s")
        orb = orbity(df)                                          # ważność orbit jak w pilotażu (D019, I1–I3)
        wezel = np.r_[False, (df["lat"].to_numpy()[:-1] < 0) & (df["lat"].to_numpy()[1:] >= 0)]
        g = df.groupby(np.cumsum(wezel))
        orb["r_b"] = g["r_b"].mean()
        orb["n_bez_pymsis"] = g["rho_pymsis"].apply(lambda x: int(x.isna().sum()))
        srodek = orb["srodek"].to_numpy().astype("datetime64[s]").astype(np.int64)
        waz = orb["wazna"].to_numpy()
        info.append((prod, len(burze), int(maska.sum()), lata))
        for (_, b), s in zip(burze.iterrows(), t0s):
            w = {"id": b["id"], "t0": b["t0"], "kategoria": KATEGORIA[prod]}
            for k, dni in OKNA_TLA.items():
                ot = orb.loc[(srodek >= s - 24 * dni * 3600) & (srodek < s) & waz]
                w[f"n_orbit_{k}"] = len(ot)
                w[f"orbity_bez_pymsis_{k}"] = int((ot["n_bez_pymsis"] > 0).sum())
                w[f"anom_a_{k}"] = np.log(ot["r"].median()) if len(ot) else np.nan
                w[f"anom_b_{k}"] = np.log(ot["r_b"].median()) if len(ot) else np.nan
            wiersze.append(w)
        print(f"{prod}: {len(burze)} burz, pymsis dla {maska.sum()} wierszy", flush=True)

    tab = pd.DataFrame(wiersze)
    tab.to_csv(PLIK_WYNIK, index=False, float_format="%.6g")
    raport(tab, info)


def raport(tab, info):
    L = ["KONTROLA MSIS NA POZIOMIE BURZ (D026 pkt 3) — przed budową tabeli testu potwierdzającego",
         "anom_tlo (a): kolumna MSIS pliku Suttona (D022);  (b): pymsis NRLMSISE-00 (version=0), SW-All.csv z Git.",
         "Te same wiersze i ważne orbity (D019, I1–I3); różnica = (b) − (a); SD z ddof = 1. Nie liczono y; A_NO nie czytane.",
         ""]
    for prod, n, nw, lata in info:
        L.append(f"  {prod}: burz {n}; wierszy z pymsis {nw}; lata plików {lata}")
    braki = int(tab.filter(like="orbity_bez_pymsis").to_numpy().sum())
    L.append(f"  orbit użytych w oknach tła z brakującym pymsis w którymkolwiek wierszu: {braki}")
    L.append("")
    L.append(f"{'okno':5s} {'kategoria':16s} {'n':>3s} {'Pearson r':>9s} {'SD anom(a)':>10s} {'SD anom(b)':>10s} "
             f"{'SD różn.':>9s} {'SDr/SDa':>8s} {'śr. różn.':>9s} {'maks|różn.|':>11s}")
    decyzja = {}
    for k in OKNA_TLA:
        for kat in ["CHAMP-Sutton", "GRACE-A-Sutton", "łącznie"]:
            g = tab if kat == "łącznie" else tab[tab["kategoria"] == kat]
            s = statystyki(g[f"anom_a_{k}"].to_numpy(), g[f"anom_b_{k}"].to_numpy())
            L.append(f"{k:5s} {kat:16s} {s['n']:3d} {s['r']:9.4f} {s['sd_anom']:10.4f} {s['sd_anom_b']:10.4f} "
                     f"{s['sd_roznicy']:9.4f} {s['iloraz']:8.3f} {s['sr_roznicy']:+9.4f} {s['maks_abs_roznicy']:11.4f}")
            if k == "m3" and kat != "łącznie":
                decyzja[kat] = (s["r"] >= PROG_R) and (s["iloraz"] < PROG_SD)
    L.append("")
    L.append("REGUŁA (D026 pkt 3; okno m3 = −3…−1, każda kategoria osobno): r ≥ 0,95 i SD różnicy < 1/3 SD anom_tlo(a)")
    for kat, ok in decyzja.items():
        L.append(f"  {kat:16s}: {'SPEŁNIONA' if ok else 'NIESPEŁNIONA'}")
    L.append("  DECYZJA: " + ("D025 bez zmian — budowa tabeli." if all(decyzja.values())
                              else "STOP — pytanie do autora przed budową tabeli."))
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
