"""
gestosc_sutton.py — wczytywanie i kontrola jakości gęstości CHAMP i GRACE-A, Sutton v2.3 (D011).

Źródło: Sutton, E. K. (2011), Accelerometer-Derived Atmospheric Densities from the CHAMP and GRACE
Satellites: Version 2.3, AFRL Technical Memo, DTIC ADA537198. Zenodo DOI 10.5281/zenodo.13287614.
Pliki ASCII (archiwa tar.gz z Zenodo) rozpakowane do data/raw/sutton_v2.3/ascii/{champ,graceA}/RRRR/ascii/.

Format (README.density.v2.3.txt i nagłówek każdego pliku): 2 wiersze nagłówka, potem 19 kolumn
rozdzielonych spacjami; jeden plik = jeden dzień, uśrednienie w przedziałach szerokości co 3°.
Kolumna 18 ma RÓŻNE znaczenie zależnie od satelity (rozstrzyga nagłówek każdego pliku):
  CHAMP   — „Number of Points … that Required Interpolation” (interpolacja orientacji, HISTORY v2.0 pkt 1b;
            tak też Dodatek C raportu),
  GRACE-A — „Number of Points … that were affected by Thrusters” (tak też README.density.v2.3.txt).
W DataFrame kolumna nazywa się n_flag18, a jej znaczenie podaje słownik ZNACZENIE_KOL18.

Czas: „Second of the Day (GPS time, sec)”. Dla 2002–2005 GPS − UTC = 13 s (sekundy przestępne
1999-01-01 i 2006-01-01), więc UTC = GPS − 13 s. Rok i dzień w pliku traktujemy jako datę GPS.

Użycie:
    python src/gestosc_sutton.py                 # kontrola jakości → results/gestosc_sutton_kontrola.txt
    python src/gestosc_sutton.py --msis 3000     # dodatkowo kontrola Dmsis i D400 z pymsis na próbce
    from gestosc_sutton import wczytaj           # DataFrame wszystkich wierszy jednego satelity
"""

import argparse
import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FOLDER = Path("data/raw/sutton_v2.3")
LATA = range(2002, 2006)
SATELITY = ("champ", "graceA")
PLIK_RAPORTU = Path("results/gestosc_sutton_kontrola.txt")

KOLUMNY = ["rok2", "doy", "sek_gps", "lat_bin", "lat", "lon", "h_km", "lt_h", "qd_lat", "mlon",
           "mlt_h", "rho", "rho400", "rho410", "rho_msis", "u_rho", "n_pkt", "n_flag18", "cd"]
ZNACZENIE_KOL18 = {"champ": "Required Interpolation", "graceA": "affected by Thrusters"}
NAGLOWEK_WERSJA = "Version 2.3"

# sekundy przestępne: GPS − UTC obowiązujące od podanej daty UTC (IERS Bulletin C)
GPS_MINUS_UTC = [(pd.Timestamp("1999-01-01"), 13), (pd.Timestamp("2006-01-01"), 14),
                 (pd.Timestamp("2009-01-01"), 15)]

# pliki archiwów z Zenodo: MD5 opublikowane w rekordzie Zenodo (sprawdzone przy pobraniu, D011)
MD5_ZENODO = {
    "Density_champ_3deg_2002_v2.3.ascii.tar.gz": "8f2499fcb5504b6259d3044423ecae17",
    "Density_champ_3deg_2003_v2.3.ascii.tar.gz": "b23d7d66d439fce9db4b388146d25d21",
    "Density_champ_3deg_2004_v2.3.ascii.tar.gz": "fdaf732cf044bc3f5513912c1715befe",
    "Density_champ_3deg_2005_v2.3.ascii.tar.gz": "20cdb82bdd68dcfe8fdc52663d0675e3",
    "Density_graceA_3deg_2002_v2.3.ascii.tar.gz": "8b137683cead2f77398a83603ab8701f",
    "Density_graceA_3deg_2003_v2.3.ascii.tar.gz": "8d2c729a1a785745ee5b89a02ef31537",
    "Density_graceA_3deg_2004_v2.3.ascii.tar.gz": "4bc742f8cee51b6697642672b8cb9f7f",
    "Density_graceA_3deg_2005_v2.3.ascii.tar.gz": "a4a3dbc6f8f4163c4ee806456e028610",
    "README.density.v2.3.txt": "a8d903e0a367c52ea341ef576539336c",
    "HISTORY.density.v2.3.txt": "418cab91ee687562c1825a6cebddb2f8",
    "DataReleaseReport.pdf": "874a69ff6382a46d4678634286cfe63b",
}


def suma(sciezka: Path, alg: str) -> str:
    h = hashlib.new(alg)
    with open(sciezka, "rb") as f:
        for blok in iter(lambda: f.read(1 << 20), b""):
            h.update(blok)
    return h.hexdigest()


def gps_minus_utc(t_gps: pd.Series) -> pd.Series:
    """GPS − UTC w sekundach dla każdej chwili (tablica sekund przestępnych powyżej)."""
    wynik = pd.Series(np.nan, index=t_gps.index)
    for od, dt in GPS_MINUS_UTC:
        wynik[t_gps >= od + pd.Timedelta(seconds=dt)] = dt
    if wynik.isna().any():
        raise ValueError("Czas spoza tablicy sekund przestępnych")
    return wynik


def pliki_dni(sat: str, lata=LATA) -> list[Path]:
    wzor = "Density_3deg_*.ascii" if sat == "champ" else f"Density_{sat}_3deg_*.ascii"
    pliki = []
    for rok in lata:
        pliki += sorted((FOLDER / "ascii" / sat / str(rok) / "ascii").glob(wzor))
    if not pliki:
        sys.exit(f"Brak plików {sat} w {FOLDER / 'ascii' / sat}. Instrukcja w data/README.md.")
    return pliki


def wczytaj_plik(p: Path) -> tuple[pd.DataFrame, dict]:
    """Jeden dzień. Zwraca dane i słownik problemów z formatem (pusty, jeśli wszystko w porządku)."""
    problemy = {}
    with open(p, encoding="ascii", errors="strict") as f:
        w1, w2 = f.readline(), f.readline()
        linie = f.read().splitlines()
    if not w1.startswith(NAGLOWEK_WERSJA):
        problemy["wersja"] = w1.strip()[:60]
    if len(w2.split(";")) != len(KOLUMNY):
        problemy["naglowek_kolumn"] = len(w2.split(";"))
    sat = "champ" if "Density_3deg_" in p.name else "graceA"
    if ZNACZENIE_KOL18[sat] not in w2.split(";")[17]:
        problemy["kolumna18"] = w2.split(";")[17][:70]
    tokeny = [l.split() for l in linie if l.strip()]
    zle = [i for i, t in enumerate(tokeny) if len(t) != len(KOLUMNY)]
    if zle:
        problemy["wiersze_zla_liczba_pol"] = len(zle)
        tokeny = [t for t in tokeny if len(t) == len(KOLUMNY)]
    df = pd.DataFrame(tokeny, columns=KOLUMNY).apply(pd.to_numeric, errors="coerce")
    nnum = int(df.isna().sum().sum())
    if nnum:
        problemy["pola_nienumeryczne"] = nnum
    # zgodność nazwy pliku z datą w pliku
    rr, ddd = p.stem.split("_")[-2:]
    if len(df) and not ((df["rok2"] == int(rr)).all() and (df["doy"] == int(ddd)).all()):
        problemy["data_niezgodna_z_nazwa"] = True
    return df, problemy


def wczytaj(sat: str, lata=LATA, problemy_out: dict | None = None) -> pd.DataFrame:
    """Wszystkie wiersze satelity z kolumnami czasu GPS i UTC (bez żadnego odrzucania wierszy)."""
    czesci = []
    for p in pliki_dni(sat, lata):
        df, pr = wczytaj_plik(p)
        if pr and problemy_out is not None:
            problemy_out[p.name] = pr
        czesci.append(df)
    df = pd.concat(czesci, ignore_index=True)
    rok = 2000 + df["rok2"].astype(int)
    dzien = pd.to_datetime(rok.astype(str), format="%Y") + pd.to_timedelta(df["doy"] - 1, unit="D")
    df["t_gps"] = dzien + pd.to_timedelta(df["sek_gps"], unit="s")
    df["gps_utc_s"] = gps_minus_utc(df["t_gps"])
    df["t_utc"] = df["t_gps"] - pd.to_timedelta(df["gps_utc_s"], unit="s")
    df["sat"] = sat
    return df


def zakresy_dni(dni: list[pd.Timestamp]) -> str:
    """[2002-03-01, 2002-03-02, 2002-03-05] → '2002-03-01…02, 2002-03-05'."""
    if not dni:
        return "brak"
    dni = sorted(dni)
    out, pocz, pop = [], dni[0], dni[0]
    for d in dni[1:] + [None]:
        if d is not None and (d - pop).days == 1:
            pop = d
            continue
        out.append(pocz.strftime("%Y-%m-%d") + ("" if pocz == pop else f"…{pop.strftime('%m-%d')}"))
        if d is not None:
            pocz = pop = d
    return ", ".join(out)


def kontrola(sat: str, df: pd.DataFrame, problemy: dict, L: list[str]) -> None:
    L.append(f"\n=== {sat} ===")
    L.append(f"Pliki z problemami formatu: {len(problemy)}"
             + ("" if not problemy else " → " + "; ".join(f"{k}: {v}" for k, v in list(problemy.items())[:10])))
    L.append(f"Wierszy: {len(df)}; zakres GPS {df['t_gps'].min()} … {df['t_gps'].max()}")

    # kompletność dni
    dni = df["t_gps"].dt.normalize()
    obecne = set(dni.unique())
    for rok in LATA:
        wszystkie = pd.date_range(f"{rok}-01-01", f"{rok}-12-31", freq="D")
        brak = [d for d in wszystkie if d not in obecne]
        L.append(f"  {rok}: dni z plikiem {len(wszystkie) - len(brak)}/{len(wszystkie)}; brak: {zakresy_dni(brak)}")

    # wiersze na dzień
    nd = df.groupby(dni).size()
    med = nd.median()
    L.append(f"Wierszy na dzień: mediana {med:.0f}, min {nd.min()}, max {nd.max()}; "
             f"dni < 50% mediany: {(nd < 0.5 * med).sum()}, < 90%: {(nd < 0.9 * med).sum()}")
    L.append(f"  dni < 50% mediany: {zakresy_dni(list(nd[nd < 0.5 * med].index))}")

    # czas
    sek = df["sek_gps"]
    L.append(f"Sekunda dnia: min {sek.min():.2f}, max {sek.max():.2f} (poza [0, 86400): {((sek < 0) | (sek >= 86400)).sum()})")
    dt = df["t_gps"].diff().dt.total_seconds()
    L.append(f"Czas niemalejący: cofnięcia {(dt < 0).sum()}, powtórzenia {(dt == 0).sum()}; "
             f"duplikaty (czas, przedział): {df.duplicated(['t_gps', 'lat_bin']).sum()}")
    przerwy = dt[dt > 3 * 3600]
    L.append(f"Przerwy > 3 h w szeregu: {len(przerwy)}; łącznie {przerwy.sum() / 86400:.1f} dni; "
             f"najdłuższa {przerwy.max() / 86400 if len(przerwy) else 0:.1f} dni")
    L.append(f"GPS − UTC w danych: {sorted(df['gps_utc_s'].unique())} s; wierszy, w których data UTC ≠ data GPS: "
             f"{(df['t_utc'].dt.normalize() != dni).sum()}")

    # zakresy wartości i kody braku
    L.append("Zakresy (min / mediana / max), NaN, ≤ 0:")
    for k in ["lat_bin", "lat", "lon", "h_km", "lt_h", "qd_lat", "mlt_h", "rho", "rho400", "rho410",
              "rho_msis", "u_rho", "n_pkt", "n_flag18", "cd"]:
        x = df[k]
        L.append(f"  {k:9s} {x.min():12.5g} {x.median():12.5g} {x.max():12.5g}  NaN {x.isna().sum():5d}  "
                 f"≤0 {(x <= 0).sum():5d}  |x|≥1e30 {(x.abs() >= 1e30).sum()}")
    L.append(f"lat_bin poza siatką −90:3:90: {(~df['lat_bin'].isin(range(-90, 91, 3))).sum()}; "
             f"|lat − lat_bin| > 1.5°: {((df['lat'] - df['lat_bin']).abs() > 1.5).sum()}")
    L.append(f"Kolumna 18 ({ZNACZENIE_KOL18[sat]}): n_flag18 > n_pkt: {(df['n_flag18'] > df['n_pkt']).sum()}; "
             f"wiersze z n_flag18 > 0: {(df['n_flag18'] > 0).mean():.1%}; udział punktów: "
             f"{df['n_flag18'].sum() / df['n_pkt'].sum():.1%}")
    dup = df.duplicated(KOLUMNY, keep="first")
    L.append(f"Wiersze identyczne we wszystkich 19 kolumnach (duplikaty do usunięcia, D011): {dup.sum()}")
    ur = df["u_rho"] / df["rho"]
    L.append(f"Niepewność względna u/ρ: mediana {ur.median():.3f}, p95 {ur.quantile(0.95):.3f}, "
             f"max {ur.max():.3f}; wierszy z u/ρ > 0,5: {(ur > 0.5).sum()}")
    r = np.log(df["rho"] / df["rho_msis"])
    L.append(f"ln(ρ/ρ_MSIS) w miejscu satelity: mediana {r.median():+.3f}, SD {r.std():.3f}, "
             f"p1 {r.quantile(0.01):+.3f}, p99 {r.quantile(0.99):+.3f}")
    for prog in (1, 2, 3):
        dn, gr = r < -prog, r > prog
        L.append(f"  ln(ρ/ρ_MSIS) < −{prog}: {dn.sum()} wierszy w {df.loc[dn, 't_gps'].dt.date.nunique()} dniach; "
                 f"> +{prog}: {gr.sum()} wierszy w {df.loc[gr, 't_gps'].dt.date.nunique()} dniach")
    dn = r < -2
    top = df[dn].groupby(df.loc[dn, 't_gps'].dt.date).size().sort_values(ascending=False).head(5)
    L.append("  dni z największą liczbą wierszy ln(ρ/ρ_MSIS) < −2: " + ", ".join(f"{d} ({n})" for d, n in top.items()))

    # D400 a wzór z §5.3: ρ400 = ρ · ρ_MSIS(400)/ρ_MSIS(h); sprawdzalne bez MSIS: stosunek ρ400/ρ ≥ 1, gdy h > 400
    k400 = df["rho400"] / df["rho"]
    zly = ((df["h_km"] > 400.5) & (k400 < 1)) | ((df["h_km"] < 399.5) & (k400 > 1))
    L.append(f"Znak normalizacji ρ400/ρ niezgodny z wysokością: {zly.sum()}; ρ400/ρ: mediana {k400.median():.3f}, "
             f"min {k400.min():.3f}, max {k400.max():.3f}")
    # ρ410/ρ400 powinien zależeć tylko od MSIS (skala wysokości) — sprawdzenie spójności
    k = np.log(df["rho400"] / df["rho410"])
    L.append(f"ln(ρ400/ρ410) (=10 km / H_MSIS): mediana {k.median():.4f}, min {k.min():.4f}, max {k.max():.4f} "
             f"→ H ≈ {10 / k.median():.1f} km")

    # geometria orbity
    L.append("Geometria orbity (dzienne): rok | h śr. min–max [km] | max |lat| | LT węzła wstępującego (mediana miesięczna, początek→koniec roku)")
    df_w = df.assign(dlat=df["lat"].diff())
    wezly = df_w[(df_w["lat_bin"] == 0) & (df_w["dlat"] > 0)]
    for rok in LATA:
        d = df[df["t_gps"].dt.year == rok]
        if d.empty:
            continue
        hd = d.groupby(d["t_gps"].dt.normalize())["h_km"].mean()
        w = wezly[wezly["t_gps"].dt.year == rok]
        ltm = w.groupby(w["t_gps"].dt.month)["lt_h"].median()
        L.append(f"  {rok} | {hd.min():.0f}–{hd.max():.0f} | {d['lat'].abs().max():.2f} | "
                 + " ".join(f"{m}:{v:.1f}" for m, v in ltm.items()))
    L.append(f"Przedziały szerokości na orbitę: wierszy na dzień / liczba węzłów wstępujących = "
             f"{len(df) / max(len(wezly), 1):.1f}")


def kontrola_msis(df: pd.DataFrame, n: int, L: list[str], ziarno: int = 20261209) -> None:
    """Sprawdza na próbce: (1) Dmsis z pliku vs NRLMSISE-00 z pymsis w położeniu satelity (czas UTC);
    (2) ρ400 z pliku vs ρ·MSIS00(400)/MSIS00(h); (3) ten sam wzór z NRLMSIS 2.0 (wersja z planu §5.1).
    Indeksy F10.7/ap: domyślne źródło pymsis (CelesTrak SW-All) — inne niż użyte przez Suttona."""
    import pymsis
    s = df.sample(n=min(n, len(df)), random_state=ziarno)
    t = s["t_utc"].values.astype("datetime64[s]")
    lon, lat, h = s["lon"].values, s["lat"].values, s["h_km"].values

    def gest(wersja, alt):
        out = pymsis.calculate(t, lon, lat, alt, version=wersja)
        return out[..., pymsis.Variable.MASS_DENSITY].ravel()

    m00_h = gest(0, h)
    m00_400 = gest(0, np.full_like(h, 400.0))
    m20_h = gest(2.0, h)
    m20_400 = gest(2.0, np.full_like(h, 400.0))
    sat = s["sat"].iloc[0]
    a = np.log(s["rho_msis"].values / m00_h)
    L.append(f"\n--- {sat}: kontrola MSIS na próbce n = {len(s)} (pymsis {pymsis.__version__}) ---")
    L.append(f"ln(Dmsis_plik / MSIS00_pymsis(h)): mediana {np.median(a):+.4f}, p5 {np.percentile(a, 5):+.4f}, "
             f"p95 {np.percentile(a, 95):+.4f}")
    b = np.log(s["rho400"].values / (s["rho"].values * m00_400 / m00_h))
    L.append(f"ln(ρ400_plik / [ρ·MSIS00(400)/MSIS00(h)]): mediana {np.median(b):+.4f}, p5 {np.percentile(b, 5):+.4f}, "
             f"p95 {np.percentile(b, 95):+.4f}")
    c = np.log((m20_400 / m20_h) / (m00_400 / m00_h))
    L.append(f"ln(współczynnik normalizacji NRLMSIS 2.0 / NRLMSISE-00): mediana {np.median(c):+.4f}, "
             f"p5 {np.percentile(c, 5):+.4f}, p95 {np.percentile(c, 95):+.4f}; "
             f"mediana ln(MSIS00(400)/MSIS00(h)) = {np.median(np.log(m00_400 / m00_h)):+.3f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--msis", type=int, default=0, help="rozmiar próbki do kontroli z pymsis (0 = pomiń)")
    arg = ap.parse_args()

    L = ["KONTROLA DANYCH GĘSTOŚCI — Sutton v2.3 (Zenodo 10.5281/zenodo.13287614), CHAMP i GRACE-A 2002–2005 (D011)",
         "Plik wygenerowany przez src/gestosc_sutton.py; żadne wiersze nie są odrzucane ani poprawiane.",
         "", "Sumy kontrolne (MD5 porównane z rekordem Zenodo; SHA-256 do data/README.md):"]
    for nazwa, md5 in MD5_ZENODO.items():
        p = FOLDER / nazwa
        if not p.exists():
            L.append(f"  {nazwa}: BRAK PLIKU")
            continue
        m = suma(p, "md5")
        L.append(f"  {nazwa}: MD5 {'OK' if m == md5 else 'NIEZGODNE ' + m}; SHA-256 {suma(p, 'sha256')}")

    for sat in SATELITY:
        problemy = {}
        df = wczytaj(sat, problemy_out=problemy)
        kontrola(sat, df, problemy, L)
        if arg.msis:
            kontrola_msis(df, arg.msis, L)

    PLIK_RAPORTU.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_RAPORTU}")


if __name__ == "__main__":
    main()
