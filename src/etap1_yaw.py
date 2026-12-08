"""
etap1_yaw.py — analiza okresów orientacji (yaw) TIMED i ich śladu w mocy NO.

Uruchomienie (z głównego folderu repozytorium):
    python src/etap1_yaw.py

Robi:
  1. rozkład długości okresów yaw + lista nietypowych,
  2. kontrolę: czy na granicach okresów skacze stosunek GlobalPower/MeasuredPower,
  3. wykres 2003–2004 (results/etap1_yaw.png),
  4. test, czy wahania mocy układają się w fazie z okresami yaw
     (kompozyt względem dnia zmiany orientacji + test z losowym przesunięciem fazy),
     osobno dla MeasuredPower, GlobalPower i sumy pasów 0–55° (liczby do decyzji D002),
     oraz wykres kompozytu (results/etap1_yaw_faza.png).
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from scipy.signal import lombscargle

sys.path.insert(0, str(Path(__file__).parent))
from saber import wczytaj_moc_no  # noqa: E402
from yaw import klasyfikuj_dni, wyznacz_okresy, PLIK_OKRESY  # noqa: E402

FOLDER_WYNIKI = Path("results")
ZIARNO = 20261208          # stałe ziarno losowania -> powtarzalny wynik
N_LOSOWAN = 1000
OKNO_TLA = 121             # dni; średnia krocząca odcinana jako wolny trend (≈ 2 okresy yaw)
OKNO_KOMPOZYTU = 30        # dni przed i po zmianie orientacji
PROG_NIETYPOWY = 6         # |długość − 60| > 6 dni => "nietypowy" (próg przyjęty przeze mnie, opisowy)

# Paleta: sloty 1–3 zwalidowanej palety kategorycznej (dataviz, tryb jasny)
KOLORY = {"MeasuredPower": "#257de0", "GlobalPower": "#f47230", "Pas 0–55°": "#00b894"}
SZARY_LINIE = "#9c9c9c"
TEKST = "#333333"


def styl(ax):
    ax.grid(True, which="major", color="#DDDDDD", lw=0.6)
    for strona in ("top", "right"):
        ax.spines[strona].set_visible(False)


# ---------------------------------------------------------------- 1. długości
def dlugosci(okresy: pd.DataFrame) -> None:
    pelne = okresy[~okresy["uciety"]]
    print("=== 1. Długość okresów yaw (bez 2 okresów uciętych początkiem/końcem pliku) ===")
    print(f"Liczba okresów pełnych: {len(pelne)}; długość: mediana {pelne['dlugosc_dni'].median():.0f}, "
          f"średnia {pelne['dlugosc_dni'].mean():.1f}, min {pelne['dlugosc_dni'].min()}, "
          f"max {pelne['dlugosc_dni'].max()} dni")
    print("Rozkład długości (dni: liczba okresów):")
    print("  " + ", ".join(f"{d}: {n}" for d, n in pelne["dlugosc_dni"].value_counts().sort_index().items()))

    # Odstęp między kolejnymi dniami manewru — miara niezależna od luk na brzegach okresów
    m = pd.to_datetime(okresy["manewr_przed"].dropna()).sort_values()
    odst = m.diff().dt.days.dropna()
    print("Odstęp między kolejnymi dniami 'oba' (manewr):")
    print("  " + ", ".join(f"{d:.0f}: {n}" for d, n in odst.value_counts().sort_index().items()))

    # Zależność od pory roku: miesiąc początku okresu
    p = pelne.copy()
    p["miesiac_startu"] = pd.to_datetime(p["poczatek"]).dt.month
    print("Mediana długości wg miesiąca początku okresu:")
    print("  " + ", ".join(f"{mies:02d}: {v:.0f} (n={n})" for mies, (v, n) in
                          p.groupby("miesiac_startu")["dlugosc_dni"].agg(["median", "size"]).iterrows()))
    print("Średnia długość lat 2002–2012 vs 2013–2026: "
          f"{p.loc[pd.to_datetime(p['poczatek']).dt.year <= 2012, 'dlugosc_dni'].mean():.1f} vs "
          f"{p.loc[pd.to_datetime(p['poczatek']).dt.year > 2012, 'dlugosc_dni'].mean():.1f} dni")

    nietyp = okresy[((okresy["dlugosc_dni"] - 60).abs() > PROG_NIETYPOWY)
                    | ~okresy["poczatek_pewny"] | ~okresy["koniec_pewny"]]
    print(f"\nNietypowe okresy (|długość−60| > {PROG_NIETYPOWY} dni lub granica w luce danych / ucięta plikiem):")
    print(nietyp[["poczatek", "koniec", "orientacja", "dlugosc_dni", "dni_brak",
                  "poczatek_pewny", "koniec_pewny", "uciety"]].to_string())
    bez_manewru = okresy.index[1:][okresy["manewr_przed"].iloc[1:].isna().values]
    print("Zmiany orientacji bez dnia 'oba' przed okresem:",
          [str(okresy.loc[i, "poczatek"]) for i in bez_manewru])

    fig, ax = plt.subplots(figsize=(7, 3.2), dpi=150)
    wart = pelne["dlugosc_dni"].value_counts().sort_index()
    ax.bar(wart.index, wart.values, width=0.8, color=KOLORY["MeasuredPower"])
    ax.set_xticks(range(wart.index.min(), wart.index.max() + 1, 2))
    ax.set_xlabel("długość okresu yaw [dni]")
    ax.set_ylabel("liczba okresów")
    ax.set_title(f"Długość okresów orientacji TIMED, {len(pelne)} pełnych okresów (2002–2026)", fontsize=10)
    styl(ax)
    fig.tight_layout()
    fig.savefig(FOLDER_WYNIKI / "etap1_yaw_dlugosci.png")
    plt.close(fig)


# ---------------------------------------------------------------- 2. skoki stosunku
def skoki_stosunku(df: pd.DataFrame, okresy: pd.DataFrame) -> None:
    print("\n=== 2. Skok ln(GlobalPower/MeasuredPower) na granicach okresów ===")
    lr = np.log(df["GlobalPower"] / df["MeasuredPower"])
    lr_ok = lr.dropna()

    def krok(przed_koniec, po_poczatek, n=5):
        a = lr_ok.loc[:przed_koniec].tail(n)
        b = lr_ok.loc[po_poczatek:].head(n)
        return b.median() - a.median()

    kroki = np.array([krok(pd.Timestamp(okresy.loc[i - 1, "koniec"]), pd.Timestamp(okresy.loc[i, "poczatek"]))
                      for i in okresy.index[1:]])
    # Daty kontrolne: dni odległe o >= 10 dni od każdej granicy
    granice = pd.to_datetime(okresy["poczatek"].iloc[1:]).values
    dni = lr_ok.index
    odl = np.min(np.abs((dni.values[:, None] - granice[None, :]).astype("timedelta64[D]").astype(int)), axis=1)
    kontrolne = dni[odl >= 10]
    kroki_k = np.array([krok(t - pd.Timedelta(days=1), t) for t in kontrolne])
    p99 = np.nanpercentile(np.abs(kroki_k), 99)
    print(f"Granice: {len(kroki)}; mediana |skoku| = {np.median(np.abs(kroki)):.3f}, "
          f"min |skoku| = {np.min(np.abs(kroki)):.3f}")
    print(f"Dni kontrolne: {len(kroki_k)}; mediana |skoku| = {np.nanmedian(np.abs(kroki_k)):.3f}, "
          f"99. percentyl = {p99:.3f}")
    print(f"Granic ze skokiem większym niż 99. percentyl kontroli: {(np.abs(kroki) > p99).sum()} z {len(kroki)}")
    print("Mediana GlobalPower/MeasuredPower w okresach: "
          + ", ".join(f"{o}: {np.exp(lr[faza_or == o].median()):.3f}"
                      for o in ("północna", "południowa")
                      for faza_or in [orientacja_dzienna(df.index, okresy)]))


def orientacja_dzienna(indeks, okresy) -> pd.Series:
    s = pd.Series(np.nan, index=indeks, dtype=object)
    for _, r in okresy.iterrows():
        s.loc[pd.Timestamp(r["poczatek"]):pd.Timestamp(r["koniec"])] = r["orientacja"]
    return s


# ---------------------------------------------------------------- 3. wykres 2003–2004
def wykres_2003_2004(df: pd.DataFrame, okresy: pd.DataFrame) -> None:
    start, koniec = pd.Timestamp("2003-01-01"), pd.Timestamp("2004-12-31")
    d = df.loc[start:koniec]
    fig, ax = plt.subplots(figsize=(12, 4.8), dpi=150)
    for kol in ("MeasuredPower", "GlobalPower"):
        ax.plot(d.index, d[kol], color=KOLORY[kol], lw=1.0, label=kol)
    ax.set_yscale("log")
    # Granice okresów: linia w połowie między końcem jednego a początkiem następnego okresu
    for i in okresy.index[1:]:
        k = pd.Timestamp(okresy.loc[i - 1, "koniec"])
        p = pd.Timestamp(okresy.loc[i, "poczatek"])
        if not (start <= p <= koniec):
            continue
        pewna = bool(okresy.loc[i, "poczatek_pewny"])
        x = k + (p - k) / 2
        ax.axvline(x, color=SZARY_LINIE, lw=0.9, ls="-" if pewna else "--", zorder=0)
    # Podpis orientacji nad każdym okresem
    for _, r in okresy.iterrows():
        p, k = pd.Timestamp(r["poczatek"]), pd.Timestamp(r["koniec"])
        if k < start or p > koniec:
            continue
        srodek = max(p, start) + (min(k, koniec) - max(p, start)) / 2
        ax.text(srodek, 1.0, "N" if r["orientacja"] == "północna" else "S",
                transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=9, color=TEKST)
    ax.set_ylabel("średnia dobowa moc [W]")
    ax.set_title("Moc chłodzenia NO a orientacja TIMED, 2003–2004\n"
                 "linie pionowe: zmiana orientacji (przerywana: zmiana w luce danych); "
                 "N/S: mierzony pas 55–90° półkuli N/S",
                 fontsize=10, pad=18)
    ax.xaxis.set_major_locator(mdates.MonthLocator(bymonth=(1, 4, 7, 10)))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
    styl(ax)
    ax.legend(frameon=False, loc="lower left")
    fig.tight_layout()
    fig.savefig(FOLDER_WYNIKI / "etap1_yaw.png")
    plt.close(fig)


# ---------------------------------------------------------------- 4. faza yaw w mocy
def anomalia(seria: pd.Series) -> pd.Series:
    """ln(moc) − ln(średnia krocząca OKNO_TLA dni): usuwa cykl słoneczny i porę roku w skali > 4 mies."""
    tlo = seria.rolling(OKNO_TLA, center=True, min_periods=OKNO_TLA // 2).mean()
    return np.log(seria / tlo)


def r2_fazy(a: pd.Series, okres_id: pd.Series, orient: pd.Series, dzien: pd.Series) -> float:
    """Ułamek wariancji anomalii wyjaśniony średnimi w grupach (orientacja × 5-dniowy przedział fazy)."""
    m = a.notna() & dzien.notna()
    grupa = orient[m].astype(str) + "_" + (dzien[m] // 5).astype(int).astype(str)
    x = a[m]
    sr = x.groupby(grupa).transform("mean")
    return 1 - ((x - sr) ** 2).sum() / ((x - x.mean()) ** 2).sum()


def faza_w_mocy(df: pd.DataFrame, okresy: pd.DataFrame) -> None:
    print("\n=== 4. Czy wahania mocy układają się w fazie z okresami yaw? ===")
    serie = {"MeasuredPower": df["MeasuredPower"],
             "GlobalPower": df["GlobalPower"],
             "Pas 0–55°": df["Pow_NH0-55"] + df["Pow_SH0-55"]}
    okres_id = pd.Series(np.nan, index=df.index)
    orient = pd.Series(np.nan, index=df.index, dtype=object)
    dzien = pd.Series(np.nan, index=df.index)
    for i, r in okresy.iterrows():
        z = pd.date_range(r["poczatek"], r["koniec"], freq="D")
        okres_id[z], orient[z], dzien[z] = i, r["orientacja"], np.arange(len(z))

    # (a) Periodogram anomalii GlobalPower i średniej 27-dniowej
    a = anomalia(df["GlobalPower"]).dropna()
    t = (a.index - a.index[0]).days.values.astype(float)
    okresy_test = np.linspace(20, 120, 2001)
    moc_ls = lombscargle(t, a.values - a.values.mean(), 2 * np.pi / okresy_test, normalize=True)
    print("(a) Periodogram Lomba–Scargle'a anomalii ln(GlobalPower) (dzienne), 20–120 dni — 5 najwyższych pików:")
    piki = [i for i in range(1, len(moc_ls) - 1) if moc_ls[i] > moc_ls[i - 1] and moc_ls[i] > moc_ls[i + 1]]
    for i in sorted(piki, key=lambda i: -moc_ls[i])[:5]:
        print(f"    okres {okresy_test[i]:6.1f} dni, moc znormalizowana {moc_ls[i]:.3f}")
    srednia_okresu = (pd.to_datetime(okresy["poczatek"]).diff().dt.days.iloc[1:]).mean()
    print(f"    dla porównania: średni odstęp między początkami okresów yaw = {srednia_okresu:.1f} dni")

    # (b) R² fazy yaw vs test z losowym przesunięciem fazy w każdym okresie
    rng = np.random.default_rng(ZIARNO)
    print(f"(b) Część wariancji anomalii wyjaśniona fazą yaw (orientacja × 5-dniowy przedział dnia okresu);\n"
          f"    test: w każdym okresie fazę przesuwam cyklicznie o losową liczbę dni ({N_LOSOWAN} losowań)")
    dlug = okresy["dlugosc_dni"]
    wyniki = {}
    for nazwa, s in serie.items():
        for wariant, x in (("dzienna", anomalia(s)),
                           ("średnia 27 d", np.log(s.rolling(27, center=True, min_periods=13).mean()
                                                   / s.rolling(OKNO_TLA, center=True, min_periods=OKNO_TLA // 2).mean()))):
            r2 = r2_fazy(x, okres_id, orient, dzien)
            null = []
            for _ in range(N_LOSOWAN):
                przes = rng.integers(0, dlug.values)
                d2 = (dzien + okres_id.map(dict(zip(okresy.index, przes)))) % okres_id.map(dlug)
                null.append(r2_fazy(x, okres_id, orient, d2))
            null = np.array(null)
            p = (1 + (null >= r2).sum()) / (1 + N_LOSOWAN)
            wyniki[(nazwa, wariant)] = r2
            print(f"    {nazwa:>13} [{wariant:>12}]: R² = {r2:.3f}; losowo: mediana {np.median(null):.3f}, "
                  f"95. perc. {np.percentile(null, 95):.3f}; p = {p:.4f}")

    # (c) Kompozyt względem zmiany orientacji
    print(f"(c) Kompozyt anomalii (dzienne, okno ±{OKNO_KOMPOZYTU} dni) wokół pewnych zmian orientacji:")
    pewne = [i for i in okresy.index[1:] if okresy.loc[i, "poczatek_pewny"]]
    fig, osie = plt.subplots(1, 2, figsize=(12, 4.2), dpi=150, sharey=True)
    for ax, (typ, nowa) in zip(osie, (("N → S", "południowa"), ("S → N", "północna"))):
        idx = [i for i in pewne if okresy.loc[i, "orientacja"] == nowa]
        for nazwa, s in serie.items():
            an = anomalia(s)
            wiersze = []
            for i in idx:
                t0 = pd.Timestamp(okresy.loc[i, "poczatek"])
                z = pd.date_range(t0 - pd.Timedelta(days=OKNO_KOMPOZYTU), t0 + pd.Timedelta(days=OKNO_KOMPOZYTU))
                wiersze.append(an.reindex(z).values)
            w = np.array(wiersze)
            sr = np.nanmean(w, axis=0)
            se = np.nanstd(w, axis=0) / np.sqrt(np.sum(~np.isnan(w), axis=0))
            x = np.arange(-OKNO_KOMPOZYTU, OKNO_KOMPOZYTU + 1)
            skok = np.nanmean(sr[OKNO_KOMPOZYTU:OKNO_KOMPOZYTU + 5]) - np.nanmean(sr[OKNO_KOMPOZYTU - 6:OKNO_KOMPOZYTU - 1])
            print(f"    {typ}, {nazwa:>13}: n = {len(idx)}, rozpiętość kompozytu {np.nanmax(sr) - np.nanmin(sr):.3f} "
                  f"(ln), skok dni 0..4 vs −6..−2: {skok:+.3f} (ln) ≈ {100 * (np.exp(skok) - 1):+.1f}%; "
                  f"typowy błąd średniej {np.nanmedian(se):.3f}")
            ax.plot(x, sr, color=KOLORY[nazwa], lw=2, label=nazwa)
            ax.fill_between(x, sr - 2 * se, sr + 2 * se, color=KOLORY[nazwa], alpha=0.15, lw=0)
        ax.axvline(-0.5, color=SZARY_LINIE, lw=0.9)
        ax.axhline(0, color="#BBBBBB", lw=0.6)
        ax.set_title(f"zmiana {typ} (n = {len(idx)})", fontsize=10)
        ax.set_xlabel("dzień względem pierwszego dnia nowego okresu")
        styl(ax)
    osie[0].set_ylabel(f"ln(moc / średnia {OKNO_TLA}-dniowa)")
    osie[0].legend(frameon=False, loc="lower left")
    fig.suptitle("Średnia anomalia mocy NO wokół zmian orientacji TIMED (pas: średnia ± 2 błędy standardowe)",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(FOLDER_WYNIKI / "etap1_yaw_faza.png")
    plt.close(fig)


# ---------------------------------------------------------------- liczby do D002
def liczby_d002(df: pd.DataFrame, okresy: pd.DataFrame) -> None:
    print("\n=== Liczby do D002 ===")
    kl = klasyfikuj_dni(df)["klasa"]
    interp = pd.Series(np.nan, index=df.index)
    interp[kl == "N"] = df["Pow_SH55-90"][kl == "N"]   # przy orientacji N interpolowany jest pas S
    interp[kl == "S"] = df["PowNH_55-90"][kl == "S"]
    udzial = (interp / df["GlobalPower"]).dropna()
    print(f"Udział pasa interpolowanego w GlobalPower: mediana {100 * udzial.median():.1f}%, "
          f"5–95 perc. {100 * udzial.quantile(.05):.1f}–{100 * udzial.quantile(.95):.1f}%, "
          f"max {100 * udzial.max():.1f}% ({udzial.idxmax().date()})")
    for o, kod in (("północna (interpolowany pas S)", "N"), ("południowa (interpolowany pas N)", "S")):
        u = udzial[kl.reindex(udzial.index) == kod]
        print(f"   orientacja {o}: mediana {100 * u.median():.1f}%")
    pas = df["Pow_NH0-55"] + df["Pow_SH0-55"]
    print(f"Udział pasa 0–55° (zawsze mierzonego) w GlobalPower: mediana {100 * (pas / df['GlobalPower']).median():.1f}%")
    c = np.log(df[["MeasuredPower", "GlobalPower"]]).dropna()
    c["Pas 0–55°"] = np.log(pas)
    print("Korelacja dziennych ln(mocy) 2002–2026:")
    print(c.corr().round(4).to_string())


def main() -> None:
    FOLDER_WYNIKI.mkdir(exist_ok=True)
    df = wczytaj_moc_no()
    okresy = wyznacz_okresy(klasyfikuj_dni(df)["klasa"])
    okresy.to_csv(PLIK_OKRESY, index=False)
    dlugosci(okresy)
    skoki_stosunku(df, okresy)
    wykres_2003_2004(df, okresy)
    faza_w_mocy(df, okresy)
    liczby_d002(df, okresy)
    print("\nZapisano: data/yaw_okresy.csv, results/etap1_yaw.png, results/etap1_yaw_dlugosci.png, "
          "results/etap1_yaw_faza.png")


if __name__ == "__main__":
    main()
