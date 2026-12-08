"""
etap3_anomalia.py — anomalia mocy chłodzenia NO przed burzą (A_NO), pilotaż 2002–2005.

Dla każdej burzy z katalogu z łączeniem 24 h (D004, results/katalog_burz_2002_2005_laczenie24h.csv):
1. Bierzemy tylko burze, których dni −30…−1 leżą w jednym okresie orientacji TIMED
   (kolumna okno30_jeden_okres z katalogu).
2. Na dniach −30…−4 dopasowujemy MNK:
       log P(d) = b0 + Σ_{k=0,1,2} [ a_k · F10.7(d−k) + c_k · Ap(d−k) ]
   (F10.7 i Ap z dnia d oraz z 1 i 2 dni wcześniej; 7 parametrów, do 27 dni).
3. A_NO = średnia reszt (obserwacja − model) z dni −3…−1, w jednostkach ln(P).
   A_NO = 0,1 znaczy, że P jest ok. 10,5% wyżej niż przewiduje model.
4. To samo dla GlobalPower (test odporności: GlobalPower zawiera interpolowany pas 55–90°).

Dane dzienne z OMNI: F10.7 = średnia z godzin (wartość dzienna jest powtórzona w każdej godzinie),
Ap = średnia dobowa z godzinowego ap (ap jest stały w 3-godzinnych przedziałach, więc to jest Ap).
Progi kompletności (mój wybór, do zapisania w decyzjach): dopasowanie wymaga ≥ MIN_DNI_DOPASOWANIA
dni z kompletnymi danymi, A_NO wymaga ≥ MIN_DNI_ANOMALII z dni −3…−1. Inaczej A_NO = NaN.

Użycie:  python src/etap3_anomalia.py
Wyniki:  results/anomalia_no_2002_2005.csv, results/etap3_anomalia_no.png
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from omni import wczytaj_omni  # noqa: E402
from saber import wczytaj_moc_no  # noqa: E402

PLIK_KATALOG = Path("results/katalog_burz_2002_2005_laczenie24h.csv")
PLIK_WYNIK = Path("results/anomalia_no_2002_2005.csv")
PLIK_WYKRES = Path("results/etap3_anomalia_no.png")
OPOZNIENIA = (0, 1, 2)
DNI_DOPASOWANIA = (-30, -4)
DNI_ANOMALII = (-3, -1)
MIN_DNI_DOPASOWANIA = 20
MIN_DNI_ANOMALII = 2
MOCE = ("MeasuredPower", "GlobalPower")
SKROT = {"MeasuredPower": "meas", "GlobalPower": "glob"}


def dane_dzienne() -> pd.DataFrame:
    omni = wczytaj_omni()
    dz = omni[["F107", "ap"]].resample("D").mean().rename(columns={"ap": "Ap"})
    pred = {}
    for k in OPOZNIENIA:
        pred[f"F107_m{k}"] = dz["F107"].shift(k)
        pred[f"Ap_m{k}"] = dz["Ap"].shift(k)
    pred = pd.DataFrame(pred)
    moc = wczytaj_moc_no()[list(MOCE)]
    return pred.join(np.log(moc), how="left")


def dopasuj(dane: pd.DataFrame, t0: pd.Timestamp, moc: str) -> dict:
    kol_x = [c for c in dane.columns if c not in MOCE]
    dzien0 = t0.normalize()
    zakres = lambda a, b: dane.loc[dzien0 + pd.Timedelta(days=a): dzien0 + pd.Timedelta(days=b)]
    fit = zakres(*DNI_DOPASOWANIA)[kol_x + [moc]].dropna()
    an = zakres(*DNI_ANOMALII)[kol_x + [moc]].dropna()
    wynik = {"n_dopasowanie": len(fit), "n_anomalia": len(an),
             "A_NO": np.nan, "sd_reszt": np.nan, "R2": np.nan}
    if len(fit) < MIN_DNI_DOPASOWANIA or len(an) < MIN_DNI_ANOMALII:
        return wynik
    X = np.column_stack([np.ones(len(fit)), fit[kol_x].to_numpy()])
    y = fit[moc].to_numpy()
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    reszty = y - X @ beta
    sd = np.sqrt(reszty @ reszty / (len(y) - X.shape[1]))
    Xa = np.column_stack([np.ones(len(an)), an[kol_x].to_numpy()])
    wynik.update(A_NO=float(np.mean(an[moc].to_numpy() - Xa @ beta)), sd_reszt=float(sd),
                 R2=float(1 - (reszty @ reszty) / np.sum((y - y.mean()) ** 2)))
    return wynik


def wykres(wyn: pd.DataFrame) -> None:
    niebieski, pomaranczowy, tekst2 = "#257de0", "#f47230", "#666666"
    ok = wyn.dropna(subset=["A_NO_meas", "A_NO_glob"])
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True)

    m = 0.05 * np.ceil(np.nanmax(np.abs(ok["A_NO_meas"])) / 0.05)
    biny = np.arange(-m, m + 1e-9, 0.05)
    iz, nie = ok["izolowana"], ~ok["izolowana"]
    a1.hist([ok.loc[iz, "A_NO_meas"], ok.loc[nie, "A_NO_meas"]], bins=biny, stacked=True,
            color=[niebieski, pomaranczowy], edgecolor="white", linewidth=1,
            label=[f"izolowane (n={iz.sum()})", f"po poprzedniej < 3 dni (n={nie.sum()})"])
    a1.axvline(0, color=tekst2, linewidth=0.8)
    a1.set_xlabel("A_NO (MeasuredPower) [ln P: obserwacja − model]")
    a1.set_ylabel("liczba burz")
    a1.set_title("Rozkład anomalii NO z dni −3…−1", loc="left", fontsize=11)
    a1.legend(frameon=False, fontsize=9)

    lim = 1.05 * np.nanmax(np.abs(ok[["A_NO_meas", "A_NO_glob"]].to_numpy()))
    a2.plot([-lim, lim], [-lim, lim], color=tekst2, linewidth=0.8, linestyle="--")
    a2.text(-lim * 0.92, -lim * 0.72, "1 : 1", color=tekst2, ha="left", fontsize=9)
    for maska, kolor in ((ok["izolowana"], niebieski), (~ok["izolowana"], pomaranczowy)):
        a2.scatter(ok.loc[maska, "A_NO_meas"], ok.loc[maska, "A_NO_glob"], s=28, color=kolor,
                   edgecolor="white", linewidth=1)
    r = ok["A_NO_meas"].corr(ok["A_NO_glob"])
    a2.set_xlim(-lim, lim); a2.set_ylim(-lim, lim); a2.set_aspect("equal")
    a2.set_xlabel("A_NO (MeasuredPower)")
    a2.set_ylabel("A_NO (GlobalPower)")
    a2.set_title(f"MeasuredPower a GlobalPower (r = {r:.2f}, n = {len(ok)})", loc="left", fontsize=11)
    for a in (a1, a2):
        a.spines[["top", "right"]].set_visible(False)
        a.grid(alpha=0.25, linewidth=0.6)
    fig.suptitle("Etap 3: anomalia mocy chłodzenia NO przed burzą, 2002–2005 "
                 "(katalog z łączeniem 24 h, okno −30…−1 w jednym okresie yaw)", fontsize=10, x=0.01, ha="left")
    fig.savefig(PLIK_WYKRES, dpi=150)


def main():
    kat = pd.read_csv(PLIK_KATALOG, parse_dates=["t0", "koniec", "czas_dst_min"])
    dane = dane_dzienne()
    wiersze = []
    for _, b in kat.iterrows():
        w = {k: b[k] for k in ("id", "t0", "koniec", "trwanie_h", "dst_min", "izolowana",
                               "orientacja_dzien_m1", "dni_od_poczatku_okresu", "okno30_jeden_okres")}
        for moc in MOCE:
            s = SKROT[moc]
            if b["okno30_jeden_okres"]:
                r = dopasuj(dane, b["t0"], moc)
            else:
                r = {"n_dopasowanie": np.nan, "n_anomalia": np.nan,
                     "A_NO": np.nan, "sd_reszt": np.nan, "R2": np.nan}
            w.update({f"{k}_{s}": v for k, v in r.items()})
        wiersze.append(w)
    wyn = pd.DataFrame(wiersze)
    wyn.to_csv(PLIK_WYNIK, index=False, float_format="%.5g")
    wykres(wyn)

    print(f"Burz w katalogu (łączenie 24 h): {len(kat)}")
    print(f"Okno −30…−1 w jednym okresie yaw: {kat['okno30_jeden_okres'].sum()}")
    for moc in MOCE:
        s = SKROT[moc]
        a = wyn[f"A_NO_{s}"].dropna()
        el = wyn[wyn["okno30_jeden_okres"]]
        za_malo = el[f"A_NO_{s}"].isna().sum()
        print(f"\n{moc}: A_NO policzone dla {len(a)} burz (odrzucone za mało danych: {za_malo})")
        print(f"  średnia {a.mean():+.3f}, mediana {a.median():+.3f}, SD {a.std():.3f}, "
              f"min {a.min():+.3f}, max {a.max():+.3f}")
        print(f"  mediana R² dopasowania {wyn[f'R2_{s}'].median():.2f}, "
              f"mediana SD reszt {wyn[f'sd_reszt_{s}'].median():.3f}, "
              f"mediana dni dopasowania {wyn[f'n_dopasowanie_{s}'].median():.0f}")
    ok = wyn.dropna(subset=["A_NO_meas", "A_NO_glob"])
    print(f"\nKorelacja A_NO Measured–Global: r = {ok['A_NO_meas'].corr(ok['A_NO_glob']):.3f} (n={len(ok)})")
    print(f"Izolowanych z A_NO (Measured): {wyn.loc[wyn['izolowana'], 'A_NO_meas'].notna().sum()}")
    print(f"Zapisano {PLIK_WYNIK} i {PLIK_WYKRES}")


if __name__ == "__main__":
    main()
