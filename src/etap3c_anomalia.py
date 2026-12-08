"""
etap3c_anomalia.py — stabilizacja A_NO (D008), MeasuredPower.

Model ln P(d), dopasowany na WSZYSTKICH dniach 2002–2024 poza oknami [t₀−3, t₀+5] burz z katalogu
2002–2024 (łączenie 24 h), bez progu Ap:
    wariant 'lnAp':   ln(Ap+1) z dni d, d−1, d−2
    wariant 'splAp':  B-spline Ap (stopień 3) osobno dla dni d, d−1, d−2  (wariant kontrolny)
    w obu:            EWS = Σ_{j=1..7} Ap(d−j)·exp(−j/τ), τ = 2 dni
                      F10.7(d), F10.7_81 wstecz (średnia z dni d−80…d),
                      sin/cos pory roku, spline fazy orientacji osobno dla N i S (jak w 3b).
A_NO poza próbą: dla burzy z t₀ w roku Y używamy modelu dopasowanego bez dni roku Y;
A_NO = średnia reszt z dni −3…−1 (min. 2 dni).

Placebo dobrane pod Ap: dla każdej burzy 10 udawanych dni t₀ spoza okien burz (dni −3…0 też
poza oknami) o najbliższym wektorze [ln(Ap+1) z dni −3, −2, −1] (odległość euklidesowa).
Dzień może być placebo dla kilku burz. A_NO placebo liczone tak samo: model bez roku placebo.

Kontrole (tylko zapis, nic nie jest poprawiane po ich obejrzeniu):
  korelacja A_NO między wariantami, placebo a burze, A_NO a faza orientacji, A_NO a Ap przed burzą.

Użycie:  python src/etap3c_anomalia.py
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402,F401
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.interpolate import BSpline  # noqa: E402
from scipy.stats import spearmanr, ttest_1samp, wilcoxon  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from etap3b_anomalia import (baza_spline, dni_wykluczone,  # noqa: E402
                             faza_orientacji)
from omni import wczytaj_omni  # noqa: E402
from saber import wczytaj_moc_no  # noqa: E402

LATA = range(2002, 2025)
PLIK_KATALOG_PILOT = Path("results/katalog_burz_2002_2005_laczenie24h.csv")
PLIK_KATALOG_PELNY = Path("results/katalog_burz_2002_2024_laczenie24h.csv")
PLIK_WYNIK = Path("results/anomalia_no_v3_2002_2005.csv")
PLIK_PLACEBO = Path("results/placebo_no_v3.csv")
PLIK_KONTROLE = Path("results/etap3c_kontrole.txt")
PLIK_WYKRES = Path("results/etap3c_anomalia_no.png")

MOC = "MeasuredPower"
OPOZNIENIA = (0, 1, 2)
TAU_EWS = 2.0
DNI_EWS = range(1, 8)
OKNO_F107 = 81
WEZLY_AP = np.array([3, 5, 7, 9, 12, 15, 22, 32, 48, 80])   # węzły wewn. spline'u Ap (mój wybór)
ZAKRES_AP = (0.0, 401.0)
DNI_ANOMALII = (-3, -1)
MIN_DNI_ANOMALII = 2
N_PLACEBO_NA_BURZE = 10
WARIANTY = ("lnAp", "splAp")


def dane_dzienne() -> pd.DataFrame:
    omni = wczytaj_omni(LATA)
    dz = omni[["F107", "ap"]].resample("D").mean().rename(columns={"ap": "Ap"})
    df = pd.DataFrame(index=dz.index)
    for k in OPOZNIENIA:
        df[f"Ap_m{k}"] = dz["Ap"].shift(k)
        df[f"lnAp_m{k}"] = np.log(dz["Ap"].shift(k) + 1)
    df["EWS"] = sum(dz["Ap"].shift(j) * np.exp(-j / TAU_EWS) for j in DNI_EWS)
    df["F107"] = dz["F107"]
    df["F107_81w"] = dz["F107"].rolling(OKNO_F107, min_periods=OKNO_F107 // 2).mean()
    doy = df.index.dayofyear
    df["sin_rok"] = np.sin(2 * np.pi * doy / 365.25)
    df["cos_rok"] = np.cos(2 * np.pi * doy / 365.25)
    df[MOC] = np.log(wczytaj_moc_no()[MOC])
    return df.join(faza_orientacji(df.index))


def baza_ap(ap: np.ndarray) -> np.ndarray:
    k = 3
    t = np.r_[[ZAKRES_AP[0]] * (k + 1), WEZLY_AP, [ZAKRES_AP[1]] * (k + 1)]
    B = BSpline.design_matrix(np.clip(ap, ZAKRES_AP[0], ZAKRES_AP[1] - 1e-6), t, k).toarray()
    return B[:, 1:]   # bez pierwszej funkcji: baza sumuje się do 1, wyraz wolny jest w spline'ach fazy


def macierz(df: pd.DataFrame, wariant: str) -> np.ndarray:
    czesci = []
    if wariant == "lnAp":
        czesci.append(df[[f"lnAp_m{k}" for k in OPOZNIENIA]].to_numpy(float))
    else:
        czesci += [baza_ap(df[f"Ap_m{k}"].to_numpy(float)) for k in OPOZNIENIA]
    czesci.append(df[["EWS", "F107", "F107_81w", "sin_rok", "cos_rok"]].to_numpy(float))
    B = baza_spline(df["faza"].to_numpy())
    jestN = (df["orientacja"] == "N").to_numpy()[:, None]
    czesci += [B * jestN, B * ~jestN]
    return np.hstack(czesci)


def kompletne(df: pd.DataFrame) -> pd.Series:
    kol = [f"Ap_m{k}" for k in OPOZNIENIA] + ["EWS", "F107", "F107_81w", MOC, "faza"]
    return df[kol].notna().all(axis=1) & df["orientacja"].notna()


def reszty_bez_roku(df, poza_oknami, wariant, rok) -> tuple[pd.Series, dict]:
    ok = kompletne(df)
    fit = ok & poza_oknami & (df.index.year != rok)
    X = macierz(df[fit], wariant)
    y = df.loc[fit, MOC].to_numpy()
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ beta
    reszty = pd.Series(np.nan, index=df.index)
    reszty[ok] = df.loc[ok, MOC].to_numpy() - macierz(df[ok], wariant) @ beta
    return reszty, {"n": len(y), "R2": 1 - r @ r / np.sum((y - y.mean()) ** 2),
                    "sd": float(np.sqrt(r @ r / (len(y) - np.linalg.matrix_rank(X))))}


def a_no(reszty: pd.Series, d0: pd.Timestamp) -> float:
    r = reszty.loc[d0 + pd.Timedelta(days=DNI_ANOMALII[0]): d0 + pd.Timedelta(days=DNI_ANOMALII[1])].dropna()
    return r.mean() if len(r) >= MIN_DNI_ANOMALII else np.nan


def wektor_ap(df, d0) -> np.ndarray:
    return np.array([df["lnAp_m0"].get(d0 - pd.Timedelta(days=j), np.nan) for j in (3, 2, 1)])


def korelacje(x, y) -> str:
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    rho, p = spearmanr(x[m], y[m])
    return f"Pearson r = {np.corrcoef(x[m], y[m])[0, 1]:+.3f}, Spearman ρ = {rho:+.3f} (p = {p:.3g}), n = {m.sum()}"


def main():
    df = dane_dzienne()
    kat_pelny = pd.read_csv(PLIK_KATALOG_PELNY, parse_dates=["t0"])
    kat = pd.read_csv(PLIK_KATALOG_PILOT, parse_dates=["t0"])
    w_oknie = dni_wykluczone(df, kat_pelny)
    poza_oknami = ~w_oknie
    dni_burz = pd.DatetimeIndex(kat["t0"].dt.normalize())

    # --- placebo dobrane pod Ap ---
    ok = kompletne(df)
    # kandydat d0: dni d0−3…d0 poza oknami burz, ≥ 2 z dni −3…−1 z kompletnymi danymi
    poza = poza_oknami.to_numpy()
    okk = ok.to_numpy()
    idx = df.index
    kand = []
    for i in range(3, len(idx)):
        if poza[i - 3:i + 1].all() and okk[i - 3:i].sum() >= MIN_DNI_ANOMALII and idx[i] >= pd.Timestamp("2002-02-01"):
            kand.append(i)
    kand_dni = idx[kand]
    V = np.vstack([wektor_ap(df, d) for d in kand_dni])
    dobor = []
    for b, d0 in zip(kat["id"], dni_burz):
        v = wektor_ap(df, d0)
        odl = np.sqrt(((V - v) ** 2).sum(axis=1))
        najbl = np.argsort(odl)[:N_PLACEBO_NA_BURZE]
        for rank, j in enumerate(najbl):
            dobor.append({"id_burzy": b, "dzien0": kand_dni[j], "odleglosc": odl[j],
                          "Ap_sr_burza": np.mean(np.exp(v) - 1),
                          "Ap_sr_placebo": np.mean(np.exp(V[j]) - 1)})
    plac = pd.DataFrame(dobor)

    # --- modele bez roku ---
    lata_potrzebne = sorted(set(dni_burz.year) | set(plac["dzien0"].dt.year))
    staty = {}
    wyn = kat[["id", "t0", "trwanie_h", "dst_min", "izolowana", "okno30_jeden_okres"]].copy()
    wyn["faza_dzien_m1"] = df["faza"].reindex(dni_burz - pd.Timedelta(days=1)).to_numpy()
    wyn["Ap_sr_m3m1"] = [df.loc[d - pd.Timedelta(days=3): d - pd.Timedelta(days=1), "Ap_m0"].mean() for d in dni_burz]
    wyn["Ap_max_m3m1"] = [df.loc[d - pd.Timedelta(days=3): d - pd.Timedelta(days=1), "Ap_m0"].max() for d in dni_burz]
    plac["faza_dzien_m1"] = df["faza"].reindex(pd.DatetimeIndex(plac["dzien0"]) - pd.Timedelta(days=1)).to_numpy()
    for war in WARIANTY:
        a_b = np.full(len(wyn), np.nan)
        a_p = np.full(len(plac), np.nan)
        for rok in lata_potrzebne:
            reszty, st = reszty_bez_roku(df, poza_oknami, war, rok)
            staty[(war, rok)] = st
            for i in np.flatnonzero(dni_burz.year == rok):
                a_b[i] = a_no(reszty, dni_burz[i])
            for i in np.flatnonzero(plac["dzien0"].dt.year.to_numpy() == rok):
                a_p[i] = a_no(reszty, plac["dzien0"].iloc[i])
        wyn[f"A_NO_{war}"] = a_b
        plac[f"A_NO_{war}"] = a_p
        # model na całym okresie — tylko do opisu dopasowania
        _, staty[(war, "wszystkie")] = reszty_bez_roku(df, poza_oknami, war, rok=-1)

    sr_plac = plac.groupby("id_burzy")[[f"A_NO_{w}" for w in WARIANTY]].mean()
    for war in WARIANTY:
        wyn[f"A_NO_{war}_placebo_sr"] = wyn["id"].map(sr_plac[f"A_NO_{war}"])
    wyn.to_csv(PLIK_WYNIK, index=False, float_format="%.5g")
    plac.to_csv(PLIK_PLACEBO, index=False, float_format="%.5g")

    L = ["ETAP 3c — stabilizacja A_NO (D008), MeasuredPower"]
    L.append(f"Dni poza oknami burz 2002–2024 z kompletnymi danymi: {int((ok & poza_oknami).sum())}")
    for war in WARIANTY:
        st = staty[(war, "wszystkie")]
        L.append(f"Model {war} (wszystkie lata): n = {st['n']}, R² = {st['R2']:.3f}, SD reszt = {st['sd']:.3f}")
    L.append("Modele bez roku burzy (2002–2005): " + "; ".join(
        f"{war} {r}: R² {staty[(war, r)]['R2']:.3f}" for war in WARIANTY for r in range(2002, 2006)))
    for war in WARIANTY:
        a = wyn[f"A_NO_{war}"]
        L.append(f"\n=== wariant {war} ===")
        L.append(f"Burze: A_NO dla {a.notna().sum()}/{len(a)}; średnia {a.mean():+.3f}, mediana {a.median():+.3f}, "
                 f"SD {a.std():.3f}, udział > 0: {(a.dropna() > 0).mean():.2f}")
        p = plac[f"A_NO_{war}"]
        L.append(f"Placebo (10 na burzę, dobór pod Ap): A_NO dla {p.notna().sum()}/{len(p)}; średnia {p.mean():+.3f}, "
                 f"mediana {p.median():+.3f}, SD {p.std():.3f}")
        roz = (wyn[f"A_NO_{war}"] - wyn[f"A_NO_{war}_placebo_sr"]).dropna()
        t = ttest_1samp(roz, 0)
        wx = wilcoxon(roz)
        L.append(f"Burza − średnia jej placebo: średnio {roz.mean():+.3f} (SE {roz.std() / np.sqrt(len(roz)):.3f}), "
                 f"mediana {roz.median():+.3f}, n = {len(roz)}; t-test p = {t.pvalue:.3g}, Wilcoxon p = {wx.pvalue:.3g}")
        L.append(f"Faza orientacji (dzień −1): burze   {korelacje(wyn['faza_dzien_m1'], a)}")
        L.append(f"                            placebo {korelacje(plac['faza_dzien_m1'], p)}")
        L.append(f"Ap przed burzą (średnie −3…−1): burze   {korelacje(wyn['Ap_sr_m3m1'], a)}")
        L.append(f"                                placebo {korelacje(plac['Ap_sr_placebo'], p)}")
        for etyk, m in (("max Ap −3…−1 < 15", wyn["Ap_max_m3m1"] < 15), ("max Ap −3…−1 ≥ 15", wyn["Ap_max_m3m1"] >= 15)):
            L.append(f"  {etyk}: n = {int(a[m].notna().sum())}, średnia A_NO {a[m].mean():+.3f}, mediana {a[m].median():+.3f}")
    L.append(f"\nKorelacja A_NO lnAp a splAp (burze): {korelacje(wyn['A_NO_lnAp'], wyn['A_NO_splAp'])}")
    L.append(f"Korelacja A_NO lnAp a splAp (placebo): {korelacje(plac['A_NO_lnAp'], plac['A_NO_splAp'])}")
    L.append("\nJakość doboru placebo (średnie Ap z dni −3…−1):")
    g = plac.groupby("id_burzy").agg(b=("Ap_sr_burza", "first"), p=("Ap_sr_placebo", "mean"), d=("odleglosc", "max"))
    L.append(f"  średnie Ap: burze {g['b'].mean():.1f}, placebo {g['p'].mean():.1f}; "
             f"korelacja {g['b'].corr(g['p']):.3f}; mediana max odległości {g['d'].median():.3f} (ln Ap)")
    duze = g[g["b"] >= 25]
    L.append(f"  burze ze średnim Ap ≥ 25 (n = {len(duze)}): Ap burz {duze['b'].mean():.1f}, placebo {duze['p'].mean():.1f}")
    L.append(f"  liczba różnych dni placebo: {plac['dzien0'].nunique()} na {len(plac)} przydziałów")
    # Obserwacja dodatkowa (dopisana PO obejrzeniu kontroli; metody nie zmienia):
    # zakres Ap w próbie dopasowania a Ap przed burzami — gdzie model ekstrapoluje.
    ap_fit = df.loc[ok & poza_oknami, "Ap_m0"]
    ap_m1m5 = np.array([df.loc[d - pd.Timedelta(days=5): d - pd.Timedelta(days=1), "Ap_m0"].max() for d in dni_burz])
    L.append("\nObserwacja dodatkowa (po kontrolach, bez zmiany metody): zakres Ap")
    L.append(f"  Ap w próbie dopasowania: max {ap_fit.max():.1f}, dni z Ap ≥ 40: {int((ap_fit >= 40).sum())}")
    L.append(f"  burze z max Ap w dniach −5…−1 > max próby: {int((ap_m1m5 > ap_fit.max()).sum())} z {len(dni_burz)}")
    duze = np.abs(wyn["A_NO_splAp"].to_numpy()) > 1
    L.append(f"  burze z |A_NO splAp| > 1: {int(duze.sum())}; wszystkie mają max Ap w dniach −5…−1 > "
             f"{np.nanmin(ap_m1m5[duze]):.1f}")
    m = ~duze & wyn["A_NO_lnAp"].notna().to_numpy() & wyn["A_NO_splAp"].notna().to_numpy()
    L.append(f"  korelacja wariantów bez tych burz: {korelacje(wyn.loc[m, 'A_NO_lnAp'], wyn.loc[m, 'A_NO_splAp'])}")
    tekst = "\n".join(L)
    PLIK_KONTROLE.write_text(tekst + "\n", encoding="utf-8")
    print(tekst)
    wykres(wyn, plac)
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_PLACEBO}, {PLIK_KONTROLE}, {PLIK_WYKRES}")


def wykres(wyn, plac):
    nieb, szary = "#257de0", "#666666"
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.5), constrained_layout=True)
    a1, a2, a3, a4 = ax.ravel()
    a = wyn["A_NO_lnAp"].dropna()
    p = plac["A_NO_lnAp"].dropna()
    m = 0.05 * np.ceil(np.nanmax(np.abs(np.r_[a, p])) / 0.05)
    biny = np.arange(-m, m + 1e-9, 0.05)
    a1.hist(p, bins=biny, density=True, color=szary, alpha=0.35, edgecolor="white", linewidth=1,
            label=f"placebo dobrane pod Ap (n={len(p)})")
    a1.hist(a, bins=biny, density=True, histtype="step", color=nieb, linewidth=2, label=f"burze (n={len(a)})")
    a1.axvline(0, color=szary, linewidth=0.8)
    a1.set_xlabel("A_NO (lnAp, poza próbą) [ln P]")
    a1.set_ylabel("gęstość prawdopodobieństwa")
    a1.set_title("Rozkład A_NO: burze i placebo", loc="left", fontsize=11)
    a1.legend(frameon=False, fontsize=9)

    a2.scatter(plac["Ap_sr_placebo"], plac["A_NO_lnAp"], s=10, color=szary, alpha=0.35, linewidths=0, label="placebo")
    a2.scatter(wyn["Ap_sr_m3m1"], wyn["A_NO_lnAp"], s=28, color=nieb, edgecolor="white", linewidth=1, label="burze")
    a2.set_xscale("log")
    a2.set_xticks([3, 5, 10, 20, 40, 60])
    a2.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
    a2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a2.axhline(0, color=szary, linewidth=0.8)
    a2.set_xlabel("średnie Ap z dni −3…−1 (skala log)")
    a2.set_ylabel("A_NO (lnAp)")
    a2.set_title("A_NO a Ap przed burzą", loc="left", fontsize=11)
    a2.legend(frameon=False, fontsize=9)

    a3.scatter(plac["faza_dzien_m1"], plac["A_NO_lnAp"], s=10, color=szary, alpha=0.35, linewidths=0, label="placebo")
    a3.scatter(wyn["faza_dzien_m1"], wyn["A_NO_lnAp"], s=28, color=nieb, edgecolor="white", linewidth=1, label="burze")
    a3.axhline(0, color=szary, linewidth=0.8)
    a3.set_xlabel("dzień w okresie orientacji (dzień −1)")
    a3.set_ylabel("A_NO (lnAp)")
    a3.set_title("A_NO a faza orientacji", loc="left", fontsize=11)
    a3.legend(frameon=False, fontsize=9)

    ok = wyn.dropna(subset=["A_NO_lnAp", "A_NO_splAp"])
    lim = 1.05 * np.abs(ok["A_NO_lnAp"]).max()
    poza_skala = (ok["A_NO_splAp"].abs() > lim).sum()
    a4.text(lim * 0.95, -lim * 0.9, f"{poza_skala} burz poza skalą\n(|A_NO spline| > {lim:.2f})",
            color=szary, fontsize=9, ha="right")
    ok = ok[ok["A_NO_splAp"].abs() <= lim]
    a4.plot([-lim, lim], [-lim, lim], color=szary, linewidth=0.8, linestyle="--")
    a4.text(-lim * 0.92, -lim * 0.72, "1 : 1", color=szary, fontsize=9)
    a4.scatter(ok["A_NO_lnAp"], ok["A_NO_splAp"], s=28, color=nieb, edgecolor="white", linewidth=1)
    a4.set_xlim(-lim, lim); a4.set_ylim(-lim, lim); a4.set_aspect("equal")
    a4.set_xlabel("A_NO, Ap jako ln(Ap+1)")
    a4.set_ylabel("A_NO, Ap jako spline")
    a4.set_title(f"Wariant kontrolny: r = {wyn['A_NO_lnAp'].corr(wyn['A_NO_splAp']):.2f} (wszystkie)\n"
                 f"r = {ok['A_NO_lnAp'].corr(ok['A_NO_splAp']):.2f} na wykresie (n = {len(ok)})",
                 loc="left", fontsize=11)
    for a_ in (a1, a2, a3, a4):
        a_.spines[["top", "right"]].set_visible(False)
        a_.grid(alpha=0.25, linewidth=0.6)
    fig.suptitle("Etap 3c: A_NO poza próbą (model bez roku burzy), MeasuredPower (D008)",
                 fontsize=11, x=0.01, ha="left")
    fig.savefig(PLIK_WYKRES, dpi=150)


if __name__ == "__main__":
    main()
