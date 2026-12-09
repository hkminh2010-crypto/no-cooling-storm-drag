"""
etap3d_anomalia.py — A_NO z modelu dopasowanego na WSZYSTKICH dniach 2002–2024 (D009), MeasuredPower.

Model ln P(d) jak w 3c (EWS Ap τ = 2 dni, F10.7, F10.7_81 wstecz, sin/cos pory roku,
spline fazy orientacji osobno dla N i S), ale bez wycinania okien burz. Dwa warianty Ap:
    'lnAp'  — ln(Ap+1) z dni d, d−1, d−2,
    'splAp' — naturalny (ograniczony) spline sześcienny Ap dla dni d, d−1, d−2:
              liniowy powyżej ostatniego węzła (i poniżej pierwszego); węzły jak w 3c.
Poza próbą: dla dnia z roku Y (burza: rok t₀; placebo: rok udawanego t₀) używamy modelu
dopasowanego bez dni roku Y. A_NO = średnia reszt z dni −3…−1 (min. 2 dni).

Placebo jak w 3c (10 na burzę, dni −3…0 poza oknami [t₀−3, t₀+5] burz 2002–2024, najbliższy
wektor ln(Ap+1) z dni −3, −2, −1), z jakością doboru podaną w przedziałach Ap.

Warunek GO (D009) — sprawdzany automatycznie, kryteria ustalone PRZED uruchomieniem:
  (1) korelacja Pearsona A_NO burz między wariantami r ≥ 0,7 (Spearman podawany obok),
  (2) placebo bliskie zera: |średnia A_NO placebo| ≤ 0,05 ln P w OBU wariantach
      (średnia z unikalnych dni placebo — poprawka raportu 2026-12-08, patrz decyzje.md)
      (próg 0,05 to mój wybór, ok. 5% mocy; przedział ufności podany obok).
Kontrola fazy: jeśli korelacja A_NO burz z fazą dnia −1 ma p < 0,05, liczony jest dodatkowo
wariant z interakcją spline fazy × F10.7_81 (wynik obok, bez wybierania).

Użycie:  python src/etap3d_anomalia.py
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import pearsonr, spearmanr, ttest_1samp, wilcoxon  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from etap3b_anomalia import baza_spline, dni_wykluczone  # noqa: E402
from etap3c_anomalia import (DNI_ANOMALII, MIN_DNI_ANOMALII, MOC, N_PLACEBO_NA_BURZE,  # noqa: E402
                             OPOZNIENIA, WEZLY_AP, dane_dzienne, kompletne, wektor_ap)

PLIK_KATALOG_PILOT = Path("results/katalog_burz_2002_2005_laczenie24h.csv")
PLIK_KATALOG_PELNY = Path("results/katalog_burz_2002_2024_laczenie24h.csv")
PLIK_WYNIK = Path("results/anomalia_no_v4_2002_2005.csv")
PLIK_PLACEBO = Path("results/placebo_no_v4.csv")
PLIK_KONTROLE = Path("results/etap3d_kontrole.txt")
PLIK_WYKRES = Path("results/etap3d_anomalia_no.png")

PROG_R_GO = 0.7
PROG_PLACEBO_GO = 0.05
PRZEDZIALY_AP = [0, 10, 15, 25, 40, 1000]
WARIANTY = ("lnAp", "splAp")


def rcs(x: np.ndarray, wezly: np.ndarray) -> np.ndarray:
    """Ograniczony spline sześcienny (Harrell): kolumny [x, h_1..h_{k−2}], liniowy poza skrajnymi węzłami."""
    t = np.asarray(wezly, float)
    k = len(t)
    p3 = lambda u: np.clip(u, 0, None) ** 3
    skala = (t[-1] - t[0]) ** 2
    kol = [x]
    for j in range(k - 2):
        h = (p3(x - t[j])
             - p3(x - t[-2]) * (t[-1] - t[j]) / (t[-1] - t[-2])
             + p3(x - t[-1]) * (t[-2] - t[j]) / (t[-1] - t[-2]))
        kol.append(h / skala)
    return np.column_stack(kol)


def macierz(df: pd.DataFrame, wariant: str, interakcja_fazy: bool = False) -> np.ndarray:
    cz = []
    if wariant == "lnAp":
        cz.append(df[[f"lnAp_m{k}" for k in OPOZNIENIA]].to_numpy(float))
    else:
        cz += [rcs(df[f"Ap_m{k}"].to_numpy(float), WEZLY_AP) for k in OPOZNIENIA]
    cz.append(df[["EWS", "F107", "F107_81w", "sin_rok", "cos_rok"]].to_numpy(float))
    B = baza_spline(df["faza"].to_numpy())
    jestN = (df["orientacja"] == "N").to_numpy()[:, None]
    cz += [B * jestN, B * ~jestN]
    if interakcja_fazy:
        f81 = (df["F107_81w"].to_numpy(float) - 120.0)[:, None] / 100.0   # centrowanie dla stabilności
        cz += [B * jestN * f81, B * ~jestN * f81]
    return np.hstack(cz)


def modele_bez_roku(df, wariant, lata, interakcja_fazy=False):
    """Zwraca {rok: (reszty dla WSZYSTKICH dni z modelu bez roku, statystyki dopasowania)}."""
    ok = kompletne(df)
    X_all = macierz(df[ok], wariant, interakcja_fazy)
    y_all = df.loc[ok, MOC].to_numpy()
    lata_ok = df.index[ok].year.to_numpy()
    ap_ok = df.loc[ok, [f"Ap_m{k}" for k in OPOZNIENIA]].max(axis=1).to_numpy()
    wynik = {}
    for rok in lata:
        m = lata_ok != rok
        beta, *_ = np.linalg.lstsq(X_all[m], y_all[m], rcond=None)
        r_fit = y_all[m] - X_all[m] @ beta
        reszty = pd.Series(np.nan, index=df.index)
        reszty[ok] = y_all - X_all @ beta
        wynik[rok] = (reszty, {"n": int(m.sum()), "R2": 1 - r_fit @ r_fit / np.sum((y_all[m] - y_all[m].mean()) ** 2),
                               "sd": float(r_fit.std(ddof=X_all.shape[1])), "ap_max": float(ap_ok[m].max())})
    return wynik


def a_no(reszty, d0):
    r = reszty.loc[d0 + pd.Timedelta(days=DNI_ANOMALII[0]): d0 + pd.Timedelta(days=DNI_ANOMALII[1])].dropna()
    return r.mean() if len(r) >= MIN_DNI_ANOMALII else np.nan


def korel(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(x) & np.isfinite(y)
    r, pr = pearsonr(x[m], y[m])
    rho, ps = spearmanr(x[m], y[m])
    return r, pr, rho, ps, int(m.sum())


def fmt_korel(x, y):
    r, pr, rho, ps, n = korel(x, y)
    return f"Pearson r = {r:+.3f} (p = {pr:.3g}), Spearman ρ = {rho:+.3f} (p = {ps:.3g}), n = {n}"


def main():
    df = dane_dzienne()
    kat_pelny = pd.read_csv(PLIK_KATALOG_PELNY, parse_dates=["t0"])
    kat = pd.read_csv(PLIK_KATALOG_PILOT, parse_dates=["t0"])
    poza_oknami = ~dni_wykluczone(df, kat_pelny)
    dni_burz = pd.DatetimeIndex(kat["t0"].dt.normalize())
    ok = kompletne(df)
    wszystkie_lata = sorted(set(df.index.year))

    # --- placebo dobrane pod Ap (jak w 3c) ---
    poza, okk, idx = poza_oknami.to_numpy(), ok.to_numpy(), df.index
    kand = [i for i in range(3, len(idx))
            if poza[i - 3:i + 1].all() and okk[i - 3:i].sum() >= MIN_DNI_ANOMALII and idx[i] >= pd.Timestamp("2002-02-01")]
    kand_dni = idx[kand]
    V = np.vstack([wektor_ap(df, d) for d in kand_dni])
    dobor = []
    for b, d0 in zip(kat["id"], dni_burz):
        v = wektor_ap(df, d0)
        odl = np.sqrt(((V - v) ** 2).sum(axis=1))
        for j in np.argsort(odl)[:N_PLACEBO_NA_BURZE]:
            dobor.append({"id_burzy": b, "dzien0": kand_dni[j], "odleglosc": odl[j],
                          "Ap_sr_burza": np.mean(np.exp(v) - 1), "Ap_sr_placebo": np.mean(np.exp(V[j]) - 1)})
    plac = pd.DataFrame(dobor)
    plac_dni = pd.DatetimeIndex(plac["dzien0"])

    wyn = kat[["id", "t0", "trwanie_h", "dst_min", "izolowana"]].copy()
    wyn["faza_dzien_m1"] = df["faza"].reindex(dni_burz - pd.Timedelta(days=1)).to_numpy()
    wyn["Ap_sr_m3m1"] = [df.loc[d - pd.Timedelta(days=3): d - pd.Timedelta(days=1), "Ap_m0"].mean() for d in dni_burz]
    wyn["Ap_max_m5m1"] = [df.loc[d - pd.Timedelta(days=5): d - pd.Timedelta(days=1), "Ap_m0"].max() for d in dni_burz]
    plac["faza_dzien_m1"] = df["faza"].reindex(plac_dni - pd.Timedelta(days=1)).to_numpy()

    # dni bez burz do porównania rozrzutu: wszyscy kandydaci placebo (okno −3…0 poza oknami burz)
    tlo = pd.DataFrame({"dzien0": kand_dni})

    def policz(wariant, interakcja=False):
        mod = modele_bez_roku(df, wariant, wszystkie_lata, interakcja)
        a_b = np.array([a_no(mod[d.year][0], d) for d in dni_burz])
        a_p = np.array([a_no(mod[d.year][0], d) for d in plac_dni])
        a_t = np.array([a_no(mod[d.year][0], d) for d in kand_dni])
        # reszty dzienne poza próbą (dzień z roku Y z modelu bez Y), tylko dni poza oknami burz
        r_dz = pd.concat([mod[y][0][mod[y][0].index.year == y] for y in wszystkie_lata])
        r_dz = r_dz[poza_oknami.reindex(r_dz.index).to_numpy()].dropna()
        return mod, a_b, a_p, a_t, r_dz

    wyniki = {}
    for war in WARIANTY:
        wyniki[war] = policz(war)
        wyn[f"A_NO_{war}"] = wyniki[war][1]
        plac[f"A_NO_{war}"] = wyniki[war][2]
        tlo[f"A_NO_{war}"] = wyniki[war][3]

    L = ["ETAP 3d — A_NO z modelu na wszystkich dniach 2002–2024 (D009), MeasuredPower",
         f"Dni z kompletnymi danymi: {int(ok.sum())}; modele bez roku: {len(wszystkie_lata)} na wariant"]
    ap_proby = df.loc[ok, "Ap_m0"]
    L.append(f"\nZakres Ap (dzienne) w próbie dopasowania (wszystkie lata): {ap_proby.min():.1f} … {ap_proby.max():.1f}; "
             f"dni z Ap ≥ 100: {int((ap_proby >= 100).sum())}, ≥ 200: {int((ap_proby >= 200).sum())}")
    mod0 = wyniki["lnAp"][0]
    max_bez_roku = np.array([mod0[d.year][1]["ap_max"] for d in dni_burz])
    powyzej = wyn["Ap_max_m5m1"].to_numpy() > max_bez_roku
    L.append(f"Burze z max Ap w dniach −5…−1 powyżej max Ap próby (modelu bez ich roku): {int(powyzej.sum())} z {len(wyn)}"
             + (f" (t₀: {', '.join(str(t.date()) for t in wyn.loc[powyzej, 't0'])})" if powyzej.any() else ""))
    L.append("Max Ap w próbie modelu bez roku: " + ", ".join(f"{r}: {mod0[r][1]['ap_max']:.0f}" for r in range(2002, 2006)))
    L.append(f"Ostatni węzeł spline'u Ap: {WEZLY_AP[-1]}; dni próby z Ap powyżej: {int((ap_proby > WEZLY_AP[-1]).sum())}")
    for war in WARIANTY:
        st = wyniki[war][0][2005][1]
        L.append(f"Model {war} bez 2005 (przykład): n = {st['n']}, R² = {st['R2']:.3f}, SD reszt = {st['sd']:.3f}")

    go, sr_placebo_u = {}, {}
    for war in WARIANTY:
        a, p, t, r_dz = wyn[f"A_NO_{war}"], plac[f"A_NO_{war}"], tlo[f"A_NO_{war}"], wyniki[war][4]
        L.append(f"\n=== wariant {war} ===")
        L.append(f"Burze: A_NO dla {a.notna().sum()}/{len(a)}; średnia {a.mean():+.3f}, mediana {a.median():+.3f}, "
                 f"SD {a.std():.3f}, udział > 0: {(a.dropna() > 0).mean():.2f}")
        # placebo: średnia, mediana, SD i przedział ufności z TEJ SAMEJ próby — unikalnych dni
        # (dzień może być przypisany kilku burzom; średnia z przydziałów podana tylko informacyjnie)
        pu = plac.drop_duplicates("dzien0")[f"A_NO_{war}"].dropna()
        se_u = pu.std() / np.sqrt(len(pu))
        L.append(f"Placebo (unikalne dni, n = {len(pu)}): średnia {pu.mean():+.3f}, "
                 f"95% CI [{pu.mean() - 1.96 * se_u:+.3f}, {pu.mean() + 1.96 * se_u:+.3f}], "
                 f"mediana {pu.median():+.3f}, SD {pu.std():.3f}")
        L.append(f"  informacyjnie, wszystkie przydziały ({p.notna().sum()}/{len(p)}, dni powtórzone): "
                 f"średnia {p.mean():+.3f}, mediana {p.median():+.3f}, SD {p.std():.3f}")
        roz = (wyn[f"A_NO_{war}"] - wyn["id"].map(plac.groupby("id_burzy")[f"A_NO_{war}"].mean())).dropna()
        L.append(f"Burza − średnia jej placebo: {roz.mean():+.3f} (SE {roz.std() / np.sqrt(len(roz)):.3f}), mediana {roz.median():+.3f}, "
                 f"n = {len(roz)}; t-test p = {ttest_1samp(roz, 0).pvalue:.3g}, Wilcoxon p = {wilcoxon(roz).pvalue:.3g}")
        L.append(f"Rozrzut: SD A_NO burz {a.std():.3f}; SD 3-dniowych średnich reszt w dniach bez burz {t.std():.3f} "
                 f"(n = {t.notna().sum()}); SD reszt dziennych poza próbą w dniach bez burz {r_dz.std():.3f} (n = {len(r_dz)}); "
                 f"stosunek SD burz / SD tła (3-dniowe) = {a.std() / t.std():.2f}")
        L.append(f"  średnia 3-dniowych reszt w tle: {t.mean():+.3f}")
        L.append(f"Faza orientacji (dzień −1): burze   {fmt_korel(wyn['faza_dzien_m1'], a)}")
        L.append(f"                            placebo {fmt_korel(plac['faza_dzien_m1'], p)}")
        L.append(f"Ap przed burzą (średnie −3…−1): burze   {fmt_korel(wyn['Ap_sr_m3m1'], a)}")
        L.append(f"                                placebo {fmt_korel(plac['Ap_sr_placebo'], p)}")
        go[war] = abs(pu.mean()) <= PROG_PLACEBO_GO
        sr_placebo_u[war] = pu.mean()

    r, pr, rho, ps, n = korel(wyn["A_NO_lnAp"], wyn["A_NO_splAp"])
    L.append(f"\nKorelacja A_NO burz lnAp a splAp: Pearson r = {r:.3f}, Spearman ρ = {rho:.3f}, n = {n}")
    L.append(f"Korelacja A_NO placebo lnAp a splAp: {fmt_korel(plac['A_NO_lnAp'], plac['A_NO_splAp'])}")

    # --- jakość doboru placebo w przedziałach Ap ---
    g = plac.groupby("id_burzy").agg(Ap_burza=("Ap_sr_burza", "first"), Ap_placebo=("Ap_sr_placebo", "mean"),
                                     odl_max=("odleglosc", "max"))
    g["przedzial"] = pd.cut(g["Ap_burza"], PRZEDZIALY_AP, right=False)
    L.append("\nJakość doboru placebo (średnie Ap z dni −3…−1) w przedziałach Ap burzy:")
    L.append("  przedział Ap | burz | Ap burz | Ap placebo | placebo/burza | mediana max odl. (ln)")
    for prz, s in g.groupby("przedzial", observed=True):
        L.append(f"  {str(prz):12s} | {len(s):4d} | {s['Ap_burza'].mean():7.1f} | {s['Ap_placebo'].mean():10.1f} | "
                 f"{s['Ap_placebo'].mean() / s['Ap_burza'].mean():13.2f} | {s['odl_max'].median():.3f}")
    duze = g[g["Ap_burza"] >= 25]
    zle = duze["Ap_placebo"].mean() / duze["Ap_burza"].mean() < 0.9
    L.append(f"  Ap ≥ 25: {'NIE DA SIĘ dobrać dobrze' if zle else 'dobór akceptowalny'} "
             f"(placebo średnio {duze['Ap_placebo'].mean():.1f} wobec {duze['Ap_burza'].mean():.1f}; "
             f"kandydatów z średnim Ap −3…−1 ≥ 25: {int(((np.exp(V) - 1).mean(axis=1) >= 25).sum())})")
    L.append(f"  liczba różnych dni placebo: {plac['dzien0'].nunique()} na {len(plac)} przydziałów")

    # --- kontrola fazy ---
    istotna = {war: korel(wyn["faza_dzien_m1"], wyn[f"A_NO_{war}"])[1] < 0.05 for war in WARIANTY}
    L.append("\nKontrola fazy: korelacja A_NO burz z fazą istotna (Pearson p < 0,05): "
             + ", ".join(f"{w}: {'TAK' if v else 'NIE'}" for w, v in istotna.items()))
    if any(istotna.values()):
        L.append("Wariant dodatkowy: spline fazy × F10.7_81 (osobno N i S) — wynik obok, bez wybierania:")
        for war in WARIANTY:
            _, a_b, a_p, _, _ = policz(war, interakcja=True)
            wyn[f"A_NO_{war}_fazaxF81"] = a_b
            plac[f"A_NO_{war}_fazaxF81"] = a_p
            L.append(f"  {war}: burze średnia {np.nanmean(a_b):+.3f}, SD {np.nanstd(a_b, ddof=1):.3f}; "
                     f"placebo średnia {np.nanmean(a_p):+.3f}")
            L.append(f"    faza (burze):   {fmt_korel(wyn['faza_dzien_m1'], a_b)}")
            L.append(f"    faza (placebo): {fmt_korel(plac['faza_dzien_m1'], a_p)}")
            L.append(f"    korelacja z A_NO bez interakcji (burze): {fmt_korel(wyn[f'A_NO_{war}'], a_b)}")
        L.append(f"  korelacja wariantów lnAp a splAp z interakcją (burze): "
                 f"{fmt_korel(wyn['A_NO_lnAp_fazaxF81'], wyn['A_NO_splAp_fazaxF81'])}")

    wyn.to_csv(PLIK_WYNIK, index=False, float_format="%.5g")
    plac.to_csv(PLIK_PLACEBO, index=False, float_format="%.5g")

    warunek_r = r >= PROG_R_GO
    warunek_p = all(go.values())
    L.append("\n=== WARUNEK GO (D009) ===")
    L.append(f"(1) r między wariantami ≥ {PROG_R_GO}: r = {r:.3f} (Spearman {rho:.3f}) → {'spełniony' if warunek_r else 'NIE spełniony'}")
    L.append(f"(2) |średnia placebo (unikalne dni)| ≤ {PROG_PLACEBO_GO}: "
             + ", ".join(f"{w} {sr_placebo_u[w]:+.3f}" for w in WARIANTY)
             + " [z przydziałów: " + ", ".join(f"{w} {plac[f'A_NO_{w}'].mean():+.3f}" for w in WARIANTY) + "]"
             + f" → {'spełniony' if warunek_p else 'NIE spełniony'}")
    L.append(f"WARUNEK GO SPEŁNIONY: {'TAK' if (warunek_r and warunek_p) else 'NIE'}")
    tekst = "\n".join(L)
    PLIK_KONTROLE.write_text(tekst + "\n", encoding="utf-8")
    print(tekst)
    wykres(wyn, plac, tlo, r)
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_PLACEBO}, {PLIK_KONTROLE}, {PLIK_WYKRES}")


def wykres(wyn, plac, tlo, r):
    nieb, szary = "#257de0", "#666666"
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.5), constrained_layout=True)
    a1, a2, a3, a4 = ax.ravel()
    a, t = wyn["A_NO_lnAp"].dropna(), tlo["A_NO_lnAp"].dropna()
    m = 0.05 * np.ceil(np.nanpercentile(np.abs(np.r_[a, t]), 99.9) / 0.05)
    biny = np.arange(-m, m + 1e-9, 0.05)
    a1.hist(t.clip(-m, m), bins=biny, density=True, color=szary, alpha=0.35, edgecolor="white", linewidth=1,
            label=f"dni bez burz (n={len(t)})")
    a1.hist(a, bins=biny, density=True, histtype="step", color=nieb, linewidth=2, label=f"burze (n={len(a)})")
    a1.axvline(0, color=szary, linewidth=0.8)
    a1.set_xlabel("A_NO (lnAp, poza próbą) [ln P]")
    a1.set_ylabel("gęstość prawdopodobieństwa")
    a1.set_title(f"Rozrzut: SD burz {a.std():.2f}, SD tła {t.std():.2f}", loc="left", fontsize=11)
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
    lim = 1.05 * np.abs(ok[["A_NO_lnAp", "A_NO_splAp"]].to_numpy()).max()
    a4.plot([-lim, lim], [-lim, lim], color=szary, linewidth=0.8, linestyle="--")
    a4.text(-lim * 0.92, -lim * 0.72, "1 : 1", color=szary, fontsize=9)
    a4.scatter(ok["A_NO_lnAp"], ok["A_NO_splAp"], s=28, color=nieb, edgecolor="white", linewidth=1)
    a4.set_xlim(-lim, lim); a4.set_ylim(-lim, lim); a4.set_aspect("equal")
    a4.set_xlabel("A_NO, Ap jako ln(Ap+1)")
    a4.set_ylabel("A_NO, Ap jako spline (liniowy na końcach)")
    a4.set_title(f"Zgodność wariantów: r = {r:.2f}, n = {len(ok)}", loc="left", fontsize=11)
    for a_ in (a1, a2, a3, a4):
        a_.spines[["top", "right"]].set_visible(False)
        a_.grid(alpha=0.25, linewidth=0.6)
    fig.suptitle("Etap 3d: A_NO poza próbą, model na wszystkich dniach 2002–2024 (D009), MeasuredPower",
                 fontsize=11, x=0.01, ha="left")
    fig.savefig(PLIK_WYKRES, dpi=150)


import matplotlib.ticker  # noqa: E402,F401

if __name__ == "__main__":
    main()
