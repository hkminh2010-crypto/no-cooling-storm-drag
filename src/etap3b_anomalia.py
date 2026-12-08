"""
etap3b_anomalia.py — anomalia NO przed burzą, metoda globalna (D007).

Model (jeden dla całego okresu 2002–2024), osobno dla MeasuredPower i GlobalPower:
    ln P(d) = Σ_{k=0..2} [a_k F10.7(d−k) + c_k Ap(d−k)] + e · F10.7_81(d)
              + s1 sin(2π doy/365.25) + s2 cos(2π doy/365.25)
              + f_N(faza) · [orientacja N] + f_S(faza) · [orientacja S]
    f_N, f_S — B-spline'y stopnia 3 dnia w okresie orientacji (osobne krzywe dla N i S;
    baza B-spline sumuje się do 1, więc każda krzywa ma własny wyraz wolny i model nie ma
    wspólnego wyrazu wolnego).
Dopasowanie MNK na dniach SPOKOJNYCH: Ap(d) < 15 oraz d poza [t₀−3, t₀+5] dla każdej burzy
z katalogu 2002–2024 (ta sama definicja co w katalogu pilotażu, łączenie 24 h, D004).
A_NO = średnia reszt (obserwacja − model) z dni −3…−1 przed każdą burzą katalogu 2002–2005
(wszystkie 115 burz, bez warunku jednego okresu orientacji).

Kontrole (tylko liczone i zapisywane; zgodnie z D007 nic nie jest poprawiane po ich obejrzeniu):
  a) korelacja A_NO z fazą orientacji dnia −1 (burze i placebo),
  b) placebo: A_NO dla 1000 losowych spokojnych dni (nie burz) z lat 2002–2024,
  c) porównanie z A_NO z etapu 3 (results/anomalia_no_2002_2005.csv).

Moje wybory (do wpisania lub zmiany w decyzjach) są w stałych poniżej i w raporcie kontroli.

Użycie:  python src/etap3b_anomalia.py
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.interpolate import BSpline  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from burze import zbuduj_katalog  # noqa: E402
from omni import wczytaj_omni  # noqa: E402
from saber import wczytaj_moc_no  # noqa: E402

LATA = range(2002, 2025)
PLIK_OKRESY = Path("data/yaw_okresy.csv")
PLIK_KATALOG_PILOT = Path("results/katalog_burz_2002_2005_laczenie24h.csv")
PLIK_KATALOG_PELNY = Path("results/katalog_burz_2002_2024_laczenie24h.csv")
PLIK_ETAP3 = Path("results/anomalia_no_2002_2005.csv")
PLIK_WYNIK = Path("results/anomalia_no_v2_2002_2005.csv")
PLIK_PLACEBO = Path("results/placebo_no_v2.csv")
PLIK_KONTROLE = Path("results/etap3b_kontrole.txt")
PLIK_WYKRES = Path("results/etap3b_anomalia_no.png")

LACZENIE_H = 24
PROG_AP_SPOKOJNY = 15
WYKLUCZ_WOKOL_BURZY = (-3, 5)      # dni względem dnia t₀
OPOZNIENIA = (0, 1, 2)
OKNO_F107 = 81                     # średnia centrowana (F10.7A); używa też dni po d
STOPIEN_SPLINE = 3
WEZLY_WEWN = np.arange(8, 57, 8)   # dni w okresie: 8, 16, …, 56
ZAKRES_FAZY = (1, 65)              # dzień 1 = pierwszy dzień okresu; dalsze dni obcinane do 64
DNI_ANOMALII = (-3, -1)
MIN_DNI_ANOMALII = 2
N_PLACEBO = 1000
ZIARNO = 20261208
MOCE = ("MeasuredPower", "GlobalPower")
SKROT = {"MeasuredPower": "meas", "GlobalPower": "glob"}


# ---------- dane dzienne ----------

def faza_orientacji(indeks: pd.DatetimeIndex) -> pd.DataFrame:
    """Dla każdego dnia: orientacja ('N'/'S') i dzień w okresie (1 = początek). Dni poza okresami
    (dni manewru, przerwy) dostają NaN."""
    okresy = pd.read_csv(PLIK_OKRESY, parse_dates=["poczatek", "koniec"])
    wynik = pd.DataFrame(index=indeks, columns=["orientacja", "faza"], dtype=object)
    for _, o in okresy.iterrows():
        dni = indeks[(indeks >= o["poczatek"]) & (indeks <= o["koniec"])]
        wynik.loc[dni, "orientacja"] = "N" if o["orientacja"] == "północna" else "S"
        wynik.loc[dni, "faza"] = (dni - o["poczatek"]).days + 1
    wynik["faza"] = wynik["faza"].astype(float)
    return wynik


def dane_dzienne() -> tuple[pd.DataFrame, pd.Series]:
    omni = wczytaj_omni(LATA)
    dz = omni[["F107", "ap", "Dst"]].resample("D").mean().rename(columns={"ap": "Ap"})
    df = pd.DataFrame(index=dz.index)
    for k in OPOZNIENIA:
        df[f"F107_m{k}"] = dz["F107"].shift(k)
        df[f"Ap_m{k}"] = dz["Ap"].shift(k)
    df["F107_81"] = dz["F107"].rolling(OKNO_F107, center=True, min_periods=OKNO_F107 // 2).mean()
    doy = df.index.dayofyear
    df["sin_rok"] = np.sin(2 * np.pi * doy / 365.25)
    df["cos_rok"] = np.cos(2 * np.pi * doy / 365.25)
    moc = wczytaj_moc_no()[list(MOCE)]
    df = df.join(np.log(moc), how="left")
    df = df.join(faza_orientacji(df.index))
    return df, omni["Dst"]


def baza_spline(faza: np.ndarray) -> np.ndarray:
    k = STOPIEN_SPLINE
    t = np.r_[[ZAKRES_FAZY[0]] * (k + 1), WEZLY_WEWN, [ZAKRES_FAZY[1]] * (k + 1)].astype(float)
    x = np.clip(faza, ZAKRES_FAZY[0], ZAKRES_FAZY[1] - 1)
    return BSpline.design_matrix(x, t, k).toarray()


KOL_LINIOWE = [f"{z}_m{k}" for k in OPOZNIENIA for z in ("F107", "Ap")] + ["F107_81", "sin_rok", "cos_rok"]


def macierz(df: pd.DataFrame) -> tuple[np.ndarray, list[str]]:
    B = baza_spline(df["faza"].to_numpy())
    jestN = (df["orientacja"] == "N").to_numpy()[:, None]
    nazwy_b = [f"b{i}" for i in range(B.shape[1])]
    X = np.hstack([df[KOL_LINIOWE].to_numpy(float), B * jestN, B * ~jestN])
    return X, KOL_LINIOWE + [f"N_{n}" for n in nazwy_b] + [f"S_{n}" for n in nazwy_b]


def kompletne(df: pd.DataFrame, moc: str) -> pd.Series:
    return df[KOL_LINIOWE + [moc, "faza"]].notna().all(axis=1) & df["orientacja"].notna()


# ---------- model ----------

def dni_wykluczone(df: pd.DataFrame, katalog: pd.DataFrame) -> pd.Series:
    wyk = pd.Series(False, index=df.index)
    for t0 in katalog["t0"]:
        d0 = t0.normalize()
        wyk.loc[d0 + pd.Timedelta(days=WYKLUCZ_WOKOL_BURZY[0]): d0 + pd.Timedelta(days=WYKLUCZ_WOKOL_BURZY[1])] = True
    return wyk


def dopasuj_model(df: pd.DataFrame, spokojne: pd.Series, moc: str) -> dict:
    ok = kompletne(df, moc)
    proba = df[ok & spokojne]
    X, nazwy = macierz(proba)
    y = proba[moc].to_numpy()
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    reszty_fit = y - X @ beta
    Xc, _ = macierz(df[ok])
    reszty = pd.Series(np.nan, index=df.index)
    reszty[ok] = df.loc[ok, moc].to_numpy() - Xc @ beta
    return {"beta": pd.Series(beta, index=nazwy), "reszty": reszty, "n": len(y),
            "R2": 1 - reszty_fit @ reszty_fit / np.sum((y - y.mean()) ** 2),
            "sd": float(np.sqrt(reszty_fit @ reszty_fit / (len(y) - X.shape[1])))}


def anomalia(reszty: pd.Series, dni0: pd.DatetimeIndex, w_probie: pd.Series) -> pd.DataFrame:
    wiersze = []
    for d0 in dni0:
        okno = reszty.loc[d0 + pd.Timedelta(days=DNI_ANOMALII[0]): d0 + pd.Timedelta(days=DNI_ANOMALII[1])]
        r = okno.dropna()
        wiersze.append({"A_NO": r.mean() if len(r) >= MIN_DNI_ANOMALII else np.nan,
                        "n_dni": len(r), "n_dni_w_probie": int(w_probie.loc[r.index].sum())})
    return pd.DataFrame(wiersze)


def krzywe_fazy(beta: pd.Series) -> pd.DataFrame:
    f = np.arange(1, 65, dtype=float)
    B = baza_spline(f)
    nb = B.shape[1]
    return pd.DataFrame({"faza": f, "N": B @ beta[[f"N_b{i}" for i in range(nb)]].to_numpy(),
                         "S": B @ beta[[f"S_b{i}" for i in range(nb)]].to_numpy()})


# ---------- kontrole ----------

def korelacje(x, y) -> str:
    m = np.isfinite(x) & np.isfinite(y)
    r = np.corrcoef(x[m], y[m])[0, 1]
    rho, p = spearmanr(x[m], y[m])
    return f"Pearson r = {r:+.3f}, Spearman ρ = {rho:+.3f} (p = {p:.3g}), n = {m.sum()}"


def po_tercjach(faza, a) -> str:
    s = pd.DataFrame({"faza": faza, "a": a}).dropna()
    s["grupa"] = pd.cut(s["faza"], [0, 20, 40, 70], labels=["1–20", "21–40", "41+"])
    g = s.groupby("grupa", observed=True)["a"].agg(["count", "mean"])
    return "; ".join(f"dzień {i}: n={int(r['count'])}, średnia {r['mean']:+.3f}" for i, r in g.iterrows())


def main():
    df, dst = dane_dzienne()

    kat_pelny = zbuduj_katalog(dst, LACZENIE_H)
    kat_pelny.to_csv(PLIK_KATALOG_PELNY, index=False)
    kat = pd.read_csv(PLIK_KATALOG_PILOT, parse_dates=["t0"])
    # spójność: katalog pilotażu = część katalogu 2002–2024 (t₀ w 2002–2005)
    t0_pelny = set(kat_pelny.loc[kat_pelny["t0"] < "2006-01-01", "t0"])
    zgodny = t0_pelny == set(kat["t0"])

    spokojne = (df["Ap_m0"] < PROG_AP_SPOKOJNY) & ~dni_wykluczone(df, kat_pelny)
    dni_burz = pd.DatetimeIndex(kat["t0"].dt.normalize())

    # placebo: losowe spokojne dni 2002–2024 jako udawane t₀ (z danymi SABER, z fazą)
    rng = np.random.default_rng(ZIARNO)
    kandydaci = df.index[spokojne & kompletne(df, "MeasuredPower") & (df.index >= "2002-02-01")]
    dni_placebo = pd.DatetimeIndex(np.sort(rng.choice(kandydaci, N_PLACEBO, replace=False)))

    wyn = kat[["id", "t0", "trwanie_h", "dst_min", "izolowana", "orientacja_dzien_m1",
               "dni_od_poczatku_okresu", "okno3_jeden_okres", "okno30_jeden_okres"]].copy()
    plac = pd.DataFrame({"dzien0": dni_placebo})
    faza_m1 = df["faza"].reindex(dni_burz - pd.Timedelta(days=1)).to_numpy()
    faza_m1_plac = df["faza"].reindex(dni_placebo - pd.Timedelta(days=1)).to_numpy()
    wyn["faza_dzien_m1"] = faza_m1
    plac["faza_dzien_m1"] = faza_m1_plac

    modele = {}
    for moc in MOCE:
        s = SKROT[moc]
        m = dopasuj_model(df, spokojne, moc)
        modele[moc] = m
        w_probie = spokojne & m["reszty"].notna()
        a = anomalia(m["reszty"], dni_burz, w_probie)
        wyn[f"A_NO_{s}"] = a["A_NO"].to_numpy()
        wyn[f"n_dni_{s}"] = a["n_dni"].to_numpy()
        wyn[f"n_dni_w_probie_{s}"] = a["n_dni_w_probie"].to_numpy()
        p = anomalia(m["reszty"], dni_placebo, w_probie)
        plac[f"A_NO_{s}"] = p["A_NO"].to_numpy()
        plac[f"n_dni_w_probie_{s}"] = p["n_dni_w_probie"].to_numpy()

    wyn.to_csv(PLIK_WYNIK, index=False, float_format="%.5g")
    plac.to_csv(PLIK_PLACEBO, index=False, float_format="%.5g")

    stary = pd.read_csv(PLIK_ETAP3)[["id", "A_NO_meas", "A_NO_glob"]]
    por = wyn.merge(stary, on="id", suffixes=("", "_etap3")).dropna(
        subset=["A_NO_meas", "A_NO_meas_etap3"])

    L = []
    L.append("ETAP 3b — kontrole metody globalnej A_NO (D007)")
    L.append(f"Katalog 2002–2024 (łączenie {LACZENIE_H} h): {len(kat_pelny)} burz; "
             f"część 2002–2005 zgodna z katalogiem pilotażu: {zgodny}")
    L.append(f"Dni spokojne (Ap < {PROG_AP_SPOKOJNY}, poza t₀{WYKLUCZ_WOKOL_BURZY[0]}…t₀+{WYKLUCZ_WOKOL_BURZY[1]}): "
             f"{int(spokojne.sum())}")
    for moc in MOCE:
        m = modele[moc]
        L.append(f"\nModel {moc}: n = {m['n']} dni, R² = {m['R2']:.3f}, SD reszt = {m['sd']:.3f}")
        b = m["beta"][KOL_LINIOWE]
        L.append("  współczynniki liniowe: " + ", ".join(f"{k} {v:+.4f}" for k, v in b.items()))
    for moc in MOCE:
        s = SKROT[moc]
        a = wyn[f"A_NO_{s}"]
        p = plac[f"A_NO_{s}"]
        L.append(f"\n=== {moc} ===")
        L.append(f"Burze 2002–2005: A_NO dla {a.notna().sum()}/{len(a)}; średnia {a.mean():+.3f}, "
                 f"mediana {a.median():+.3f}, SD {a.std():.3f}, udział > 0: {(a.dropna() > 0).mean():.2f}")
        L.append(f"  dni anomalii należące do próby dopasowania (spokojne): "
                 f"{int(wyn[f'n_dni_w_probie_{s}'].sum())} z {int(wyn[f'n_dni_{s}'].sum())}")
        L.append("a) A_NO a faza orientacji dnia −1")
        L.append(f"  burze:   {korelacje(wyn['faza_dzien_m1'].to_numpy(), a.to_numpy())}")
        L.append(f"           {po_tercjach(wyn['faza_dzien_m1'], a)}")
        L.append(f"  placebo: {korelacje(plac['faza_dzien_m1'].to_numpy(), p.to_numpy())}")
        L.append(f"           {po_tercjach(plac['faza_dzien_m1'], p)}")
        se = p.std() / np.sqrt(p.notna().sum())
        L.append(f"b) placebo ({N_PLACEBO} losowych spokojnych dni 2002–2024, ziarno {ZIARNO}): "
                 f"A_NO dla {p.notna().sum()}; średnia {p.mean():+.4f} (SE {se:.4f}), mediana {p.median():+.4f}, "
                 f"SD {p.std():.3f}")
        L.append(f"   dni anomalii placebo należące do próby dopasowania: "
                 f"{int(plac[f'n_dni_w_probie_{s}'].sum())} z ok. {3 * N_PLACEBO}")
        pz = plac[plac["dzien0"] < "2006-01-01"][f"A_NO_{s}"]
        L.append(f"   w tym 2002–2005: n = {pz.notna().sum()}, średnia {pz.mean():+.4f}")
        c = por.dropna(subset=[f"A_NO_{s}", f"A_NO_{s}_etap3"])
        L.append(f"c) porównanie z etapem 3 (te same {len(c)} burz): "
                 f"{korelacje(c[f'A_NO_{s}_etap3'].to_numpy(), c[f'A_NO_{s}'].to_numpy())}")
        L.append(f"   średnia: etap 3 {c[f'A_NO_{s}_etap3'].mean():+.3f}, etap 3b {c[f'A_NO_{s}'].mean():+.3f}; "
                 f"SD: {c[f'A_NO_{s}_etap3'].std():.3f} → {c[f'A_NO_{s}'].std():.3f}")
    # Obserwacja dodatkowa (dopisana PO obejrzeniu kontroli; metody nie zmienia):
    # zależność A_NO od Ap w dniach −3…−1 — czy model z dni Ap < 15 źle ekstrapoluje na dni aktywne.
    ap_sr = np.array([df.loc[d - pd.Timedelta(days=3): d - pd.Timedelta(days=1), "Ap_m0"].mean() for d in dni_burz])
    ap_max = np.array([df.loc[d - pd.Timedelta(days=3): d - pd.Timedelta(days=1), "Ap_m0"].max() for d in dni_burz])
    L.append("\nObserwacja dodatkowa (po kontrolach, bez zmiany metody): A_NO a Ap w dniach −3…−1")
    for moc in MOCE:
        a = wyn[f"A_NO_{SKROT[moc]}"].to_numpy()
        L.append(f"  {moc}: {korelacje(ap_sr, a)}")
        for etyk, m in (("max Ap < 15", ap_max < PROG_AP_SPOKOJNY), ("max Ap ≥ 15", ap_max >= PROG_AP_SPOKOJNY)):
            L.append(f"    {etyk}: n = {int(np.isfinite(a[m]).sum())}, średnia A_NO {np.nanmean(a[m]):+.3f}, "
                     f"mediana {np.nanmedian(a[m]):+.3f}")
    ok = wyn.dropna(subset=["A_NO_meas", "A_NO_glob"])
    L.append(f"\nA_NO Measured a Global (burze): r = {ok['A_NO_meas'].corr(ok['A_NO_glob']):.3f}, n = {len(ok)}")
    tekst = "\n".join(L)
    PLIK_KONTROLE.write_text(tekst + "\n", encoding="utf-8")
    print(tekst)

    wykres(wyn, plac, por, krzywe_fazy(modele["MeasuredPower"]["beta"]))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_PLACEBO}, {PLIK_KONTROLE}, {PLIK_WYKRES}, {PLIK_KATALOG_PELNY}")


def wykres(wyn, plac, por, krzywe):
    nieb, pom, szary = "#257de0", "#f47230", "#666666"
    fig, ax = plt.subplots(2, 2, figsize=(11, 8.5), constrained_layout=True)
    a1, a2, a3, a4 = ax.ravel()

    a = wyn["A_NO_meas"].dropna()
    p = plac["A_NO_meas"].dropna()
    m = 0.05 * np.ceil(max(a.abs().max(), p.abs().max()) / 0.05)
    biny = np.arange(-m, m + 1e-9, 0.05)
    a1.hist(p, bins=biny, density=True, color=szary, alpha=0.35, edgecolor="white", linewidth=1,
            label=f"placebo: spokojne dni (n={len(p)})")
    a1.hist(a, bins=biny, density=True, histtype="step", color=nieb, linewidth=2,
            label=f"burze 2002–2005 (n={len(a)})")
    a1.axvline(0, color=szary, linewidth=0.8)
    a1.set_xlabel("A_NO (MeasuredPower) [ln P]")
    a1.set_ylabel("gęstość prawdopodobieństwa")
    a1.set_title("Rozkład A_NO: burze i placebo", loc="left", fontsize=11)
    a1.legend(frameon=False, fontsize=9)

    a2.scatter(plac["faza_dzien_m1"], plac["A_NO_meas"], s=10, color=szary, alpha=0.35,
               label="placebo", linewidths=0)
    a2.scatter(wyn["faza_dzien_m1"], wyn["A_NO_meas"], s=28, color=nieb, edgecolor="white",
               linewidth=1, label="burze")
    a2.axhline(0, color=szary, linewidth=0.8)
    a2.set_xlabel("dzień w okresie orientacji (dzień −1)")
    a2.set_ylabel("A_NO (MeasuredPower)")
    a2.set_title("Kontrola a: A_NO a faza orientacji", loc="left", fontsize=11)
    a2.legend(frameon=False, fontsize=9)

    lim = 1.05 * np.nanmax(np.abs(por[["A_NO_meas", "A_NO_meas_etap3"]].to_numpy()))
    a3.plot([-lim, lim], [-lim, lim], color=szary, linewidth=0.8, linestyle="--")
    a3.text(-lim * 0.92, -lim * 0.72, "1 : 1", color=szary, fontsize=9)
    a3.scatter(por["A_NO_meas_etap3"], por["A_NO_meas"], s=28, color=nieb, edgecolor="white", linewidth=1)
    a3.set_xlim(-lim, lim); a3.set_ylim(-lim, lim); a3.set_aspect("equal")
    a3.set_xlabel("A_NO etap 3 (okno lokalne)")
    a3.set_ylabel("A_NO etap 3b (model globalny)")
    a3.set_title(f"Kontrola c: porównanie metod (n = {len(por)})", loc="left", fontsize=11)

    a4.plot(krzywe["faza"], krzywe["N"] - krzywe["N"].mean(), color=nieb, linewidth=2)
    a4.plot(krzywe["faza"], krzywe["S"] - krzywe["S"].mean(), color=pom, linewidth=2)
    a4.text(krzywe["faza"].iloc[-1] + 1, (krzywe["N"] - krzywe["N"].mean()).iloc[-1], "N",
            color="#191919", va="center", fontsize=10)
    a4.text(krzywe["faza"].iloc[-1] + 1, (krzywe["S"] - krzywe["S"].mean()).iloc[-1], "S",
            color="#191919", va="center", fontsize=10)
    a4.set_xlabel("dzień w okresie orientacji")
    a4.set_ylabel("krzywa fazy [ln P, względem średniej]")
    a4.set_title("Dopasowane krzywe fazy (MeasuredPower)", loc="left", fontsize=11)

    for a_ in (a1, a2, a3, a4):
        a_.spines[["top", "right"]].set_visible(False)
        a_.grid(alpha=0.25, linewidth=0.6)
    fig.suptitle("Etap 3b: A_NO z modelu globalnego na spokojnych dniach 2002–2024 (D007)",
                 fontsize=11, x=0.01, ha="left")
    fig.savefig(PLIK_WYKRES, dpi=150)


if __name__ == "__main__":
    main()
