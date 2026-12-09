"""
artykul_rysunki.py — English, print-resolution figures for the manuscript (vector PDF + 300 dpi PNG).

No new analyses. Each figure is drawn from results/ tables or from the same functions that produced the reported
results; key numbers are checked with assertions against the text reports in results/.

  fig1_procedure  — map of the procedure (stages, decision log entries, outcome of each stage)
  fig2_artefacts  — two artefacts found while building A_NO (TIMED yaw phase; Ap extrapolation) and their fixes
                    (results/anomalia_no_2002_2005.csv, anomalia_no_v3/v4_2002_2005.csv)
  fig3_coefficient — A_NO coefficient with 90%/95% CI: pilot vs confirmatory test (= results/artykul_wspolczynnik_A_NO.png)
  fig4_confounding — synthetic test with a confounder (= results/artykul_test_syntetyczny_zaklocenie.png);
                     slow (2 x 200 analyses with 10 000 permutations each)
  fig5_halloween   — Halloween 2003 case study (= results/halloween_2003.png); needs raw data (data/README.md)

Usage:  python src/artykul_rysunki.py [--bez-fig4] [--bez-fig5]
Output: results/fig{1..5}_*.pdf and .png
"""

import argparse
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import statsmodels.api as sm  # noqa: E402
from matplotlib.patches import FancyBboxPatch  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import pilotaz_modele as pm  # noqa: E402
import potwierdzajacy_modele as cm  # noqa: E402

R = Path("results")
NIEB, POM, SZARY, CIEMNY, CZERW, ZIEL = "#2a6fbb", "#d9731a", "#8a8a8a", "#333333", "#b8322a", "#3a8a4a"
plt.rcParams.update({"font.size": 9, "axes.titlesize": 9.5, "font.family": "DejaVu Sans",
                     "pdf.fonttype": 42, "axes.unicode_minus": True})
WERDYKT_EN = {"NIEROZSTRZYGNIĘTE": "INCONCLUSIVE", "POTWIERDZENIE": "CONFIRMATION", "OBALENIE": "REFUTATION"}


def fmt(x):
    return f"{x:.2f}".replace("-", "−")


def fmt3(x):
    return f"{x:+.3f}".replace("-", "−")


def zapisz(fig, nazwa):
    fig.savefig(R / f"{nazwa}.pdf")
    fig.savefig(R / f"{nazwa}.png", dpi=300)
    plt.close(fig)
    print("saved", nazwa)


def styl(a):
    a.spines[["top", "right"]].set_visible(False)
    a.grid(alpha=0.25, linewidth=0.6)


# --------------------------------------------------------------------------------------------- Figure 1
def fig1():
    etapy = [
        ("Data & storm catalogue", "SABER daily NO power (frozen copy, D001/D017); OMNI2; Dst ≤ −50 nT storms,\n"
         "segments < 24 h apart merged (D004); 408 storms 2002–2024", SZARY),
        ("A_NO, version 1 (plan §5.3)", "local regression on days −30…−4 per storm\n"
         "→ ARTEFACT: A_NO tracks TIMED yaw phase (Fig. 2a)", CZERW),
        ("A_NO, versions 2–3 (D007, D008)", "global model with yaw-phase spline; out-of-sample by year\n"
         "→ ARTEFACT: Ap extrapolation, unstable variants (Fig. 2c)", CZERW),
        ("A_NO, final (D009, D014)", "global model on all days; stability rule met\n"
         "(variants r = 0.98; placebo mean within ±0.05)", ZIEL),
        ("Pilot 2002–2005, CHAMP (D012–D024)", "rules written before fitting; synthetic test of code;\n"
         "n = 97 storms → decision GO (Fig. 3, left)", NIEB),
        ("Power analysis & protocol (D025, D026)", "synthetic data only: false confirmation 5%,\n"
         "confirmation at b = −0.20: 90%; refutation margin −0.10", NIEB),
        ("Confirmatory test 2006–2024 (D025)", "5 density data sets, n = 269 storms\n"
         "→ verdict INCONCLUSIVE (Fig. 3, right)", NIEB),
        ("Robustness & case study", "4 pre-registered variants (D002, D010, D013, D014): all inconclusive;\n"
         "Halloween 2003 described (D023); entries I13–I14 recorded after the fact", SZARY),
    ]
    fig, ax = plt.subplots(figsize=(7.2, 8.4))
    ax.set_xlim(0, 10); ax.set_ylim(0, len(etapy) * 1.05 + 0.75); ax.axis("off")
    h = 0.78
    for i, (tyt, opis, kol) in enumerate(etapy):
        y = (len(etapy) - 1 - i) * 1.05 + 0.25
        ax.add_patch(FancyBboxPatch((0.2, y), 9.6, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                    facecolor="white", edgecolor=kol, linewidth=1.6))
        ax.add_patch(FancyBboxPatch((0.2, y), 0.18, h, boxstyle="square,pad=0", facecolor=kol, edgecolor=kol))
        ax.text(0.55, y + h - 0.12, f"{i + 1}. {tyt}", fontsize=9.5, fontweight="bold", va="top", color=CIEMNY)
        ax.text(0.55, y + h - 0.36, opis, fontsize=8.2, va="top", color=CIEMNY, linespacing=1.25)
        if i < len(etapy) - 1:
            ax.annotate("", xy=(5, y - 0.26 + 0.0), xytext=(5, y), arrowprops=dict(arrowstyle="-|>", color=SZARY, lw=1))
    ax.text(0.2, len(etapy) * 1.05 + 0.65, "Red: artefact found and corrected before any density data were used. "
            "Green: A_NO method frozen.\nBlue: stages with rules recorded in the decision log before the analysis.",
            fontsize=7.8, color=CIEMNY, va="top")
    zapisz(fig, "fig1_procedure")


# --------------------------------------------------------------------------------------------- Figure 2
def fig2():
    a3 = pd.read_csv(R / "anomalia_no_2002_2005.csv").dropna(subset=["A_NO_meas", "dni_od_poczatku_okresu"])
    v3 = pd.read_csv(R / "anomalia_no_v3_2002_2005.csv").dropna(subset=["A_NO_lnAp", "A_NO_splAp"])
    v4 = pd.read_csv(R / "anomalia_no_v4_2002_2005.csv").dropna(subset=["A_NO_lnAp", "A_NO_splAp"])
    v4f = v4.dropna(subset=["faza_dzien_m1"])
    r3 = a3["A_NO_meas"].corr(a3["dni_od_poczatku_okresu"])
    r4 = v4f["A_NO_lnAp"].corr(v4f["faza_dzien_m1"])
    assert round(r3, 2) == 0.61 and round(r4, 3) == -0.184               # etap3 / results/etap3d_kontrole.txt
    rv3, rv4 = v3["A_NO_lnAp"].corr(v3["A_NO_splAp"]), v4["A_NO_lnAp"].corr(v4["A_NO_splAp"])
    assert round(rv3, 3) == -0.148 and round(rv4, 3) == 0.981            # etap3c / etap3d kontrole

    fig, ax = plt.subplots(2, 2, figsize=(7.2, 6.2), constrained_layout=True)
    a = ax[0, 0]
    a.scatter(a3["dni_od_poczatku_okresu"], a3["A_NO_meas"], s=14, color=CZERW, edgecolor="white", linewidth=0.5)
    a.set_title(f"(a) Version 1 (local regression, plan §5.3)\nr = {fmt(r3)}, n = {len(a3)}", loc="left")
    a.set_xlabel("day of TIMED yaw period on day −1"); a.set_ylabel("A_NO [ln P]")
    a = ax[0, 1]
    a.scatter(v4f["faza_dzien_m1"], v4f["A_NO_lnAp"], s=14, color=ZIEL, edgecolor="white", linewidth=0.5)
    a.set_title(f"(b) Final version (D009, yaw-phase spline)\nr = {fmt(r4)}, n = {len(v4f)}", loc="left")
    a.set_xlabel("day of TIMED yaw period on day −1"); a.set_ylabel("A_NO [ln P]")
    a = ax[1, 0]
    a.scatter(v3["A_NO_lnAp"], v3["A_NO_splAp"], s=14, color=CZERW, edgecolor="white", linewidth=0.5)
    a.set_yscale("symlog", linthresh=1)
    a.set_title(f"(c) Version 3 (D008, storm windows removed)\nr = {fmt(rv3)}, n = {len(v3)}", loc="left")
    a.set_xlabel("A_NO, ln(Ap+1) variant"); a.set_ylabel("A_NO, Ap-spline variant (symlog)")
    a = ax[1, 1]
    lim = 1.05 * np.abs(v4[["A_NO_lnAp", "A_NO_splAp"]].to_numpy()).max()
    a.plot([-lim, lim], [-lim, lim], color=SZARY, linestyle="--", linewidth=0.8)
    a.scatter(v4["A_NO_lnAp"], v4["A_NO_splAp"], s=14, color=ZIEL, edgecolor="white", linewidth=0.5)
    a.set_xlim(-lim, lim); a.set_ylim(-lim, lim)
    a.set_title(f"(d) Final version (D009, fitted on all days)\nr = {fmt(rv4)}, n = {len(v4)}", loc="left")
    a.set_xlabel("A_NO, ln(Ap+1) variant"); a.set_ylabel("A_NO, Ap-spline variant")
    for a in ax.flat:
        styl(a)
    zapisz(fig, "fig2_artefacts")


# --------------------------------------------------------------------------------------------- Figure 3
def ci_pilot(df, okno):
    kol = pm.zmienne(okno, "B")
    fit = sm.OLS(df[f"y_{okno}"].to_numpy(float), pm.macierz(df, kol)).fit()
    j = 1 + kol.index("A_NO")
    return {"b": fit.params[j], "lo90": fit.conf_int(0.10)[j][0], "hi90": fit.conf_int(0.10)[j][1],
            "lo95": fit.conf_int(0.05)[j][0], "hi95": fit.conf_int(0.05)[j][1], "n": len(df)}


def fig3():
    okno_en = {"m3": "−3…−1", "m2": "−2…−1", "m5": "−5…−1"}
    tp = pd.read_csv(pm.PLIK_TABELA, parse_dates=["t0"])
    gl, ws = tp[tp["proba_glowna"]], tp[tp["proba_wspolna"]]
    pil = [("main sample, −3…−1", ci_pilot(gl, "m3"))] + \
          [(f"common sample, {okno_en[k]}", ci_pilot(ws, k)) for k in pm.OKNA]
    assert round(pil[0][1]["b"], 4) == -0.2361 and round(pil[1][1]["b"], 4) == -0.2351   # pilotaz_modele_wynik.txt
    tc = pd.read_csv(cm.PLIK_TABELA, parse_dates=["t0"])
    rc = cm.analiza(tc)
    pot = [("main sample, −3…−1", rc["glowny"])] + \
          [(f"common sample, {okno_en[k]}", rc[f"wsp_{k}"]) for k in cm.OKNA]
    assert rc["WERDYKT"] == "NIEROZSTRZYGNIĘTE" and round(rc["glowny"]["b"], 4) == -0.0242

    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.3), sharex=True, constrained_layout=True)
    tyt = [f"(a) Pilot 2002–2005, CHAMP\nn = {pil[0][1]['n']} (common {pil[1][1]['n']})\ndecision: GO",
           f"(b) Confirmatory test 2006–2024\nn = {pot[0][1]['n']} (common {pot[1][1]['n']})\n"
           f"verdict: {WERDYKT_EN[rc['WERDYKT']]}"]
    for ax, wiersze, t in zip(axs, (pil, pot), tyt):
        ys = np.array([3.3, 2, 1, 0])
        for y, (_, w) in zip(ys, wiersze):
            g = y == ys[0]
            kol = NIEB if g else SZARY
            ax.plot([w["lo95"], w["hi95"]], [y, y], color=kol, linewidth=1.1, solid_capstyle="butt")
            ax.plot([w["lo90"], w["hi90"]], [y, y], color=kol, linewidth=4 if g else 3, solid_capstyle="butt")
            ax.plot(w["b"], y, "o", color="white", markeredgecolor=kol, markeredgewidth=1.6,
                    markersize=7 if g else 5.5, zorder=3)
            ax.text(w["b"], y + 0.18, f"{w['b']:+.3f}".replace("-", "−"), fontsize=7.5,
                    color=CIEMNY if g else SZARY, ha="center", va="bottom",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.9))
        ax.axvline(0, color=CIEMNY, linewidth=0.8)
        ax.axvline(-0.10, color=CZERW, linewidth=0.9, linestyle="--")
        ax.set_yticks(ys, [e for e, _ in wiersze])
        ax.set_ylim(-0.6, 4.0)
        ax.set_title(t, loc="left")
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", alpha=0.25, linewidth=0.6)
        ax.set_xlabel("A_NO coefficient in model B")
    axs[1].tick_params(axis="y", labelleft=False)
    axs[0].text(-0.105, -0.5, "−0.10: refutation\nmargin (D025)", color=CZERW, fontsize=7, ha="right", va="bottom")
    zapisz(fig, "fig3_coefficient")


# --------------------------------------------------------------------------------------------- Figure 4
def fig4():
    st = cm.wczytaj_strukture()
    perm = cm.permutacje(int(st["proba_glowna"].sum()))
    _, b, r_zakl, _ = cm.SCENARIUSZE[3]
    d1 = cm.syntetyczne(st, np.random.default_rng([cm.ZIARNO, 4]), b, r_zakl)
    jedno = {True: cm.analiza(d1, perm=perm), False: cm.analiza(d1, z_anom_tlo=False, perm=perm)}
    assert jedno[True]["WERDYKT"] == "OBALENIE" and round(jedno[True]["glowny"]["b"], 4) == 0.0540
    cache = R / "fig4_powtorzenia.csv"          # 200 realisations; recomputed only if missing
    if cache.exists():
        c = pd.read_csv(cache)
        bs = {True: c["b_z_anom_tlo"].to_numpy(), False: c["b_bez_anom_tlo"].to_numpy()}
        pot_ = {True: c["potw_z_anom_tlo"].mean(), False: c["potw_bez_anom_tlo"].mean()}
    else:
        rng = np.random.default_rng([cm.ZIARNO, 4, 1])
        zb = [cm.syntetyczne(st, rng, b, r_zakl) for _ in range(cm.N_POWT)]
        W = {z: [cm.analiza(d, z_anom_tlo=z, perm=perm) for d in zb] for z in (True, False)}
        bs = {z: np.array([w["glowny"]["b"] for w in W[z]]) for z in W}
        pot_ = {z: np.mean([w["WERDYKT"] == "POTWIERDZENIE" for w in W[z]]) for z in W}
        pd.DataFrame({"b_z_anom_tlo": bs[True], "b_bez_anom_tlo": bs[False],
                      "potw_z_anom_tlo": [w["WERDYKT"] == "POTWIERDZENIE" for w in W[True]],
                      "potw_bez_anom_tlo": [w["WERDYKT"] == "POTWIERDZENIE" for w in W[False]]}
                     ).to_csv(cache, index=False, float_format="%.6g")
    assert round(bs[True].mean(), 4) == -0.0036 and round(bs[False].mean(), 4) == -0.2101   # artykul_test_..._zaklocenie.txt

    opis = {True: "model B with background\nanomaly (as in the protocol)", False: "model B without\nbackground anomaly"}
    kol = {True: NIEB, False: POM}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 3.1), constrained_layout=True,
                                 gridspec_kw={"width_ratios": [1, 1.25]})
    for y, z in ((1, True), (0, False)):
        g = jedno[z]["glowny"]
        a1.plot([g["lo95"], g["hi95"]], [y, y], color=kol[z], linewidth=2, solid_capstyle="butt")
        a1.plot(g["b"], y, "o", color="white", markeredgecolor=kol[z], markeredgewidth=1.8, markersize=7, zorder=3)
        a1.text(g["b"], y + 0.13, f"$\\hat{{b}}$ = {fmt3(g['b'])}, p = {jedno[z]['p_fl']:.4f}\n{WERDYKT_EN[jedno[z]['WERDYKT']]}",
                ha="center", va="bottom", fontsize=7, color=CIEMNY,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.4, alpha=0.9))
    a1.axvline(0, color=CIEMNY, linewidth=0.9)
    a1.text(0.006, -0.45, "true b = 0", fontsize=7, color=CIEMNY)
    a1.set_yticks([1, 0], [opis[True], opis[False]], fontsize=7.5)
    a1.set_ylim(-0.55, 1.8)
    a1.set_xlabel("A_NO coefficient (95% CI)")
    a1.set_title("(a) One realisation", loc="left")
    biny = np.arange(-0.36, 0.20, 0.02)
    for z in (True, False):
        krotko = "with background anomaly" if z else "without background anomaly"
        a2.hist(bs[z], bins=biny, color=kol[z], alpha=0.55, edgecolor="white", linewidth=0.6,
                label=f"{krotko}\nmean $\\hat{{b}}$ = {fmt3(bs[z].mean())}; false confirmation {pot_[z]:.0%}")
    a2.axvline(0, color=CIEMNY, linewidth=0.9)
    a2.set_xlabel(r"estimated A_NO coefficient $\hat{b}$"); a2.set_ylabel("realisations")
    a2.set_title(f"(b) {cm.N_POWT} realisations", loc="left")
    a2.legend(frameon=False, fontsize=6.5, loc="upper left")
    a2.set_ylim(0, a2.get_ylim()[1] * 1.5); a2.set_xlim(-0.37, 0.2)
    for a in (a1, a2):
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="x", alpha=0.25, linewidth=0.6)
    zapisz(fig, "fig4_confounding")


# --------------------------------------------------------------------------------------------- Figure 5
def fig5():
    from gestosc_sutton import KOLUMNY, wczytaj
    from omni import wczytaj_omni
    from pilotaz_dane import orbity
    from saber import wczytaj_moc_no
    import halloween_2003 as hw
    START, KONIEC = hw.START, hw.KONIEC
    omni = wczytaj_omni(range(2003, 2004)).loc[START:KONIEC]
    moc = wczytaj_moc_no()[["MeasuredPower", "GlobalPower"]].loc[START:KONIEC]
    rho = wczytaj("champ", range(2003, 2004)).drop_duplicates(KOLUMNY).sort_values("t_utc")
    rho = rho[(rho["t_utc"] >= START - pd.Timedelta(days=1)) & (rho["t_utc"] < KONIEC + pd.Timedelta(days=1))]
    rho = rho.assign(r=rho["rho"] / rho["rho_msis"]).reset_index(drop=True)
    orb = orbity(rho)
    g = rho.assign(orbita=np.cumsum(np.r_[False, (rho["lat"].to_numpy()[:-1] < 0) & (rho["lat"].to_numpy()[1:] >= 0)]))
    orb["rho"] = g.groupby("orbita")["rho"].mean()
    orb = orb[orb["wazna"] & (orb["srodek"] >= START) & (orb["srodek"] < KONIEC)]
    assert round(omni["Dst"].min()) == -383 and round(orb["rho400"].max() * 1e12, 2) == 14.00   # halloween_2003.txt
    kat = pd.read_csv(hw.PLIK_KAT, parse_dates=["t0"])
    kat = kat[(kat["t0"] >= START) & (kat["t0"] < KONIEC)]

    fig, ax = plt.subplots(3, 1, figsize=(7.2, 6.6), sharex=True, constrained_layout=True)
    a1, a2, a3 = ax
    a1.plot(omni.index, omni["Dst"], color=CIEMNY, linewidth=1)
    a1.axhline(-50, color=SZARY, linewidth=0.8, linestyle="--")
    a1.set_ylabel("Dst [nT]"); a1.set_title("(a) Dst (OMNI2, hourly); dashed: storm threshold −50 nT", loc="left")
    x = moc.index + pd.Timedelta(hours=12)
    a2.plot(x, moc["MeasuredPower"] / 1e11, color=NIEB, marker="o", markersize=3.5, linewidth=1.3,
            label="MeasuredPower (main analysis)")
    a2.plot(x, moc["GlobalPower"] / 1e11, color=POM, marker="o", markersize=2.5, linewidth=0.9,
            label="GlobalPower (robustness)")
    a2.set_ylabel("NO power [10¹¹ W]"); a2.set_title("(b) Daily NO 5.3 µm power (SABER)", loc="left")
    a2.legend(frameon=False, fontsize=7.5, loc="upper left")
    a3.plot(orb["srodek"], orb["rho400"] * 1e12, color=NIEB, linewidth=1.1)
    a3.set_ylabel("ρ400 [10⁻¹² kg m⁻³]")
    a3.set_title("(c) CHAMP density normalised to 400 km (Sutton v2.3), orbit averages", loc="left")
    for a in ax:
        for _, b in kat.iterrows():
            gl = b["id"] in hw.BURZE
            a.axvline(b["t0"], color=CIEMNY if gl else SZARY, linewidth=1.0 if gl else 0.7, linestyle="-" if gl else ":")
            if gl:
                a.axvspan(b["t0"] - pd.Timedelta(hours=72), b["t0"], color=SZARY, alpha=0.08, linewidth=0)
        styl(a)
    for _, b in kat.iterrows():
        a1.text(b["t0"] + pd.Timedelta(hours=3), a1.get_ylim()[0] * 0.97 if b["id"] in hw.BURZE else -10,
                f"{b['id']}", fontsize=8, color=CIEMNY if b["id"] in hw.BURZE else SZARY, va="bottom")
    a3.xaxis.set_major_locator(mdates.DayLocator(interval=2))
    a3.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    a3.set_xlabel("2003 (UTC)")
    zapisz(fig, "fig5_halloween")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bez-fig4", action="store_true", help="skip the slow synthetic figure")
    ap.add_argument("--bez-fig5", action="store_true", help="skip the figure that needs raw data")
    arg = ap.parse_args()
    fig1(); fig2(); fig3()
    if not arg.bez_fig5:
        fig5()
    if not arg.bez_fig4:
        fig4()
