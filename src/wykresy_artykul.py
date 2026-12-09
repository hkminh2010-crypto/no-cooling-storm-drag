"""
wykresy_artykul.py — dwa wykresy do artykułu (bez nowych analiz; liczby z tych samych funkcji co wyniki w results/).

(a) results/artykul_wspolczynnik_A_NO.png — współczynnik A_NO (model B) z 90% i 95% CI: pilotaż (CHAMP, 2002–2005,
    src/pilotaz_modele.py) i test potwierdzający (2006–2024, src/potwierdzajacy_modele.py) obok siebie;
    próba główna z tłem −3…−1 oraz trzy okna tła na próbie wspólnej (D015, D019). Linie: 0 i −0,10 (granica
    OBALENIA, D025 pkt 7). Kontrola: wartości zgodne z results/pilotaz_modele_wynik.txt
    i results/potwierdzajacy_modele_wynik.txt (assert).
(b) results/artykul_test_syntetyczny_zaklocenie.png — test syntetyczny z zakłóceniem (scenariusz 4
    z results/potwierdzajacy_modele_test_syntetyczny.txt: prawdziwy b = 0, corr(A_NO, anom_tlo) ≈ 0,6):
    model B z anom_tlo i bez anom_tlo. Lewy panel: jedno powtórzenie (ziarno [20261209, 4]) z 95% CI;
    prawy: rozkład b̂ w 200 powtórzeniach (ziarno [20261209, 4, 1]; te same zbiory dla obu modeli).
    Kontrola: powtórzenia z anom_tlo odtwarzają wiersz „informacyjnie” scenariusza 4 (assert).
    Raport liczbowy: results/artykul_test_syntetyczny_zaklocenie.txt.

Użycie:  python src/wykresy_artykul.py
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import statsmodels.api as sm  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import pilotaz_modele as pm  # noqa: E402
import potwierdzajacy_modele as cm  # noqa: E402

PLIK_A = Path("results/artykul_wspolczynnik_A_NO.png")
PLIK_B = Path("results/artykul_test_syntetyczny_zaklocenie.png")
PLIK_B_TXT = Path("results/artykul_test_syntetyczny_zaklocenie.txt")
NIEB, POM, SZARY, CIEMNY, CZERW = "#2a6fbb", "#d9731a", "#8a8a8a", "#333333", "#b8322a"


def ci_pilot(df: pd.DataFrame, okno: str) -> dict:
    kol = pm.zmienne(okno, "B")
    fit = sm.OLS(df[f"y_{okno}"].to_numpy(float), pm.macierz(df, kol)).fit()
    j = 1 + kol.index("A_NO")
    return {"b": fit.params[j], "lo90": fit.conf_int(0.10)[j][0], "hi90": fit.conf_int(0.10)[j][1],
            "lo95": fit.conf_int(0.05)[j][0], "hi95": fit.conf_int(0.05)[j][1], "n": len(df)}


def wykres_a():
    tp = pd.read_csv(pm.PLIK_TABELA, parse_dates=["t0"])
    gl, ws = tp[tp["proba_glowna"]], tp[tp["proba_wspolna"]]
    pil = [("próba główna, tło −3…−1", ci_pilot(gl, "m3"))] + \
          [(f"próba wspólna, tło {pm.OPIS_OKNA[k]}", ci_pilot(ws, k)) for k in pm.OKNA]
    rp = pm.analiza(tp)
    assert abs(pil[0][1]["b"] - rp["wsp_pelna_m3"][0]) < 1e-12 and abs(pil[1][1]["b"] - rp["wsp_m3"][0]) < 1e-12
    assert abs(round(pil[0][1]["b"], 4) - (-0.2361)) < 1e-9          # results/pilotaz_modele_wynik.txt

    tc = pd.read_csv(cm.PLIK_TABELA, parse_dates=["t0"])
    rc = cm.analiza(tc)
    pot = [("próba główna, tło −3…−1", rc["glowny"])] + \
          [(f"próba wspólna, tło {cm.OPIS_OKNA[k]}", rc[f"wsp_{k}"]) for k in cm.OKNA]
    assert rc["WERDYKT"] == "NIEROZSTRZYGNIĘTE" and abs(round(rc["glowny"]["b"], 4) - (-0.0242)) < 1e-9

    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.4), sharex=True, constrained_layout=True)
    tyt = [f"Pilotaż 2002–2005 (CHAMP; n = {pil[0][1]['n']}, wspólna {pil[1][1]['n']})\ndecyzja §6 + D015: GO",
           f"Test potwierdzający 2006–2024 (n = {pot[0][1]['n']}, wspólna {pot[1][1]['n']})"
           f"\nwerdykt D025: {rc['WERDYKT']}"]
    for ax, wiersze, t in zip(axs, (pil, pot), tyt):
        ys = np.array([3.3, 2, 1, 0])
        for y, (et, w) in zip(ys, wiersze):
            glowny = y == ys[0]
            kol = NIEB if glowny else SZARY
            ax.plot([w["lo95"], w["hi95"]], [y, y], color=kol, linewidth=1.2, solid_capstyle="butt")
            ax.plot([w["lo90"], w["hi90"]], [y, y], color=kol, linewidth=4.5 if glowny else 3.5, solid_capstyle="butt")
            ax.plot(w["b"], y, "o", color="white", markeredgecolor=kol, markeredgewidth=1.8,
                    markersize=8 if glowny else 6.5, zorder=3)
            ax.text(w["b"], y + 0.17, f"{w['b']:+.3f}".replace("-", "−"), fontsize=9,
                    color=CIEMNY if glowny else SZARY, va="bottom", ha="center",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.9))
        ax.axvline(0, color=CIEMNY, linewidth=0.8)
        ax.axvline(-0.10, color=CZERW, linewidth=0.9, linestyle="--")
        ax.set_yticks(ys, [e for e, _ in wiersze])
        ax.set_ylim(-0.6, 4.0)
        ax.set_title(t, loc="left", fontsize=10.5)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", alpha=0.25, linewidth=0.6)
        ax.set_xlabel("współczynnik A_NO w modelu B [ln(ρ) na jednostkę ln P]")
    axs[1].tick_params(axis="y", labelleft=False)
    axs[0].text(-0.103, -0.45, "−0,10: granica OBALENIA (D025)", color=CZERW, fontsize=8.5, ha="right", va="bottom")
    fig.suptitle("Współczynnik A_NO (punkt; gruba kreska — 90% CI, cienka — 95% CI, t-Studenta, OLS)",
                 fontsize=11.5, x=0.01, ha="left")
    fig.savefig(PLIK_A, dpi=200)
    return pil, pot


def wykres_b():
    st = cm.wczytaj_strukture()
    perm = cm.permutacje(int(st["proba_glowna"].sum()))
    nazwa, b, r_zakl, _ = cm.SCENARIUSZE[3]
    d1 = cm.syntetyczne(st, np.random.default_rng([cm.ZIARNO, 4]), b, r_zakl)
    jedno = {True: cm.analiza(d1, perm=perm), False: cm.analiza(d1, z_anom_tlo=False, perm=perm)}
    assert jedno[True]["WERDYKT"] == "OBALENIE" and abs(round(jedno[True]["glowny"]["b"], 4) - 0.0540) < 1e-9

    rng = np.random.default_rng([cm.ZIARNO, 4, 1])
    zb = [cm.syntetyczne(st, rng, b, r_zakl) for _ in range(cm.N_POWT)]
    W = {z: [cm.analiza(d, z_anom_tlo=z, perm=perm) for d in zb] for z in (True, False)}
    bs = {z: np.array([w["glowny"]["b"] for w in W[z]]) for z in W}
    assert abs(round(bs[True].mean(), 4) - (-0.0036)) < 1e-9 and abs(round(bs[True].std(ddof=1), 4) - 0.0435) < 1e-9

    opis = {True: "model B z anom_tlo (metoda D020/D025)", False: "model B bez anom_tlo"}
    kol = {True: NIEB, False: POM}
    L = ["TEST SYNTETYCZNY Z ZAKŁÓCENIEM — dane do wykresu results/artykul_test_syntetyczny_zaklocenie.png",
         "Scenariusz 4 z results/potwierdzajacy_modele_test_syntetyczny.txt: struktura tabeli 2006–2024 (n = 269),",
         "y syntetyczne, prawdziwy współczynnik A_NO b = 0, A_NO syntetyczne z corr(A_NO, anom_tlo_m3) ≈ 0,6,",
         "y zależy od anom_tlo (współczynnik −0,8). Te same zbiory i permutacje dla obu modeli.", ""]
    for z in (True, False):
        g = jedno[z]["glowny"]
        cz = {k: np.mean([w["WERDYKT"] == k for w in W[z]]) for k in ("POTWIERDZENIE", "OBALENIE", "NIEROZSTRZYGNIĘTE")}
        L += [f"{opis[z]}:",
              f"  jedno powtórzenie: b̂ = {g['b']:+.4f}, 95% CI [{g['lo95']:+.4f}, {g['hi95']:+.4f}], "
              f"p FL {jedno[z]['p_fl']:.4f}, kategoria {jedno[z]['WERDYKT']}",
              f"  {cm.N_POWT} powtórzeń: śr. b̂ {bs[z].mean():+.4f} (SD {bs[z].std(ddof=1):.4f}); "
              f"pokrycie 95% CI {np.mean([w['glowny']['lo95'] <= b <= w['glowny']['hi95'] for w in W[z]]):.3f}; "
              f"K3 {np.mean([w['K3'] for w in W[z]]):.3f}; " + ", ".join(f"{k} {v:.3f}" for k, v in cz.items())]
    PLIK_B_TXT.write_text("\n".join(L) + "\n", encoding="utf-8")

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True,
                                 gridspec_kw={"width_ratios": [1, 1.25]})
    for y, z in ((1, True), (0, False)):
        g = jedno[z]["glowny"]
        a1.plot([g["lo95"], g["hi95"]], [y, y], color=kol[z], linewidth=2.2, solid_capstyle="butt")
        a1.plot(g["b"], y, "o", color="white", markeredgecolor=kol[z], markeredgewidth=2, markersize=8, zorder=3)
        a1.text(g["b"], y + 0.13, f"b̂ = {g['b']:+.3f}, p FL = {jedno[z]['p_fl']:.4f}\nkategoria: {jedno[z]['WERDYKT']}",
                ha="center", va="bottom", fontsize=8.5, color=CIEMNY,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.5, alpha=0.9))
    a1.axvline(0, color=CIEMNY, linewidth=0.9)
    a1.text(0.004, -0.45, "prawdziwe b = 0", fontsize=8.5, color=CIEMNY)
    a1.set_yticks([1, 0], [opis[True].replace(" (", "\n("), opis[False]])
    a1.set_ylim(-0.55, 1.75)
    a1.set_xlabel("współczynnik A_NO (95% CI)")
    a1.set_title("Jedno powtórzenie", loc="left", fontsize=10.5)

    biny = np.arange(-0.36, 0.20, 0.02)
    for z in (True, False):
        pot = np.mean([w["WERDYKT"] == "POTWIERDZENIE" for w in W[z]])
        a2.hist(bs[z], bins=biny, color=kol[z], alpha=0.55 if z else 0.5, edgecolor="white", linewidth=0.8,
                label=f"{opis[z]}\nśr. b̂ {bs[z].mean():+.3f}; fałszywe POTWIERDZENIE {pot:.0%}")
    a2.axvline(0, color=CIEMNY, linewidth=0.9)
    a2.set_xlabel("b̂ współczynnika A_NO")
    a2.set_ylabel("liczba powtórzeń")
    a2.set_title(f"{cm.N_POWT} powtórzeń", loc="left", fontsize=10.5)
    a2.legend(frameon=True, facecolor="white", edgecolor="none", framealpha=0.9, fontsize=8.5, loc="upper right")
    a2.set_ylim(0, a2.get_ylim()[1] * 1.55)
    a2.set_xlim(-0.37, 0.27)
    for a in (a1, a2):
        a.spines[["top", "right"]].set_visible(False)
        a.grid(axis="x", alpha=0.25, linewidth=0.6)
    fig.suptitle("Test syntetyczny z zakłóceniem: A_NO bez wpływu na y (b = 0), ale skorelowane ze stanem tła "
                 "(corr ≈ 0,6)", fontsize=11.5, x=0.01, ha="left")
    fig.savefig(PLIK_B, dpi=200)
    print("\n".join(L))


if __name__ == "__main__":
    wykres_a()
    wykres_b()
    print(f"Zapisano: {PLIK_A}, {PLIK_B}, {PLIK_B_TXT}")
