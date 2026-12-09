"""
artykul_liczby_pochodne.py — derived numbers for the manuscript (no new model fitting).

Every value is either (a) simple arithmetic on numbers already reported in results/ (e.g. converting a coefficient
and an SD of A_NO into a percentage change of density), or (b) a descriptive statistic recomputed from a CSV table in
results/. Section (c) contains POST HOC descriptive statistics that were not part of any pre-specified analysis;
the manuscript labels them as such.

All inputs: results/*.csv. Output: results/artykul_liczby_pochodne.txt (read by paper/liczby.py).
Usage:  python src/artykul_liczby_pochodne.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

import sys
sys.path.insert(0, str(Path(__file__).parent))
import pilotaz_modele as pm  # noqa: E402
import potwierdzajacy_modele as cm  # noqa: E402

WYNIK = Path("results/artykul_liczby_pochodne.txt")


def proc(x: float) -> float:
    """Change in ln(rho) -> percent change of the density ratio."""
    return 100.0 * (np.exp(x) - 1.0)


def main() -> None:
    L = ["DERIVED NUMBERS FOR THE MANUSCRIPT (src/artykul_liczby_pochodne.py)",
         "Arithmetic on reported results and descriptive statistics from results/*.csv; no new model fits.", ""]

    # ---- (a) effect sizes per SD of A_NO -------------------------------------------------------------
    tc = pd.read_csv(cm.PLIK_TABELA, parse_dates=["t0"])
    rc = cm.analiza(tc)
    assert rc["WERDYKT"] == "NIEROZSTRZYGNIĘTE" and round(rc["glowny"]["b"], 4) == -0.0242
    g = rc["glowny"]
    gl = tc[tc["proba_glowna"]]
    sd_c = float(gl["A_NO"].std(ddof=1))
    tp = pd.read_csv(pm.PLIK_TABELA, parse_dates=["t0"])
    sd_p = float(tp.loc[tp["proba_glowna"], "A_NO"].std(ddof=1))
    rp = pm.analiza(tp)
    bp = rp["wsp_pelna_m3"][0]
    L += ["== (a) Effect size per one SD of A_NO (ln-density units and percent) ==",
          f"  SD A_NO, confirmatory main sample (n = {len(gl)}): {sd_c:.3f}",
          f"  SD A_NO, pilot main sample (n = {int(tp['proba_glowna'].sum())}): {sd_p:.3f}",
          f"  confirmatory b = {g['b']:+.4f}; b x SD = {g['b'] * sd_c:+.3f} ln = {proc(g['b'] * sd_c):+.1f}%",
          f"  confirmatory lower 90% bound {g['lo90']:+.4f}; x SD = {g['lo90'] * sd_c:+.3f} ln "
          f"= {proc(g['lo90'] * sd_c):+.1f}%",
          f"  confirmatory lower 95% bound {g['lo95']:+.4f}; x SD = {g['lo95'] * sd_c:+.3f} ln "
          f"= {proc(g['lo95'] * sd_c):+.1f}%",
          f"  confirmatory lower 90% bound x pilot SD = {g['lo90'] * sd_p:+.3f} ln = {proc(g['lo90'] * sd_p):+.1f}%",
          f"  refutation margin -0.10 x pilot SD = {-0.10 * sd_p:+.3f} ln = {proc(-0.10 * sd_p):+.1f}%; "
          f"x confirmatory SD = {-0.10 * sd_c:+.3f} ln = {proc(-0.10 * sd_c):+.1f}%",
          f"  pilot b (main sample) = {bp:+.4f}; x pilot SD = {bp * sd_p:+.3f} ln = {proc(bp * sd_p):+.1f}%",
          f"  ratio pilot b / confirmatory b = {bp / g['b']:.1f}",
          f"  pilot b outside confirmatory 95% CI: {not (g['lo95'] <= bp <= g['hi95'])}",
          f"  confirmatory LOSO-RMSE difference B - A = {rc['rmse_B'] - rc['rmse_A']:+.5f}", ""]

    # ---- (b) artefact diagnostics recomputed from stage tables -------------------------------------------
    a3 = pd.read_csv("results/anomalia_no_2002_2005.csv")
    d = a3[["A_NO_meas", "dni_od_poczatku_okresu"]].dropna()
    r3, p3 = stats.pearsonr(d["A_NO_meas"], d["dni_od_poczatku_okresu"])
    L += ["== (b) Artefact diagnostics (recomputed from results/*.csv) ==",
          f"  stage 3 (local regression, plan 5.3): Pearson r(A_NO MeasuredPower, day of TIMED yaw period) = {r3:.2f} "
          f"(p = {p3:.1g}, n = {len(d)})"]
    v3 = pd.read_csv("results/anomalia_no_v3_2002_2005.csv").dropna(subset=["A_NO_lnAp", "A_NO_splAp"])
    v4 = pd.read_csv("results/anomalia_no_v4_2002_2005.csv").dropna(subset=["A_NO_lnAp", "A_NO_splAp"])
    L += [f"  stage 3c: Pearson r(lnAp, splAp variants) = {v3['A_NO_lnAp'].corr(v3['A_NO_splAp']):.2f} (n = {len(v3)});"
          f" max |A_NO splAp| = {v3['A_NO_splAp'].abs().max():.1f}",
          f"  stage 3d: Pearson r(lnAp, splAp variants) = {v4['A_NO_lnAp'].corr(v4['A_NO_splAp']):.2f} (n = {len(v4)});"
          f" max |A_NO splAp| = {v4['A_NO_splAp'].abs().max():.1f}", ""]

    # ---- (c) POST HOC descriptive -------------------------------------------------------------------------
    pg = tp[tp["proba_glowna"]]
    rcd = gl["A_NO"].corr(gl["anom_tlo_m3"])
    rpd = pg["A_NO"].corr(pg["anom_tlo_m3"])
    L += ["== (c) POST HOC, descriptive (not pre-specified) ==",
          f"  Pearson r(A_NO, anom_tlo -3..-1): pilot main sample {rpd:.2f} (n = {len(pg)}); "
          f"confirmatory main sample {rcd:.2f} (n = {len(gl)})"]
    for c in cm.CYKLE if hasattr(cm, "CYKLE") else ():
        s = gl[gl["cykl"] == c]
        L.append(f"    cycle {c}: r = {s['A_NO'].corr(s['anom_tlo_m3']):.2f} (n = {len(s)})")
    L.append("")

    WYNIK.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
