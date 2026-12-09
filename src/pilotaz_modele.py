"""
pilotaz_modele.py — modele A i B pilotażu, walidacja „zostaw jedną burzę” i decyzja GO/NO-GO (§6, D015, D020).

Model A: y ~ energia_newell + anom_tlo + F107_81 + F107_t0 + sin/cos pory roku + sin/cos LT + h_sr_km
         + burza_po_burzy (+ wyraz wolny)
Model B: model A + A_NO.   OLS, bez standaryzacji, bez doboru zmiennych (D020).

Decyzja (wyłącznie §6 + D015):
  GO  ⇔  RMSE_B ≤ RMSE_A (LOSO, próba główna, tło −3…−1)
         ORAZ współczynnik A_NO < 0 przy tle −3…−1, −2…−1 i −5…−1 na próbie WSPÓLNEJ (D019).
  Współczynniki na pełnych próbach wariantów i 95% CI raportowane obok, bez wpływu na decyzję.
  Test permutacyjny (§5.5 pkt 2) nie jest liczony w pilotażu (D020).

Tryby:
  python src/pilotaz_modele.py                       # TYLKO test na danych syntetycznych (ziarno 20261209)
  python src/pilotaz_modele.py --dane-rzeczywiste    # modele na results/pilotaz_tabela.csv
                                                     # (uruchamiać WYŁĄCZNIE na polecenie autora)

Wybory spoza reguł:
  M1  LOSO-RMSE liczone wzorem e_i / (1 − h_ii) — dokładnie równe ponownemu dopasowaniu OLS bez burzy i
      (sprawdzane w teście syntetycznym pętlą);
  M2  „ujemny” = estymata punktowa < 0 (D015 nie wymaga istotności); remis RMSE_B = RMSE_A liczy się jako GO (≤).
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm

PLIK_TABELA = Path("results/pilotaz_tabela.csv")
PLIK_WYNIK_RZECZ = Path("results/pilotaz_modele_wynik.txt")
PLIK_WYNIK_SYNT = Path("results/pilotaz_modele_test_syntetyczny.txt")
ZIARNO = 20261209
OKNA = ("m3", "m2", "m5")
OPIS_OKNA = {"m3": "−3…−1", "m2": "−2…−1", "m5": "−5…−1"}
STALE_A = ["energia_newell", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt",
           "h_sr_km", "burza_po_burzy"]


def zmienne(okno: str, model: str, z_anom_tlo: bool = True) -> list[str]:
    z = ["energia_newell"] + ([f"anom_tlo_{okno}"] if z_anom_tlo else []) + STALE_A[1:]
    return z + (["A_NO"] if model == "B" else [])


def macierz(df: pd.DataFrame, kol: list[str]) -> np.ndarray:
    return sm.add_constant(df[kol].to_numpy(float), has_constant="add")


def loso_rmse(y: np.ndarray, X: np.ndarray) -> float:
    """RMSE walidacji „zostaw jedną burzę” dla OLS (M1: wzór z macierzy daszkowej)."""
    H = X @ np.linalg.pinv(X)
    e = y - H @ y
    return float(np.sqrt(np.mean((e / (1 - np.diag(H))) ** 2)))


def loso_rmse_petla(y: np.ndarray, X: np.ndarray) -> float:
    bl = []
    for i in range(len(y)):
        m = np.arange(len(y)) != i
        b, *_ = np.linalg.lstsq(X[m], y[m], rcond=None)
        bl.append(y[i] - X[i] @ b)
    return float(np.sqrt(np.mean(np.square(bl))))


def wsp_ano(df: pd.DataFrame, okno: str, z_anom_tlo: bool = True) -> tuple[float, float, float]:
    kol = zmienne(okno, "B", z_anom_tlo)
    fit = sm.OLS(df[f"y_{okno}"].to_numpy(float), macierz(df, kol)).fit()
    j = 1 + kol.index("A_NO")
    lo, hi = fit.conf_int(0.05)[j]
    return float(fit.params[j]), float(lo), float(hi)


def analiza(tab: pd.DataFrame, z_anom_tlo: bool = True) -> dict:
    gl = tab[tab["proba_glowna"]]
    ws = tab[tab["proba_wspolna"]]
    y = gl["y_m3"].to_numpy(float)
    r = {"n_glowna": len(gl), "n_wspolna": len(ws),
         "rmse_A": loso_rmse(y, macierz(gl, zmienne("m3", "A", z_anom_tlo))),
         "rmse_B": loso_rmse(y, macierz(gl, zmienne("m3", "B", z_anom_tlo)))}
    for k in OKNA:
        r[f"wsp_{k}"] = wsp_ano(ws, k, z_anom_tlo)
        pelna = tab[tab[f"proba_{k}"]]
        r[f"wsp_pelna_{k}"] = wsp_ano(pelna, k, z_anom_tlo) + (len(pelna),)
    r["B_nie_gorszy"] = r["rmse_B"] <= r["rmse_A"]
    r["znak_stabilny"] = all(r[f"wsp_{k}"][0] < 0 for k in OKNA)
    r["GO"] = r["B_nie_gorszy"] and r["znak_stabilny"]
    return r


def opis(r: dict, naglowek: str) -> list[str]:
    L = [naglowek,
         f"  próba główna n = {r['n_glowna']}, wspólna n = {r['n_wspolna']}",
         f"  LOSO-RMSE (tło −3…−1, próba główna): A = {r['rmse_A']:.5f}, B = {r['rmse_B']:.5f} → "
         f"B nie gorszy od A: {'TAK' if r['B_nie_gorszy'] else 'NIE'}",
         "  współczynnik A_NO (model B, OLS, 95% CI) — próba WSPÓLNA (decyzja):"]
    for k in OKNA:
        b, lo, hi = r[f"wsp_{k}"]
        L.append(f"    tło {OPIS_OKNA[k]}: {b:+.4f}  [{lo:+.4f}, {hi:+.4f}]")
    L.append(f"  znak ujemny we wszystkich trzech oknach: {'TAK' if r['znak_stabilny'] else 'NIE'}")
    L.append("  informacyjnie (bez wpływu na decyzję) — pełne próby wariantów:")
    for k in OKNA:
        b, lo, hi, n = r[f"wsp_pelna_{k}"]
        L.append(f"    tło {OPIS_OKNA[k]} (n = {n}): {b:+.4f}  [{lo:+.4f}, {hi:+.4f}]")
    L.append(f"  DECYZJA: {'GO' if r['GO'] else 'NO-GO'}")
    return L


# ------------------------------------------------------------------ dane syntetyczne
N_GLOWNA, N_WSPOLNA = 97, 95       # jak liczności z results/pilotaz_dane_kontrole.txt
PRAWDA = {"b0": 0.45, "energia_newell": 0.30 / 2.5e5, "anom_tlo": -0.8, "F107_81": 0.001, "F107_t0": 0.0005,
          "sin_rok": 0.03, "cos_rok": -0.02, "sin_lt": 0.02, "cos_lt": 0.01, "h_sr_km": 0.001,
          "burza_po_burzy": 0.05}
SD_SZUMU, SD_SZUMU_OKNA, SD_TLO, SD_TLO_OKNA, SD_ANO = 0.20, 0.05, 0.13, 0.03, 0.285   # SD_TLO wg anom_tlo z D022


def syntetyczne(rng: np.random.Generator, b_ano: float, r_ano_tlo: float = 0.0) -> pd.DataFrame:
    n = N_GLOWNA
    d = pd.DataFrame({"energia_newell": np.exp(rng.normal(np.log(4.6e5), 0.45, n)),
                      "F107_81": rng.uniform(80, 215, n)})
    d["F107_t0"] = d["F107_81"] * np.exp(rng.normal(0, 0.12, n))
    doy = rng.integers(1, 366, n)
    d["sin_rok"], d["cos_rok"] = np.sin(2 * np.pi * doy / 365.25), np.cos(2 * np.pi * doy / 365.25)
    lt = rng.uniform(0, 24, n)
    d["sin_lt"], d["cos_lt"] = np.sin(2 * np.pi * lt / 24), np.cos(2 * np.pi * lt / 24)
    d["h_sr_km"] = rng.uniform(355, 420, n)
    d["burza_po_burzy"] = (rng.random(n) < 0.29).astype(int)
    z_tlo, z_wl = rng.normal(size=n), rng.normal(size=n)
    tlo = -0.07 + SD_TLO * z_tlo
    d["A_NO"] = -0.04 + SD_ANO * (r_ano_tlo * z_tlo + np.sqrt(1 - r_ano_tlo ** 2) * z_wl)
    eps = rng.normal(0, SD_SZUMU, n)
    for k in OKNA:
        d[f"anom_tlo_{k}"] = tlo + rng.normal(0, SD_TLO_OKNA, n)
        y = PRAWDA["b0"] - PRAWDA["energia_newell"] * 4.6e5 + PRAWDA["anom_tlo"] * d[f"anom_tlo_{k}"] + b_ano * d["A_NO"]
        for c in STALE_A:
            y = y + PRAWDA[c] * (d[c] - (130 if c.startswith("F107") else 390 if c == "h_sr_km" else 0))
        d[f"y_{k}"] = y + eps + rng.normal(0, SD_SZUMU_OKNA, n)
    d["proba_glowna"] = True
    for k in OKNA:
        d[f"proba_{k}"] = True
    d.loc[N_WSPOLNA:, "proba_m5"] = False    # 2 burze bez pokrycia −5…−1, jak w danych
    d["proba_wspolna"] = d["proba_m3"] & d["proba_m2"] & d["proba_m5"]
    return d


SCENARIUSZE = [("1) prawdziwy współczynnik A_NO = −0,3", -0.3, 0.0, "GO"),
               ("2) prawdziwy współczynnik A_NO = 0", 0.0, 0.0, "NO-GO"),
               ("3) zakłócenie: corr(A_NO, anom_tlo) ≈ 0,6, y zależy od anom_tlo, prawdziwy wsp. A_NO = 0",
                0.0, 0.6, "NO-GO")]
N_POWTORZEN = 1000


def test_syntetyczny() -> None:
    L = ["PILOTAŻ — TEST src/pilotaz_modele.py NA DANYCH SYNTETYCZNYCH (dane rzeczywiste NIE użyte)",
         f"Ziarno {ZIARNO} (ten sam generator dla każdego scenariusza). n = {N_GLOWNA} (próba główna), "
         f"{N_WSPOLNA} (wspólna), jak w results/pilotaz_dane_kontrole.txt.",
         f"Prawdziwe współczynniki poza A_NO: anom_tlo {PRAWDA['anom_tlo']}, energia {PRAWDA['energia_newell']:.2e} "
         f"(0,30 na 2,5·10⁵), pozostałe małe; SD szumu y {SD_SZUMU} (+ {SD_SZUMU_OKNA} zależne od okna tła); "
         f"SD anom_tlo {SD_TLO} (+ {SD_TLO_OKNA} między oknami); SD A_NO {SD_ANO}.", ""]
    # M1: wzór LOSO = pętla
    d = syntetyczne(np.random.default_rng(ZIARNO), -0.3)
    X = macierz(d, zmienne("m3", "B"))
    roz = abs(loso_rmse(d["y_m3"].to_numpy(), X) - loso_rmse_petla(d["y_m3"].to_numpy(), X))
    L.append(f"Kontrola M1: |RMSE wzór − RMSE pętla| = {roz:.2e}\n")

    podsum = []
    for nazwa, b, r_ct, oczek in SCENARIUSZE:
        d = syntetyczne(np.random.default_rng(ZIARNO), b, r_ct)
        r_obs = np.corrcoef(d["A_NO"], d["anom_tlo_m3"])[0, 1]
        res = analiza(d)
        L += opis(res, f"=== Scenariusz {nazwa} ===")
        L.append(f"  prawdziwy wsp. A_NO {b:+.2f}; corr(A_NO, anom_tlo_m3) w próbie {r_obs:+.3f}; "
                 f"oczekiwana decyzja {oczek} → {'ZGODNA' if ('GO' if res['GO'] else 'NO-GO') == oczek else 'NIEZGODNA'}")
        wiersz = [nazwa.split(")")[0], b, res["wsp_m3"][0], res["rmse_A"], res["rmse_B"], "GO" if res["GO"] else "NO-GO"]
        if r_ct:
            res2 = analiza(d, z_anom_tlo=False)
            L += opis(res2, "  --- ten sam model BEZ anom_tlo (demonstracja zakłócenia) ---")
            wiersz2 = ["3 bez anom_tlo", b, res2["wsp_m3"][0], res2["rmse_A"], res2["rmse_B"],
                       "GO" if res2["GO"] else "NO-GO"]
        # częstość GO w powtórzeniach (informacyjnie)
        rng = np.random.default_rng([ZIARNO, int(r_ct * 10), int(-b * 10)])
        go, go_bez, wsp = 0, 0, []
        for _ in range(N_POWTORZEN):
            dd = syntetyczne(rng, b, r_ct)
            rr = analiza(dd)
            go += rr["GO"]
            wsp.append(rr["wsp_m3"][0])
            if r_ct:
                go_bez += analiza(dd, z_anom_tlo=False)["GO"]
        L.append(f"  informacyjnie, {N_POWTORZEN} powtórzeń: częstość GO {go / N_POWTORZEN:.3f}; "
                 f"średni wsp. A_NO (tło −3…−1) {np.mean(wsp):+.4f}, SD {np.std(wsp):.4f}"
                 + (f"; BEZ anom_tlo częstość GO {go_bez / N_POWTORZEN:.3f}" if r_ct else ""))
        L.append("")
        podsum.append(wiersz)
        if r_ct:
            podsum.append(wiersz2)

    L.append("=== PODSUMOWANIE (ziarno 20261209) ===")
    L.append("  scenariusz       | prawdziwy | odzyskany (tło −3…−1, wspólna) | RMSE A   | RMSE B   | decyzja")
    for s, b, w, ra, rb, dec in podsum:
        L.append(f"  {s:16s} | {b:+9.2f} | {w:+30.4f} | {ra:.5f} | {rb:.5f} | {dec}")
    PLIK_WYNIK_SYNT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK_SYNT}")


def dane_rzeczywiste() -> None:
    tab = pd.read_csv(PLIK_TABELA, parse_dates=["t0"])
    res = analiza(tab)
    L = opis(res, "PILOTAŻ — MODELE A i B NA DANYCH RZECZYWISTYCH (§6, D015, D019, D020)")
    PLIK_WYNIK_RZECZ.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK_RZECZ}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dane-rzeczywiste", action="store_true",
                    help="dopasuj modele na results/pilotaz_tabela.csv (tylko na polecenie autora)")
    if ap.parse_args().dane_rzeczywiste:
        dane_rzeczywiste()
    else:
        test_syntetyczny()
