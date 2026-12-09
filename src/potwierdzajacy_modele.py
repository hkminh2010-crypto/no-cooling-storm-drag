"""
potwierdzajacy_modele.py — test potwierdzający (D025): modele A i B, kryteria K1–K4, kategorie wyniku.

Tabela: results/potwierdzajacy_tabela.csv (src/potwierdzajacy_dane.py), burze z t₀ w 2006–2024.

Model A (D020 + D025 pkt 2–3):
    y ~ energia_newell + anom_tlo + F107_81 + F107_t0 + sin/cos pory roku + sin/cos LT + h_sr_km + burza_po_burzy
        + zmienne 0/1 kategorii satelity (CHAMP-Sutton, GRACE-A-Sutton, GRACE-A-TUD, GRACE-FO, Swarm;
          kategoria odniesienia = najliczniejsza w próbie) + wyraz wolny
Model B: model A + A_NO.   OLS, bez standaryzacji, bez doboru zmiennych.
W wariancie tła k (−3…−1 / −2…−1 / −5…−1) y i anom_tlo z tego samego okna (D019, D020).

Kryteria (plan §2, D025 pkt 5–6; próba główna, tło −3…−1, jeśli nie napisano inaczej):
  K1  współczynnik A_NO w modelu B < 0 (estymata punktowa, M2).
  K2  LOSO-RMSE_B < LOSO-RMSE_A (walidacja „zostaw jedną burzę”, wzór e_i/(1 − h_ii), M1).
  K3  jednostronny test permutacyjny współczynnika A_NO metodą Freedmana–Lane'a: y* = ŷ_A + reszty modelu A
      przetasowane między burzami, statystyka = współczynnik A_NO w modelu B dopasowanym do y*;
      p = (1 + #{b* ≤ b̂}) / (1 + 10 000); K3 ⇔ p < 0,05. Ziarno 20261209.
  K4  współczynnik A_NO < 0 w modelu B dopasowanym osobno w każdym cyklu (kolumna `cykl`: 2006–2019 / 2020–2024,
      I11). W modelu cyklu kategoria z < 5 burzami w tym cyklu jest łączona z kategorią odniesienia
      (= najliczniejsza w tym cyklu), tzn. nie dostaje własnej zmiennej 0/1.
  Dodatkowo (D025 pkt 6, bez wpływu na wynik): test z §5.5 pkt 2 — A_NO przetasowane między burzami (te same
  10 000 permutacji), statystyka = poprawa LOSO-RMSE (A − B); p = (1 + #{d* ≥ d}) / (1 + 10 000).

Wynik (D025 pkt 7):
  POTWIERDZENIE      ⇔ K1 ∧ K2 ∧ K3 ∧ K4;
  OBALENIE           ⇔ dolna granica 90% CI (dwustronnego, t-Studenta, OLS) współczynnika A_NO > −0,10;
  NIEROZSTRZYGNIĘTE  — wszystko inne. (Jeśli zaszłyby oba naraz, skrypt zgłasza błąd zamiast werdyktu.)

Wybory interpretacyjne (zgodne z symulacją results/d025_kategorie_symulacja_v3.txt, na której oparto D025):
  P1  K1, K2, K3 i OBALENIE liczone na próbie głównej z tłem −3…−1 (D019: kryterium RMSE na próbie głównej).
      Współczynniki dla trzech okien tła na próbie WSPÓLNEJ (D019) są raportowane obok, bez wpływu na werdykt.
  P2  K2: „mniejszy błąd” (plan §2) = nierówność ostra.
  P3  Modele cyklów (K4) na próbie głównej z tłem −3…−1.
  P4  Brak zmiennej cyklu w modelu głównym (jak w symulacji v3; D025 jej nie dodaje).

Tryby:
  python src/potwierdzajacy_modele.py                     # TYLKO test syntetyczny na strukturze tabeli:
                                                          # kolumny y_* z tabeli są usuwane zaraz po wczytaniu
  python src/potwierdzajacy_modele.py --dane-rzeczywiste  # test potwierdzający na prawdziwym y
                                                          # (WYŁĄCZNIE na polecenie autora)
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

PLIK_TABELA = Path("results/potwierdzajacy_tabela.csv")
PLIK_WYNIK_RZECZ = Path("results/potwierdzajacy_modele_wynik.txt")
PLIK_WYNIK_SYNT = Path("results/potwierdzajacy_modele_test_syntetyczny.txt")
ZIARNO = 20261209
N_PERM = 10_000
PROG_OBA = -0.10
MIN_KAT = 5
OKNA = ("m3", "m2", "m5")
OPIS_OKNA = {"m3": "−3…−1", "m2": "−2…−1", "m5": "−5…−1"}
STALE_A = ["energia_newell", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt",
           "h_sr_km", "burza_po_burzy"]
CYKLE = ("2006–2019", "2020–2024")


# ------------------------------------------------------------------ macierze i modele
def zmienne(okno: str, z_anom_tlo: bool = True) -> list[str]:
    return ["energia_newell"] + ([f"anom_tlo_{okno}"] if z_anom_tlo else []) + STALE_A[1:]


def kategorie_0_1(df: pd.DataFrame, min_kat: int = 0) -> tuple[np.ndarray, list[str], str]:
    """Zmienne 0/1 kategorii; odniesienie = najliczniejsza; kategorie z < min_kat burzami łączone z odniesieniem."""
    licz = df["kategoria"].value_counts()
    ref = licz.index[0]
    kol = sorted(k for k in licz.index if k != ref and licz[k] >= min_kat)
    D = np.column_stack([(df["kategoria"] == k).to_numpy(float) for k in kol]) if kol else np.empty((len(df), 0))
    return D, kol, ref


def macierz_A(df: pd.DataFrame, okno: str, min_kat: int = 0, z_anom_tlo: bool = True) -> np.ndarray:
    D, _, _ = kategorie_0_1(df, min_kat)
    X = np.column_stack([np.ones(len(df)), df[zmienne(okno, z_anom_tlo)].to_numpy(float), D])
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise RuntimeError(f"macierz modelu A nie ma pełnego rzędu (okno {okno}, n = {len(df)})")
    return X


def ols_ano(y: np.ndarray, XA: np.ndarray, a: np.ndarray) -> dict:
    """Model B = [XA, A_NO]: współczynnik A_NO, SE, 90% i 95% CI (statsmodels OLS)."""
    fit = sm.OLS(y, np.column_stack([XA, a])).fit()
    j = XA.shape[1]
    lo90, hi90 = fit.conf_int(0.10)[j]
    lo95, hi95 = fit.conf_int(0.05)[j]
    return {"b": float(fit.params[j]), "se": float(fit.bse[j]), "df": float(fit.df_resid),
            "lo90": float(lo90), "hi90": float(hi90), "lo95": float(lo95), "hi95": float(hi95), "n": len(y)}


def loso_rmse(y: np.ndarray, X: np.ndarray) -> float:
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


def permutacje(n: int) -> np.ndarray:
    rng = np.random.default_rng(ZIARNO)
    return rng.permuted(np.tile(np.arange(n)[:, None], (1, N_PERM)), axis=0)


def testy_permutacyjne(y: np.ndarray, XA: np.ndarray, a: np.ndarray, perm: np.ndarray) -> dict:
    """Freedman–Lane (K3) i test z §5.5 pkt 2 (poprawa LOSO-RMSE przy tasowaniu A_NO)."""
    HA = XA @ np.linalg.pinv(XA)
    M = np.eye(len(y)) - HA
    hA = np.diag(HA)
    eA = M @ y
    ra = M @ a
    rr = ra @ ra
    bhat = (ra @ y) / rr
    # Freedman–Lane: y* = ŷ_A + eA[perm]; M ŷ_A = 0, więc b* = ra·(M eA[perm]) / rr = ra·eA[perm] / rr
    b_fl = (ra @ eA[perm]) / rr
    p_fl = (1 + np.sum(b_fl <= bhat + 1e-12)) / (1 + N_PERM)
    # §5.5: tasowanie A_NO, statystyka = RMSE_A − RMSE_B (LOSO)
    R = M @ np.column_stack([a, a[perm]])
    rrs = np.sum(R ** 2, axis=0)
    bb = (R.T @ y) / rrs
    hB = hA[:, None] + R ** 2 / rrs
    rmseA = np.sqrt(np.mean((eA / (1 - hA)) ** 2))
    rmseB = np.sqrt(np.mean(((eA[:, None] - R * bb) / (1 - hB)) ** 2, axis=0))
    d = rmseA - rmseB
    p_55 = (1 + np.sum(d[1:] >= d[0] - 1e-12)) / (1 + N_PERM)
    return {"b_fl_kontrola": float(bhat), "p_fl": float(p_fl), "p_55": float(p_55),
            "rmse_A_wektor": float(rmseA), "rmse_B_wektor": float(rmseB[0])}


def analiza(tab: pd.DataFrame, z_anom_tlo: bool = True, perm: np.ndarray | None = None) -> dict:
    gl = tab[tab["proba_glowna"]].reset_index(drop=True)
    ws = tab[tab["proba_wspolna"]].reset_index(drop=True)
    y = gl["y_m3"].to_numpy(float)
    a = gl["A_NO"].to_numpy(float)
    XA = macierz_A(gl, "m3", z_anom_tlo=z_anom_tlo)
    XB = np.column_stack([XA, a])
    _, kol, ref = kategorie_0_1(gl)
    r = {"n_glowna": len(gl), "n_wspolna": len(ws), "kat_ref": ref, "kat_kol": kol,
         "glowny": ols_ano(y, XA, a),
         "rmse_A": loso_rmse(y, XA), "rmse_B": loso_rmse(y, XB)}
    for k in OKNA:
        r[f"wsp_{k}"] = ols_ano(ws[f"y_{k}"].to_numpy(float), macierz_A(ws, k, z_anom_tlo=z_anom_tlo),
                                ws["A_NO"].to_numpy(float))
    for c in CYKLE:
        dc = gl[gl["cykl"] == c].reset_index(drop=True)
        _, kc, rc = kategorie_0_1(dc, MIN_KAT)
        polaczone = sorted(set(dc["kategoria"]) - set(kc) - {rc})
        r[f"cykl_{c}"] = ols_ano(dc["y_m3"].to_numpy(float), macierz_A(dc, "m3", MIN_KAT, z_anom_tlo),
                                 dc["A_NO"].to_numpy(float)) | {"ref": rc, "kol": kc, "polaczone": polaczone,
                                                               "licz": dc["kategoria"].value_counts().to_dict()}
    if perm is None:
        perm = permutacje(len(gl))
    r |= testy_permutacyjne(y, XA, a, perm)
    r["K1"] = r["glowny"]["b"] < 0
    r["K2"] = r["rmse_B"] < r["rmse_A"]
    r["K3"] = r["p_fl"] < 0.05
    r["K4"] = all(r[f"cykl_{c}"]["b"] < 0 for c in CYKLE)
    pot = r["K1"] and r["K2"] and r["K3"] and r["K4"]
    oba = r["glowny"]["lo90"] > PROG_OBA
    if pot and oba:
        raise RuntimeError("POTWIERDZENIE i OBALENIE naraz — kategorie D025 pkt 7 nie są rozłączne w tym przypadku")
    r["WERDYKT"] = "POTWIERDZENIE" if pot else "OBALENIE" if oba else "NIEROZSTRZYGNIĘTE"
    return r


def tak(x: bool) -> str:
    return "TAK" if x else "NIE"


def raport(r: dict) -> list[str]:
    g = r["glowny"]
    L = [f"a) WERDYKT: {r['WERDYKT']}", "",
         "b) Kryteria",
         f"  K1  współczynnik A_NO (model B, próba główna n = {g['n']}, tło −3…−1): {g['b']:+.4f}  (SE {g['se']:.4f})",
         f"        90% CI [{g['lo90']:+.4f}, {g['hi90']:+.4f}]   95% CI [{g['lo95']:+.4f}, {g['hi95']:+.4f}]"
         f"   → ujemny: {tak(r['K1'])}",
         f"      trzy okna tła, próba WSPÓLNA (n = {r['n_wspolna']}; informacyjnie):"]
    for k in OKNA:
        w = r[f"wsp_{k}"]
        L.append(f"        tło {OPIS_OKNA[k]}: {w['b']:+.4f}   90% CI [{w['lo90']:+.4f}, {w['hi90']:+.4f}]"
                 f"   95% CI [{w['lo95']:+.4f}, {w['hi95']:+.4f}]")
    L += [f"      OBALENIE (dolna gr. 90% CI > {PROG_OBA:+.2f}): {tak(g['lo90'] > PROG_OBA)}",
          f"  K2  LOSO-RMSE: A = {r['rmse_A']:.5f}, B = {r['rmse_B']:.5f}   → B < A: {tak(r['K2'])}",
          f"  K3  Freedman–Lane, jednostronnie, {N_PERM} permutacji: p = {r['p_fl']:.4f}   → p < 0,05: {tak(r['K3'])}",
          "  K4  znak współczynnika A_NO w każdym cyklu (model B osobno, tło −3…−1):"]
    for c in CYKLE:
        w = r[f"cykl_{c}"]
        pol = f"; połączone z odniesieniem (< {MIN_KAT} burz): {', '.join(w['polaczone'])}" if w["polaczone"] else ""
        L.append(f"        {c} (n = {w['n']}, odniesienie {w['ref']}{pol}): {w['b']:+.4f}"
                 f"   95% CI [{w['lo95']:+.4f}, {w['hi95']:+.4f}]   → {'ujemny' if w['b'] < 0 else 'nieujemny'}")
    L += [f"      → ujemny w obu cyklach: {tak(r['K4'])}", "",
          f"c) Test z §5.5 pkt 2 (tasowanie A_NO, poprawa LOSO-RMSE, {N_PERM} permutacji): p = {r['p_55']:.4f}"]
    return L


# ------------------------------------------------------------------ test syntetyczny
PRAWDA = {"stala": 0.45, "energia_newell": 0.30 / 2.5e5, "anom_tlo": -0.8, "F107_81": 0.001, "F107_t0": 0.0005,
          "sin_rok": 0.03, "cos_rok": -0.02, "sin_lt": 0.02, "cos_lt": 0.01, "h_sr_km": 0.001,
          "burza_po_burzy": 0.05}
PRZES_KAT = {"CHAMP-Sutton": 0.08, "GRACE-A-Sutton": -0.06, "GRACE-A-TUD": -0.03, "GRACE-FO": 0.0, "Swarm": 0.05}
SD_SZUMU, SD_SZUMU_OKNA = 0.20, 0.05
SCENARIUSZE = [("1) b = 0", 0.0, None, "OBALENIE lub NIEROZSTRZYGNIĘTE (v3: P(POTW.) = 0,05)"),
               ("2) b = −0,10", -0.10, None, "zwykle NIEROZSTRZYGNIĘTE lub POTWIERDZENIE (v3: 0,51 / 0,44)"),
               ("3) b = −0,20", -0.20, None, "POTWIERDZENIE (v3: 0,90)"),
               ("4) zakłócenie, b = 0", 0.0, 0.6, "nie POTWIERDZENIE")]
N_POWT = 200


def wczytaj_strukture() -> pd.DataFrame:
    """Tabela BEZ kolumn wyniku: y_*, tlo_*, rho_maks_burza usuwane od razu (bezpiecznik trybu syntetycznego)."""
    tab = pd.read_csv(PLIK_TABELA, parse_dates=["t0"])
    usun = [c for c in tab.columns if c.startswith(("y_", "tlo_", "rho_maks"))]
    return tab.drop(columns=usun)


def syntetyczne(st: pd.DataFrame, rng: np.random.Generator, b: float, r_zakl: float | None) -> pd.DataFrame:
    d = st.copy()
    n = len(d)
    if r_zakl is not None:
        # A_NO syntetyczne, skorelowane z anom_tlo_m3 (współczynnik korelacji r_zakl); y zależy od anom_tlo
        z_t = (d["anom_tlo_m3"] - d["anom_tlo_m3"].mean()) / d["anom_tlo_m3"].std()
        sd_a = d["A_NO"].std()
        d["A_NO"] = d["A_NO"].mean() + sd_a * (r_zakl * z_t + np.sqrt(1 - r_zakl ** 2) * rng.normal(size=n))
    eps = rng.normal(0, SD_SZUMU, n)
    baza = PRAWDA["stala"] + d["kategoria"].map(PRZES_KAT).to_numpy() + b * d["A_NO"].to_numpy()
    for c in STALE_A:
        x = d[c].to_numpy(float)
        baza = baza + PRAWDA[c] * (x - np.nanmean(x))
    for k in OKNA:
        d[f"y_{k}"] = baza + PRAWDA["anom_tlo"] * d[f"anom_tlo_{k}"].to_numpy(float) + eps \
            + rng.normal(0, SD_SZUMU_OKNA, n)
    return d


def test_syntetyczny() -> None:
    st = wczytaj_strukture()
    gl = st[st["proba_glowna"]]
    perm = permutacje(len(gl))
    L = ["TEST POTWIERDZAJĄCY (D025) — TEST src/potwierdzajacy_modele.py NA DANYCH SYNTETYCZNYCH",
         f"Struktura z {PLIK_TABELA}: te same burze, kategorie satelitów, cykle, zmienne modelu A i A_NO;",
         "kolumny y_*, tlo_*, rho_maks_burza usunięte przy wczytaniu — y jest w całości syntetyczne.",
         f"Ziarno {ZIARNO} (generator y: default_rng([{ZIARNO}, nr scenariusza]); permutacje: default_rng({ZIARNO})).",
         f"Próba główna n = {len(gl)}, wspólna n = {int(st['proba_wspolna'].sum())}.",
         f"Prawdziwe współczynniki: anom_tlo {PRAWDA['anom_tlo']}, energia {PRAWDA['energia_newell']:.2e}, "
         "pozostałe małe (jak w pilotażu);",
         f"przesunięcia kategorii {PRZES_KAT}; SD szumu y {SD_SZUMU} (+ {SD_SZUMU_OKNA} zależne od okna tła).",
         "Scenariusz 4: A_NO zastąpione syntetycznym, corr(A_NO, anom_tlo_m3) ≈ 0,6; prawdziwy b = 0.", ""]

    d = syntetyczne(st, np.random.default_rng([ZIARNO, 0]), -0.20, None)
    g = d[d["proba_glowna"]].reset_index(drop=True)
    XB = np.column_stack([macierz_A(g, "m3"), g["A_NO"].to_numpy(float)])
    roz = abs(loso_rmse(g["y_m3"].to_numpy(), XB) - loso_rmse_petla(g["y_m3"].to_numpy(), XB))
    L.append(f"Kontrola M1: |LOSO-RMSE wzór − pętla| = {roz:.2e}")
    r = analiza(d, perm=perm)
    L.append(f"Kontrola zgodności: |b̂ statsmodels − b̂ FWL| = {abs(r['glowny']['b'] - r['b_fl_kontrola']):.2e}; "
             f"|RMSE wzór − wektor| A {abs(r['rmse_A'] - r['rmse_A_wektor']):.2e}, "
             f"B {abs(r['rmse_B'] - r['rmse_B_wektor']):.2e}")
    L.append("")

    podsum = []
    for i, (nazwa, b, r_zakl, oczek) in enumerate(SCENARIUSZE, start=1):
        d = syntetyczne(st, np.random.default_rng([ZIARNO, i]), b, r_zakl)
        r = analiza(d, perm=perm)
        L.append(f"=== Scenariusz {nazwa} (oczekiwane: {oczek}) ===")
        if r_zakl is not None:
            dg = d[d["proba_glowna"]]
            L.append(f"  corr(A_NO, anom_tlo_m3) w próbie głównej: {np.corrcoef(dg['A_NO'], dg['anom_tlo_m3'])[0, 1]:+.3f}")
        L += ["  " + x for x in raport(r)]
        podsum.append((nazwa, b, r))
        if r_zakl is not None:
            r2 = analiza(d, z_anom_tlo=False, perm=perm)
            L.append("  --- demonstracja: ten sam y, model BEZ anom_tlo ---")
            L.append(f"  współczynnik A_NO {r2['glowny']['b']:+.4f}  95% CI [{r2['glowny']['lo95']:+.4f}, "
                     f"{r2['glowny']['hi95']:+.4f}], p FL {r2['p_fl']:.4f} → {r2['WERDYKT']}")
            podsum.append(("4b) bez anom_tlo (demonstracja)", b, r2))
        # częstości w powtórzeniach (informacyjnie; te same permutacje)
        rng = np.random.default_rng([ZIARNO, i, 1])
        W = [analiza(syntetyczne(st, rng, b, r_zakl), perm=perm) for _ in range(N_POWT)]
        bs = np.array([w["glowny"]["b"] for w in W])
        cz = {k: np.mean([w["WERDYKT"] == k for w in W]) for k in ("POTWIERDZENIE", "OBALENIE", "NIEROZSTRZYGNIĘTE")}
        L.append(f"  informacyjnie, {N_POWT} powtórzeń: śr. b̂ {bs.mean():+.4f} (SD {bs.std(ddof=1):.4f}); "
                 f"pokrycie 95% CI {np.mean([w['glowny']['lo95'] <= b <= w['glowny']['hi95'] for w in W]):.3f}; "
                 f"K3 {np.mean([w['K3'] for w in W]):.3f}; "
                 + ", ".join(f"{k} {v:.3f}" for k, v in cz.items()))
        L.append("")

    L += ["=== PODSUMOWANIE (ziarno 20261209) ===",
          "  scenariusz                         | prawdziwy b | odzyskany b̂ [95% CI]          | b̂ cykle (06–19 / 20–24) "
          "| RMSE A / B        | p FL   | p §5.5 | werdykt"]
    for nazwa, b, r in podsum:
        g = r["glowny"]
        L.append(f"  {nazwa:34s} | {b:+11.2f} | {g['b']:+.4f} [{g['lo95']:+.4f}, {g['hi95']:+.4f}] | "
                 f"{r['cykl_' + CYKLE[0]]['b']:+.4f} / {r['cykl_' + CYKLE[1]]['b']:+.4f}       | "
                 f"{r['rmse_A']:.4f} / {r['rmse_B']:.4f} | {r['p_fl']:.4f} | {r['p_55']:.4f} | {r['WERDYKT']}")
    PLIK_WYNIK_SYNT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK_SYNT}")


def dane_rzeczywiste() -> None:
    tab = pd.read_csv(PLIK_TABELA, parse_dates=["t0"])
    r = analiza(tab)
    L = ["TEST POTWIERDZAJĄCY (D025) — DANE RZECZYWISTE 2006–2024", ""] + raport(r)
    PLIK_WYNIK_RZECZ.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK_RZECZ}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--dane-rzeczywiste", action="store_true",
                    help="test potwierdzający na prawdziwym y z results/potwierdzajacy_tabela.csv "
                         "(tylko na polecenie autora)")
    if ap.parse_args().dane_rzeczywiste:
        dane_rzeczywiste()
    else:
        test_syntetyczny()
