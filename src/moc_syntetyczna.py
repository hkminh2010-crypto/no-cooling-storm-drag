"""
moc_syntetyczna.py — analiza mocy testu potwierdzającego (burze 2006–2024, D012) na danych SYNTETYCZNYCH.

Dla prawdziwego współczynnika A_NO = −0,20 i −0,10 (oraz 0 jako kontrola fałszywych trafień) i n = 50, 100, 150,
200, 300 burz liczy prawdopodobieństwo spełnienia każdego z 4 kryteriów z §2 planu osobno i wszystkich razem.
Dane rzeczywiste 2006–2024 NIE są używane (nie liczę y ani A_NO dla 2006–2024). Z pilotażu biorę wyłącznie
rozkład zmiennych objaśniających i rozrzut reszt (próba główna, n = 97, tło −3…−1).

Generator (jedna symulowana próba):
  G1  wiersze (zmienne modelu A + A_NO) losowane ze zwracaniem z próby głównej pilotażu
      (results/pilotaz_tabela.csv, proba_glowna) — zachowuje rozkłady i korelacje zmiennych, w tym A_NO;
  G2  y = X_A·β_A + b·A_NO + ε,  ε ~ N(0, σ²); β_A i σ z OLS modelu B na próbie głównej pilotażu
      (σ = √(SSE/df) = 0,1974). Wartości β_A nie wpływają na wynik (OLS jest niezmienniczy względem nich);
      b = −0,20 / −0,10 / 0 (kontrola).
  G3  ziarno 20261209: generator dla (n, powtórzenie) = default_rng([20261209, n, powtórzenie]), ten sam dla
      każdego b (wspólne liczby losowe), więc różnice między b nie wynikają z innych losowań.

Kryteria (§2 planu), model A i B jak w pilotażu (D020, tło −3…−1, OLS bez standaryzacji):
  K1  współczynnik A_NO w modelu B (OLS, cała próba) < 0;
  K2  LOSO-RMSE_B < LOSO-RMSE_A (ściśle „mniejszy”, jak w §2; wzór M1 z pilotażu);
  K3  test permutacyjny: 1000 przetasowań A_NO między burzami (§5.5 pkt 2), statystyka = poprawa LOSO-RMSE
      (RMSE_A − RMSE_B), p = (1 + #{perm ≥ obs}) / (1 + 1000), K3 ⇔ p < 0,05;
  K4  znak efektu powtarza się między cyklami: współczynnik A_NO w modelu B dopasowanym osobno na „cyklu 1”
      i osobno na „cyklu 2” jest ujemny w obu.

Wybory spoza reguł (do akceptacji autora; NIE są wpisami w rejestrze decyzji):
  P1  K4 operacjonalizuję jako „ujemny współczynnik przy dopasowaniu na każdym cyklu osobno” (trening na cyklu X
      wyznacza znak, sprawdzany na cyklu Y przez jego własne dopasowanie). Informacyjnie liczę też K4b:
      model B wytrenowany na jednym cyklu ma mniejszy RMSE na drugim cyklu niż model A wytrenowany tak samo,
      w obu kierunkach. Kolumna „wszystkie” używa K4.
  P2  Podział na cykle nie jest ustalony (zależy od inwentaryzacji i decyzji autora). Wariant główny 50/50;
      wariant 30/70 (ok. udział burz z lat 2020–2024 w katalogu 2006–2024: 85/293) — dla K4 i „wszystkie”.
      Burze są w symulacji wymienialne, więc „cykl 1” = pierwsze ⌊f·n⌋ wierszy.
  P3  Wszystkie burze z tego samego rozkładu co pilotaż (CHAMP 2002–2005): bez różnic między cyklami, satelitami
      i zbiorami gęstości, bez innego rozkładu F10.7 w latach 2006–2024. To założenie optymistyczne.
  P4  1000 powtórzeń na (n, b); błąd Monte Carlo prawdopodobieństwa ≤ 1,6 pp (SE przy p = 0,5).

Użycie:  python src/moc_syntetyczna.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from pilotaz_modele import PLIK_TABELA, macierz, zmienne  # noqa: E402

ZIARNO = 20261209
N_LISTA = (50, 100, 150, 200, 300)
B_LISTA = (-0.20, -0.10, 0.0)
N_PERM = 1000
N_POWT = 1000
PODZIALY = (0.5, 0.3)
PLIK_WYNIK = Path("results/moc_syntetyczna.txt")
PLIK_CSV = Path("results/moc_syntetyczna.csv")


def pilotaz():
    tab = pd.read_csv(PLIK_TABELA)
    gl = tab[tab["proba_glowna"]].reset_index(drop=True)
    XA = macierz(gl, zmienne("m3", "A"))
    a = gl["A_NO"].to_numpy(float)
    y = gl["y_m3"].to_numpy(float)
    XB = np.column_stack([XA, a])
    beta, *_ = np.linalg.lstsq(XB, y, rcond=None)
    sigma = float(np.sqrt(np.sum((y - XB @ beta) ** 2) / (len(y) - XB.shape[1])))
    return XA, a, beta[:-1], sigma


def rozklad_A(X: np.ndarray):
    """Macierz M_A = I − H_A i przekątna H_A."""
    H = X @ np.linalg.pinv(X)
    return np.eye(len(X)) - H, np.diag(H).copy()


def wsp_B(X: np.ndarray, a: np.ndarray, y: np.ndarray) -> float:
    """Współczynnik A_NO w modelu B (twierdzenie Frischa–Waugha–Lovella)."""
    M, _ = rozklad_A(X)
    r = M @ a
    return float(r @ y / (r @ r))


def rmse_poza(Xtr, atr, ytr, Xte, ate, yte) -> tuple[float, float]:
    """RMSE na zbiorze testowym modeli A i B wytrenowanych na zbiorze treningowym."""
    bA, *_ = np.linalg.lstsq(Xtr, ytr, rcond=None)
    bB, *_ = np.linalg.lstsq(np.column_stack([Xtr, atr]), ytr, rcond=None)
    eA = yte - Xte @ bA
    eB = yte - np.column_stack([Xte, ate]) @ bB
    return float(np.sqrt(np.mean(eA ** 2))), float(np.sqrt(np.mean(eB ** 2)))


def jedna_proba(rng, XA0, a0, betaA, sigma, n, b) -> dict:
    idx = rng.integers(0, len(a0), n)
    eps = rng.normal(0, sigma, n)
    perm = np.argsort(rng.random((n, N_PERM)), axis=0)      # 1000 przetasowań (kolumny)
    X, a = XA0[idx], a0[idx]
    y = X @ betaA + b * a + eps

    M, hA = rozklad_A(X)
    ok = hA < 1 - 1e-10
    eA = M @ y
    rmseA = np.sqrt(np.mean((eA / (1 - hA)) ** 2))

    def rmseB(R):                                            # R: n × k reszt A_NO po X_A
        rr = np.sum(R ** 2, axis=0)
        bb = (R.T @ y) / rr
        E = eA[:, None] - R * bb
        H = hA[:, None] + R ** 2 / rr
        return np.sqrt(np.mean((E / (1 - H)) ** 2, axis=0)), bb

    rB, bhat = rmseB((M @ a)[:, None])
    rB, bhat = float(rB[0]), float(bhat[0])
    rP, _ = rmseB(M @ a[perm])
    d_obs, d_perm = rmseA - rB, rmseA - rP
    p = (1 + np.sum(d_perm >= d_obs - 1e-12)) / (1 + N_PERM)

    w = {"K1": bhat < 0, "K2": rB < rmseA, "K3": p < 0.05, "b_hat": bhat, "p": p, "lewar_ok": bool(ok.all())}
    for f in PODZIALY:
        n1 = int(np.floor(f * n))
        c1, c2 = slice(0, n1), slice(n1, n)
        b1, b2 = wsp_B(X[c1], a[c1], y[c1]), wsp_B(X[c2], a[c2], y[c2])
        w[f"K4_{f}"] = (b1 < 0) and (b2 < 0)
        a12, b12 = rmse_poza(X[c1], a[c1], y[c1], X[c2], a[c2], y[c2])
        a21, b21 = rmse_poza(X[c2], a[c2], y[c2], X[c1], a[c1], y[c1])
        w[f"K4b_{f}"] = (b12 < a12) and (b21 < a21)
    return w


def main() -> None:
    XA0, a0, betaA, sigma = pilotaz()
    wiersze = []
    for b in B_LISTA:
        for n in N_LISTA:
            W = [jedna_proba(np.random.default_rng([ZIARNO, n, i]), XA0, a0, betaA, sigma, n, b)
                 for i in range(N_POWT)]
            d = pd.DataFrame(W)
            r = {"b": b, "n": n, "K1": d.K1.mean(), "K2": d.K2.mean(), "K3": d.K3.mean(),
                 "sr_b_hat": d.b_hat.mean(), "sd_b_hat": d.b_hat.std(), "lewar_ok": d.lewar_ok.mean()}
            for f in PODZIALY:
                r[f"K4_{f}"] = d[f"K4_{f}"].mean()
                r[f"K4b_{f}"] = d[f"K4b_{f}"].mean()
                r[f"wszystkie_{f}"] = (d.K1 & d.K2 & d.K3 & d[f"K4_{f}"]).mean()
                r[f"wszystkie_K4b_{f}"] = (d.K1 & d.K2 & d.K3 & d[f"K4b_{f}"]).mean()
            wiersze.append(r)
            print(f"b={b:+.2f} n={n}: K1 {r['K1']:.3f} K2 {r['K2']:.3f} K3 {r['K3']:.3f} "
                  f"K4 {r['K4_0.5']:.3f} wszystkie {r['wszystkie_0.5']:.3f}", flush=True)
    wyn = pd.DataFrame(wiersze)
    wyn.to_csv(PLIK_CSV, index=False, float_format="%.4f")

    def pr(x):
        return f"{x:6.3f}"

    L = ["ANALIZA MOCY NA DANYCH SYNTETYCZNYCH — kryteria §2 planu (test potwierdzający 2006–2024, D012)",
         "Dane rzeczywiste 2006–2024 NIE użyte (y i A_NO dla 2006–2024 nie liczone).",
         f"Generator: wiersze zmiennych modelu A + A_NO losowane ze zwracaniem z próby głównej pilotażu (n = {len(a0)},",
         f"tło −3…−1); y = X_A·β_A + b·A_NO + ε, ε ~ N(0, σ), σ = {sigma:.4f} (OLS modelu B w pilotażu).",
         f"SD A_NO w pilotażu {a0.std(ddof=1):.3f}: b = −0,20 to −{0.20 * a0.std(ddof=1):.3f} ln przy +1 SD A_NO;"
         f" b = −0,10 to −{0.10 * a0.std(ddof=1):.3f} (σ reszt {sigma:.3f}).",
         f"Test permutacyjny: {N_PERM} przetasowań A_NO, statystyka RMSE_A − RMSE_B (LOSO), p = (1+#≥)/(1+{N_PERM}).",
         f"Ziarno {ZIARNO}; {N_POWT} powtórzeń na (n, b); generator (n, powtórzenie) wspólny dla wszystkich b.",
         f"Błąd Monte Carlo: SE ≤ {0.5 / np.sqrt(N_POWT):.3f}.",
         "",
         "K1: wsp. A_NO < 0   K2: LOSO-RMSE_B < RMSE_A   K3: p_perm < 0,05",
         "K4: wsp. A_NO < 0 w modelu B dopasowanym osobno na każdym z dwóch „cykli” (P1)",
         "Wszystkie: K1 ∧ K2 ∧ K3 ∧ K4 (w tej samej symulowanej próbie)", ""]
    for f in PODZIALY:
        L.append(f"=== Podział na cykle {round(f * 100)}/{round((1 - f) * 100)}"
                 + (" (wariant główny)" if f == 0.5 else " (wrażliwość; K1–K3 nie zależą od podziału)") + " ===")
        L.append("     b      n  |   K1     K2     K3     K4   | wszystkie | K4b (inf.)  wszystkie z K4b")
        for _, r in wyn.iterrows():
            L.append(f"  {r.b:+.2f}  {int(r.n):4d}  | {pr(r.K1)} {pr(r.K2)} {pr(r.K3)} {pr(r[f'K4_{f}'])} |"
                     f"  {pr(r[f'wszystkie_{f}'])}   |  {pr(r[f'K4b_{f}'])}      {pr(r[f'wszystkie_K4b_{f}'])}")
        L.append("")
    L.append("Odzyskany współczynnik A_NO (cała próba, model B): średnia i SD po powtórzeniach")
    for _, r in wyn.iterrows():
        L.append(f"  b {r.b:+.2f}, n {int(r.n):3d}: {r.sr_b_hat:+.4f}  SD {r.sd_b_hat:.4f}")
    L += ["", "Uwagi:",
          "  b = 0 to kontrola: K1 ≈ 0,5 i K3 ≈ 0,05 oznaczają poprawną kalibrację; „wszystkie” przy b = 0 to",
          "  częstość fałszywego potwierdzenia H₁.",
          "  Założenia optymistyczne (P3): brak różnic między cyklami/satelitami/zbiorami gęstości, rozkład F10.7",
          "  i pozostałych zmiennych jak w 2002–2005, reszty normalne o σ z pilotażu, prawdziwy b stały.",
          f"  Udział prób z dźwignią h_ii = 1 (LOSO nieokreślone): "
          f"{1 - wyn.lewar_ok.min():.3f} (najgorszy przypadek)."]
    PLIK_WYNIK.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_CSV}")


if __name__ == "__main__":
    main()
