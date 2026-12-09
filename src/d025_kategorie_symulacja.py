"""
d025_kategorie_symulacja.py — częstość trzech kategorii wyniku ze SZKICU D025 pkt 7 na danych SYNTETYCZNYCH.

Kategorie (szkic autora, D025 pkt 7):
  POTWIERDZENIE     — spełnione wszystkie 4 kryteria z §2;
  OBALENIE          — górna granica 95% CI współczynnika A_NO > −0,05 i współczynnik ≥ 0;
  NIEROZSTRZYGNIĘTE — wszystko inne.
Dane rzeczywiste 2006–2024 NIE są używane (nie liczę y ani A_NO). Szkic D025 nie jest wpisany do rejestru.

Generator — jak src/moc_syntetyczna.py (G1–G3), z dwiema zmianami wynikającymi ze szkicu D025:
  G4  n i struktura próby z inwentaryzacji (results/inwentaryzacja_2006_2024_burze.csv): pary (satelita przypisany
      wg kolejności z D025 pkt 2, cykl 2006–2019 / 2020–2024) burz z pełnym pokryciem są STAŁE, dokładnie jak
      w inwentaryzacji (losowanie ich ze zwracaniem dawało kategorie z jedną burzą, h_ii = 1 i nieokreślone LOSO); typ satelity wchodzi do modeli A i B jako zmienne 0/1 (pkt 2),
      a K4 dzieli próbę na cykle wg roku t₀ (pkt 5). Prawdziwy efekt satelity w y = 0.
  G5  pozostałe zmienne (w tym wysokość) i σ reszt nadal z próby głównej pilotażu (CHAMP 2002–2005); y na
      wysokości satelity (pkt 3) nie jest modelowany osobno.

Kryteria: K1 b̂ < 0; K2 LOSO-RMSE_B < RMSE_A; K4 b̂ < 0 w modelu B dopasowanym osobno w każdym cyklu (pkt 5).
K3 — test permutacyjny, 10 000 permutacji (pkt 6), w trzech wariantach, bo szkic i §5.5 planu różnią się statystyką:
  K3r  statystyka = poprawa LOSO-RMSE (RMSE_A − RMSE_B), jak §5.5 pkt 2 i src/moc_syntetyczna.py;
  K3b  statystyka = współczynnik A_NO, jednostronnie (H₁: b < 0): p = (1 + #{b_perm ≤ b̂}) / (1 + 10 000);
  K3bFL (informacyjnie) jak K3b, ale permutacja Freedmana–Lane'a: y* = ŷ_A + przetasowane reszty modelu A
       (te same przetasowania co w K3r/K3b).
OBALENIE w dwóch wariantach:
  O_dosl  dosłownie ze szkicu: górna granica 95% CI > −0,05 i b̂ ≥ 0
          (gdy b̂ ≥ 0, górna granica jest zawsze > 0, więc warunek sprowadza się do b̂ ≥ 0);
  O_dol   DOLNA granica 95% CI > −0,05 i b̂ ≥ 0 (CI wyklucza efekt silniejszy niż −0,05 — tak, jak opisuje to
          nawias w szkicu).
CI: OLS modelu B na całej próbie, rozkład t o n − rank(X_B) stopniach swobody.

Ziarno 20261209: generator dla (n, powtórzenie) = default_rng([20261209, n, powtórzenie]), wspólny dla każdego b.

Użycie:  python src/d025_kategorie_symulacja.py --wariant <nazwa kolejności z inwentaryzacji>
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent))
from inwentaryzacja_2006_2024 import KOLEJNOSCI, przypisz  # noqa: E402
from moc_syntetyczna import pilotaz, rozklad_A, wsp_B  # noqa: E402

ZIARNO = 20261209
B_LISTA = (0.0, -0.10, -0.20)
N_PERM = 10_000
N_POWT = 1000
PLIK_INW = Path("results/inwentaryzacja_2006_2024_burze.csv")
PLIK_WYNIK = Path("results/d025_kategorie_symulacja.txt")
PLIK_CSV = Path("results/d025_kategorie_symulacja.csv")

def struktura(wariant: str) -> pd.DataFrame:
    inw = pd.read_csv(PLIK_INW, parse_dates=["t0"]).copy()
    inw["satelita"] = przypisz(inw, KOLEJNOSCI[wariant])
    inw["cykl2"] = (inw["t0"] >= "2019-12-01").astype(int)     # 2006–2019 / 2020–2024 (minimum 2019-12)
    return inw.dropna(subset=["satelita"]).reset_index(drop=True)


def jedna_proba(rng, XA0, a0, betaA, sigma, sat_kody, cykl, n_sat, b) -> dict:
    n = len(sat_kody)
    idx = rng.integers(0, len(a0), n)
    eps = rng.normal(0, sigma, n)
    perm = rng.permuted(np.tile(np.arange(n)[:, None], (1, N_PERM)), axis=0)
    D = np.eye(n_sat)[sat_kody][:, 1:]                         # 0/1 typu satelity (bez kategorii bazowej)
    c2 = cykl.astype(bool)
    X = np.column_stack([XA0[idx], D])
    a = a0[idx]
    y = XA0[idx] @ betaA + b * a + eps

    M, hA = rozklad_A(X)
    lewar_ok = bool(np.all(hA < 1 - 1e-8))
    eA = M @ y
    rmseA = np.sqrt(np.mean((eA / (1 - hA)) ** 2))
    R = M @ np.column_stack([a, a[perm]])                      # kolumna 0: obserwowane, dalej permutacje
    rr = np.sum(R ** 2, axis=0)
    bb = (R.T @ y) / rr
    rmseB = np.sqrt(np.mean(((eA[:, None] - R * bb) / (1 - (hA[:, None] + R ** 2 / rr))) ** 2, axis=0))
    d = rmseA - rmseB
    bhat = bb[0]
    p_r = (1 + np.sum(d[1:] >= d[0] - 1e-12)) / (1 + N_PERM)
    p_b = (1 + np.sum(bb[1:] <= bhat + 1e-12)) / (1 + N_PERM)
    b_fl = (R[:, 0] @ eA[perm]) / rr[0]                        # Freedman–Lane: y* = ŷ_A + przetasowane e_A
    p_fl = (1 + np.sum(b_fl <= bhat + 1e-12)) / (1 + N_PERM)

    rank_B = int(round(np.trace(np.eye(n) - M))) + 1
    df = n - rank_B
    sse = np.sum((eA - R[:, 0] * bhat) ** 2)
    se = np.sqrt(sse / df / rr[0])
    q = stats.t.ppf(0.975, df)
    lo, hi = bhat - q * se, bhat + q * se

    b1 = wsp_B(X[~c2], a[~c2], y[~c2]) if (~c2).sum() > X.shape[1] + 1 else np.nan
    b2 = wsp_B(X[c2], a[c2], y[c2]) if c2.sum() > X.shape[1] + 1 else np.nan
    return {"K1": bhat < 0, "K2": rmseB[0] < rmseA, "K3r": p_r < 0.05, "K3b": p_b < 0.05, "K3bFL": p_fl < 0.05,
            "K4": bool(b1 < 0 and b2 < 0), "O_dosl": bool(hi > -0.05 and bhat >= 0),
            "O_dol": bool(lo > -0.05 and bhat >= 0), "b_hat": bhat, "se": se, "lo": lo, "hi": hi,
            "n_c1": int((~c2).sum()), "n_c2": int(c2.sum()), "lewar_ok": lewar_ok}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--wariant", default="ACC_lub_POD", choices=list(KOLEJNOSCI))
    wariant = ap.parse_args().wariant
    st = struktura(wariant)
    n = len(st)
    sat_nazwy = sorted(st["satelita"].unique(), key=lambda s: -(st["satelita"] == s).sum())
    sat_kody = st["satelita"].map({s: i for i, s in enumerate(sat_nazwy)}).to_numpy()
    cykl = st["cykl2"].to_numpy()
    XA0, a0, betaA, sigma = pilotaz()
    r2_ano = 1 - np.var(rozklad_A(XA0)[0] @ a0) / np.var(a0)

    wiersze = []
    for b in B_LISTA:
        W = pd.DataFrame([jedna_proba(np.random.default_rng([ZIARNO, n, i]), XA0, a0, betaA, sigma,
                                      sat_kody, cykl, len(sat_nazwy), b) for i in range(N_POWT)])
        r = {"b": b, "n": n, "sr_n_c1": W.n_c1.mean(), "sr_n_c2": W.n_c2.mean(),
             "sr_b_hat": W.b_hat.mean(), "sd_b_hat": W.b_hat.std(), "sr_se": W.se.mean(),
             "lewar_ok": W.lewar_ok.mean()}
        for k in ("K1", "K2", "K3r", "K3b", "K3bFL", "K4"):
            r[k] = W[k].mean()
        for k3 in ("K3r", "K3b", "K3bFL"):
            pot = W.K1 & W.K2 & W[k3] & W.K4
            r[f"POT_{k3}"] = pot.mean()
            for o in ("O_dosl", "O_dol"):
                assert not (pot & W[o]).any()                  # kategorie rozłączne (K1 ⇒ b̂ < 0)
                r[f"OBA_{o}"] = W[o].mean()
                r[f"NIE_{k3}_{o}"] = 1 - pot.mean() - W[o].mean()
        wiersze.append(r)
        print(f"b={b:+.2f}: " + ", ".join(f"{k} {v:.3f}" for k, v in r.items() if k not in ("b", "n")), flush=True)
    wyn = pd.DataFrame(wiersze)
    wyn.to_csv(PLIK_CSV, index=False, float_format="%.4f")

    L = ["SYMULACJA KATEGORII WYNIKU ZE SZKICU D025 pkt 7 — dane SYNTETYCZNE (y i A_NO 2006–2024 nie liczone)",
         f"Wariant kolejności satelitów: {wariant} ({' → '.join(str(p) for p in KOLEJNOSCI[wariant])})",
         f"Próby z h_ii = 1 (LOSO nieokreślone): {1 - wyn.lewar_ok.min():.3f} (najgorszy b)",
         f"n = {n} burz (pełne pokrycie wg inwentaryzacji, D011 pkt 8; W2, Sutton W1); "
         f"cykl 2006–2019: {int((cykl == 0).sum())}, 2020–2024: {int(cykl.sum())}",
         "Przypisanie satelitów: " + ", ".join(f"{s}: {(st.satelita == s).sum()}" for s in sat_nazwy),
         f"Generator: zmienne i σ = {sigma:.4f} z próby głównej pilotażu; pary (satelita, cykl) stałe jak powyżej;",
         f"typ satelity jako zmienne 0/1 w modelach A i B (prawdziwy efekt 0). {N_POWT} powtórzeń na b,",
         f"test permutacyjny {N_PERM} permutacji, ziarno {ZIARNO}. Błąd Monte Carlo SE ≤ {0.5 / np.sqrt(N_POWT):.3f}.",
         "",
         "== Kryteria osobno ==",
         "     b   |  K1     K2     K3r    K3b    K3bFL  K4   | śr. b̂     SD b̂    śr. SE(OLS)"]
    for _, r in wyn.iterrows():
        L.append(f"  {r.b:+.2f}  | {r.K1:.3f}  {r.K2:.3f}  {r.K3r:.3f}  {r.K3b:.3f}  {r.K3bFL:.3f}  {r.K4:.3f} | "
                 f"{r.sr_b_hat:+.4f}  {r.sd_b_hat:.4f}   {r.sr_se:.4f}")
    L += ["  K3r: statystyka poprawa LOSO-RMSE (§5.5); K3b: współczynnik, jednostronnie, tasowanie A_NO (szkic D025 pkt 6);",
          "  K3bFL (informacyjnie): współczynnik, jednostronnie, permutacja Freedmana–Lane'a (tasowanie reszt modelu A).",
          f"  R² A_NO na zmiennych modelu A w pilotażu = {r2_ano:.2f}: tasowanie A_NO niszczy tę zależność, więc rozkład",
          "  permutacyjny współczynnika jest za wąski i K3b odrzuca przy b = 0 częściej niż w 5% prób",
          f"  (teoretycznie Φ(−1,645·√(1−R²)) = {stats.norm.cdf(-1.645 * np.sqrt(1 - r2_ano)):.3f}).", ""]
    for o, opis in (("O_dosl", "OBALENIE dosłownie ze szkicu: górna granica CI > −0,05 i b̂ ≥ 0"),
                    ("O_dol", "OBALENIE z DOLNĄ granicą: dolna granica CI > −0,05 i b̂ ≥ 0")):
        L.append(f"== Kategorie — {opis} ==")
        L.append("     b   |  K3 jako  | POTWIERDZENIE | OBALENIE | NIEROZSTRZYGNIĘTE")
        for _, r in wyn.iterrows():
            for k3 in ("K3r", "K3b", "K3bFL"):
                L.append(f"  {r.b:+.2f}  |   {k3:5s}   |     {r[f'POT_{k3}']:.3f}     |  "
                         f"{r[f'OBA_{o}']:.3f}   |      {r[f'NIE_{k3}_{o}']:.3f}")
        L.append("")
    L += ["Uwagi:",
          "  Przy b̂ ≥ 0 górna granica CI jest zawsze > 0 > −0,05, więc OBALENIE w brzmieniu dosłownym = „b̂ ≥ 0”.",
          "  Kategorie są rozłączne: POTWIERDZENIE wymaga b̂ < 0 (K1), OBALENIE b̂ ≥ 0.",
          "  Założenia optymistyczne jak w src/moc_syntetyczna.py (P3): brak różnic między cyklami, satelitami i",
          "  zbiorami gęstości poza przesunięciem, rozkłady zmiennych i σ jak w pilotażu (CHAMP, 400 km).",
          "  n = burze z pełnym pokryciem gęstości; w teście odpadną jeszcze burze bez A_NO lub bez danych OMNI",
          "  (w pilotażu 7 + 2 ze 106)."]
    PLIK_WYNIK.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_CSV}")


if __name__ == "__main__":
    main()
