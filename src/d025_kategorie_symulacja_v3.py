"""
d025_kategorie_symulacja_v3.py — kontrola wariantu OSTATECZNEGO SZKICU D025: 90% CI w OBALENIU, łączenie kategorii w K4

Jak src/d025_kategorie_symulacja_v2.py, z dwiema zmianami ze szkicu ostatecznego:
  pkt 7  OBALENIE = dolna granica 90% CI współczynnika A_NO > −0,10 (raportowane też 95% jak w v2);
  pkt 2  w modelach K4 (osobno dla cyklu) kategoria z < 5 burzami w cyklu jest łączona z kategorią odniesienia;
         kategoria odniesienia w cyklu = najliczniejsza w tym cyklu (INTERPRETACJA — szkic jej nie definiuje).

Poprzedni opis (v2):
d025_kategorie_symulacja_v2.py — częstość kategorii wyniku z POPRAWIONEGO SZKICU D025 na danych SYNTETYCZNYCH.

Zmiany względem src/d025_kategorie_symulacja.py (szkic poprzedni), zgodnie z poprawionym szkicem D025:
  pkt 2  kolejność CHAMP (Sutton) → GRACE-A (Sutton) → GRACE-A (TU Delft/ESA) → GRACE-FO 1 → Swarm C (POD) →
         Swarm A (POD), wiersze W2; kategorie w modelu: CHAMP-Sutton, GRACE-A-Sutton, GRACE-A-TUD, GRACE-FO,
         Swarm (A i C razem) — 5 kategorii, 4 zmienne 0/1.
  pkt 6  K3 = jednostronny test permutacyjny współczynnika A_NO metodą Freedmana–Lane'a (y* = ŷ_A + przetasowane
         reszty modelu A), 10 000 permutacji. Dodatkowo (raport): K3r = test z §5.5 (poprawa LOSO-RMSE)
         oraz K3b = tasowanie A_NO (szkic poprzedni) — tylko do porównania kalibracji.
  pkt 7  POTWIERDZENIE = K1 ∧ K2 ∧ K3(FL) ∧ K4; OBALENIE = dolna granica 95% CI współczynnika A_NO > −0,10
         (bez dodatkowego warunku na znak b̂); NIEROZSTRZYGNIĘTE = reszta. Rozłączność sprawdzana i raportowana.
         Informacyjnie: OBALENIE z progiem −0,05 (szkic poprzedni, dolna granica).
  b      0, −0,05, −0,10, −0,20.
Generator bez zmian (G1–G5 jak w src/d025_kategorie_symulacja.py): zmienne modelu A, A_NO i σ z próby głównej
pilotażu; struktura (kategoria satelity, cykl) burz STAŁA, jak w inwentaryzacji; prawdziwy efekt satelity = 0.
Dane rzeczywiste 2006–2024 (y, A_NO) NIE są używane. D025 nie jest wpisany do rejestru.

Ziarno 20261209: generator dla (n, powtórzenie) = default_rng([20261209, n, powtórzenie]), wspólny dla każdego b.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent))
from inwentaryzacja_2006_2024 import przypisz  # noqa: E402
from moc_syntetyczna import pilotaz, rozklad_A, wsp_B  # noqa: E402

ZIARNO = 20261209
B_LISTA = (0.0, -0.05, -0.10, -0.20)
N_PERM = 10_000
N_POWT = 1000
PROG_OBA = -0.10
PROG_OBA_INFO = -0.05
MIN_KAT = 5
KOLEJNOSC = ["S_CHAMP", "S_GRACEA", "T_GRACE1", "T_GRACEFO1", ("T_SWC_POD", "T_SWA_POD")]
NAZWY = {"S_CHAMP": "CHAMP-Sutton", "S_GRACEA": "GRACE-A-Sutton", "T_GRACE1": "GRACE-A-TUD",
         "T_GRACEFO1": "GRACE-FO", "T_SWC_POD|T_SWA_POD": "Swarm (A+C, POD)"}
PLIK_INW = Path("results/inwentaryzacja_2006_2024_burze.csv")
PLIK_WYNIK = Path("results/d025_kategorie_symulacja_v3.txt")
PLIK_CSV = Path("results/d025_kategorie_symulacja_v3.csv")


def struktura() -> pd.DataFrame:
    inw = pd.read_csv(PLIK_INW, parse_dates=["t0"]).copy()
    inw["satelita"] = przypisz(inw, KOLEJNOSC, "w2").map(NAZWY)
    # Swarm A przed C w grupie nie zmienia zbioru burz: grupa = „pełne pokrycie Swarm C lub Swarm A (POD)”
    inw["swarm_C"] = inw["pelne_T_SWC_POD_w2"].astype(bool)
    inw["cykl2"] = (inw["t0"] >= "2019-12-01").astype(int)     # 2006–2019 / 2020–2024 (minimum 2019-12)
    return inw.dropna(subset=["satelita"]).reset_index(drop=True)


def jedna_proba(rng, XA0, a0, betaA, sigma, sat_kody, cykl, n_sat, b) -> dict:
    n = len(sat_kody)
    idx = rng.integers(0, len(a0), n)
    eps = rng.normal(0, sigma, n)
    perm = rng.permuted(np.tile(np.arange(n)[:, None], (1, N_PERM)), axis=0)
    D = np.eye(n_sat)[sat_kody][:, 1:]                         # 0/1 kategorii satelity (bez bazowej)
    c2 = cykl.astype(bool)
    X = np.column_stack([XA0[idx], D])
    a = a0[idx]
    y = XA0[idx] @ betaA + b * a + eps

    M, hA = rozklad_A(X)
    lewar_ok = bool(np.all(hA < 1 - 1e-8))
    eA = M @ y
    rmseA = np.sqrt(np.mean((eA / (1 - hA)) ** 2))
    R = M @ np.column_stack([a, a[perm]])                      # kolumna 0: obserwowane, dalej tasowanie A_NO
    rr = np.sum(R ** 2, axis=0)
    bb = (R.T @ y) / rr
    rmseB = np.sqrt(np.mean(((eA[:, None] - R * bb) / (1 - (hA[:, None] + R ** 2 / rr))) ** 2, axis=0))
    d = rmseA - rmseB
    bhat = bb[0]
    p_r = (1 + np.sum(d[1:] >= d[0] - 1e-12)) / (1 + N_PERM)                 # §5.5 (raport dodatkowy)
    p_b = (1 + np.sum(bb[1:] <= bhat + 1e-12)) / (1 + N_PERM)               # tasowanie A_NO (porównanie)
    b_fl = (R[:, 0] @ eA[perm]) / rr[0]                                     # Freedman–Lane (K3)
    p_fl = (1 + np.sum(b_fl <= bhat + 1e-12)) / (1 + N_PERM)

    rank_B = int(round(np.trace(np.eye(n) - M))) + 1
    df = n - rank_B
    sse = np.sum((eA - R[:, 0] * bhat) ** 2)
    se = np.sqrt(sse / df / rr[0])
    q = stats.t.ppf(0.975, df)
    lo, hi = bhat - q * se, bhat + q * se

    D_pelna = np.eye(n_sat)[sat_kody]
    bc = []
    for m in (~c2, c2):
        licz = D_pelna[m].sum(axis=0)
        ref = int(np.argmax(licz))
        kol = [k for k in range(n_sat) if k != ref and licz[k] >= MIN_KAT]   # < 5 burz → łączona z odniesieniem
        Xc = np.column_stack([XA0[idx][m], D_pelna[m][:, kol]])
        bc.append(wsp_B(Xc, a[m], y[m]))
    b1, b2 = bc
    b1s = wsp_B(X[~c2], a[~c2], y[~c2])                                     # bez łączenia (jak v2)
    b2s = wsp_B(X[c2], a[c2], y[c2])
    q90 = stats.t.ppf(0.95, df)
    lo90 = bhat - q90 * se
    return {"K1": bhat < 0, "K2": rmseB[0] < rmseA, "K3": p_fl < 0.05, "K3r": p_r < 0.05, "K3b": p_b < 0.05,
            "K4": bool(b1 < 0 and b2 < 0), "K4s": bool(b1s < 0 and b2s < 0), "OBA": bool(lo90 > PROG_OBA),
            "OBA95": bool(lo > PROG_OBA), "OBA05": bool(lo90 > PROG_OBA_INFO),
            "b_hat": bhat, "se": se, "lo": lo, "hi": hi, "lewar_ok": lewar_ok}


def main() -> None:
    st = struktura()
    n = len(st)
    sat_nazwy = [NAZWY[k if isinstance(k, str) else "|".join(k)] for k in KOLEJNOSC]
    sat_nazwy = sorted(sat_nazwy, key=lambda s: -(st["satelita"] == s).sum())   # bazowa = najliczniejsza
    sat_kody = st["satelita"].map({s: i for i, s in enumerate(sat_nazwy)}).to_numpy()
    cykl = st["cykl2"].to_numpy()
    XA0, a0, betaA, sigma = pilotaz()
    sd_a = float(np.std(a0, ddof=1))

    wiersze = []
    for b in B_LISTA:
        W = pd.DataFrame([jedna_proba(np.random.default_rng([ZIARNO, n, i]), XA0, a0, betaA, sigma,
                                      sat_kody, cykl, len(sat_nazwy), b) for i in range(N_POWT)])
        pot = W.K1 & W.K2 & W.K3 & W.K4
        r = {"b": b, "n": n, "sr_b_hat": W.b_hat.mean(), "sd_b_hat": W.b_hat.std(), "sr_se": W.se.mean(),
             "sr_lo": W.lo.mean(), "lewar_ok": W.lewar_ok.mean()}
        for k in ("K1", "K2", "K3", "K3r", "K3b", "K4", "K4s"):
            r[k] = W[k].mean()
        r["POT"] = pot.mean()
        r["OBA"] = W.OBA.mean()
        r["POT_i_OBA"] = (pot & W.OBA).mean()
        r["NIE"] = 1 - r["POT"] - r["OBA"] + r["POT_i_OBA"]
        r["POT_K3r"] = (W.K1 & W.K2 & W.K3r & W.K4).mean()
        r["OBA05"] = W.OBA05.mean()
        r["NIE05"] = 1 - r["POT"] - r["OBA05"] + (pot & W.OBA05).mean()
        r["OBA95"] = W.OBA95.mean()
        r["POT_K4s"] = (W.K1 & W.K2 & W.K3 & W.K4s).mean()
        r["min_bhat_OBA"] = W.loc[W.OBA, "b_hat"].min() if W.OBA.any() else np.nan
        wiersze.append(r)
        print(f"b={b:+.2f}: " + ", ".join(f"{k} {v:.3f}" for k, v in r.items() if k not in ("b", "n")), flush=True)
    wyn = pd.DataFrame(wiersze)
    wyn.to_csv(PLIK_CSV, index=False, float_format="%.4f")

    w0 = wyn[wyn.b == 0].iloc[0]
    se_mc = lambda p: np.sqrt(p * (1 - p) / N_POWT)  # noqa: E731
    pol = stats.t.ppf(0.95, n - 30) * wyn.sr_se.mean()
    L = ["KONTROLA OSTATECZNEGO SZKICU D025: OBALENIE z 90% CI, łączenie kategorii < 5 burz w K4 — dane SYNTETYCZNE",
         "Kategoria odniesienia w modelu cyklu (K4) = najliczniejsza w cyklu (interpretacja; szkic jej nie definiuje)",
         "(y i A_NO 2006–2024 nie liczone; D025 nie wpisany do rejestru)",
         "Kolejność (W2): " + " → ".join(NAZWY[k if isinstance(k, str) else "|".join(k)] for k in KOLEJNOSC),
         f"n = {n} burz z pełnym pokryciem (D011 pkt 8); cykl 2006–2019: {int((cykl == 0).sum())}, "
         f"2020–2024: {int(cykl.sum())}",
         "Kategorie satelitów (model, 0/1; bazowa = pierwsza):",
         *[f"  {s:18s} {int((st.satelita == s).sum()):4d}  (2006–2019: "
           f"{int(((st.satelita == s) & (cykl == 0)).sum()):3d}, 2020–2024: "
           f"{int(((st.satelita == s) & (cykl == 1)).sum()):3d})" for s in sat_nazwy],
         f"  w tym Swarm: C {int((st.satelita.str.startswith('Swarm') & st.swarm_C).sum())}, "
         f"A (bez pełnego C) {int((st.satelita.str.startswith('Swarm') & ~st.swarm_C).sum())}",
         f"Generator: zmienne modelu A, A_NO i σ = {sigma:.4f} z próby głównej pilotażu (SD A_NO = {sd_a:.3f});",
         f"prawdziwy efekt satelity = 0. {N_POWT} powtórzeń na b, {N_PERM} permutacji, ziarno {ZIARNO}.",
         f"Próby z h_ii = 1 (LOSO nieokreślone): {1 - wyn.lewar_ok.min():.3f}",
         "",
         "== Kalibracja K3 przy b = 0 (odsetek p < 0,05; nominalnie 0,050) ==",
         f"  K3  Freedman–Lane (pkt 6, test główny):   {w0.K3:.3f}  (± {1.96 * se_mc(0.05):.3f} = 95% zakres MC wokół 0,05)",
         f"  K3r poprawa LOSO-RMSE (§5.5, dodatkowy):   {w0.K3r:.3f}",
         f"  K3b tasowanie A_NO (szkic poprzedni):      {w0.K3b:.3f}",
         "",
         "== Kryteria osobno ==",
         "     b   |  K1     K2     K3(FL) K3r    K3b    K4     K4 bez łącz. | śr. b̂     SD b̂    śr. SE   śr. dolna gr. 95% CI"]
    for _, r in wyn.iterrows():
        L.append(f"  {r.b:+.2f}  | {r.K1:.3f}  {r.K2:.3f}  {r.K3:.3f}  {r.K3r:.3f}  {r.K3b:.3f}  {r.K4:.3f}  "
                 f"{r.K4s:.3f} | {r.sr_b_hat:+.4f}  {r.sd_b_hat:.4f}   {r.sr_se:.4f}   {r.sr_lo:+.4f}")
    L += ["",
          "== Kategorie (pkt 7): POTWIERDZENIE = K1∧K2∧K3(FL)∧K4; OBALENIE = dolna granica 90% CI > −0,10 ==",
          "     b   | POTWIERDZENIE | OBALENIE | NIEROZSTRZYGNIĘTE | oba naraz | min b̂ przy OBALENIU",
          *[f"  {r.b:+.2f}  |     {r.POT:.3f}     |  {r.OBA:.3f}   |      {r.NIE:.3f}        |   {r.POT_i_OBA:.3f}   |"
            f"   {r.min_bhat_OBA:+.3f}" for _, r in wyn.iterrows()],
          "",
          "Informacyjnie:",
          "     b   | POTW. z K3r (§5.5) | POTW. z K4 bez łączenia | OBALENIE 95% CI (v2) | OBALENIE 90% CI, próg −0,05",
          *[f"  {r.b:+.2f}  |      {r.POT_K3r:.3f}       |         {r.POT_K4s:.3f}           |        {r.OBA95:.3f}         |"
            f"          {r.OBA05:.3f}" for _, r in wyn.iterrows()],
          "",
          "Uwagi:",
          f"  Połowa szerokości 90% CI ≈ {pol:.3f}, więcej niż |próg| = 0,10: OBALENIE wymaga b̂ > ok. "
          f"{PROG_OBA + pol:+.3f}.",
          f"  Przy prawdziwym b = 0 OBALENIE wychodzi więc tylko w ok. {w0.OBA:.0%} prób — przy n = {n} protokół",
          "  częściej nie rozstrzyga niż obala przy braku efektu. Błąd Monte Carlo częstości ≤ "
          f"{0.5 / np.sqrt(N_POWT):.3f}.",
          f"  b = −0,10 × SD A_NO ({sd_a:.3f}) = {-0.10 * sd_a:+.3f} w ln ρ, czyli ok. {100 * (1 - np.exp(-0.10 * sd_a)):.1f}% gęstości.",
          "  Założenia optymistyczne jak w src/moc_syntetyczna.py (P3): brak różnic między cyklami i satelitami poza",
          "  przesunięciem, rozkłady i σ jak w pilotażu (CHAMP, 400 km). n = burze z pełnym pokryciem gęstości;",
          "  w teście odpadną jeszcze burze bez A_NO lub OMNI (w pilotażu 7 + 2 ze 106)."]
    PLIK_WYNIK.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_CSV}")


if __name__ == "__main__":
    main()
