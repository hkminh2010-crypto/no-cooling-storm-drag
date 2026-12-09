"""
pokrycie_gestosci.py — pokrycie burz pilotażu danymi gęstości Sutton v2.3 (D011 pkt 8).

Dla każdej burzy z katalogu pilotażu (D004, results/katalog_burz_2002_2005_laczenie24h.csv) i każdego
satelity (CHAMP, GRACE-A) liczy, ile z 48 bloków 3-godzinnych okna [t₀ − 72 h, t₀ + 72 h) (UTC) jest
pokrytych: blok pokryty, gdy ma ≥ 50% nominalnej liczby wierszy (mediana wierszy na dzień / 8).
Pełne pokrycie = 48/48. Duplikaty usunięte (D011 pkt 4); żadnego innego odrzucania.

Skrypt liczy WYŁĄCZNIE dostępność danych. Nie liczy y (§5.3) ani żadnej wielkości gęstości w oknach burz
i nie zestawia gęstości z A_NO. Z pliku A_NO (etap 3d) bierze tylko informację, CZY A_NO jest policzone.

Użycie:  python src/pokrycie_gestosci.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from gestosc_sutton import KOLUMNY, SATELITY, wczytaj  # noqa: E402

PLIK_KATALOG = Path("results/katalog_burz_2002_2005_laczenie24h.csv")
PLIK_A_NO = Path("results/anomalia_no_v4_2002_2005.csv")
PLIK_WYNIK = Path("results/pokrycie_gestosci_2002_2005.csv")
PLIK_RAPORT = Path("results/pokrycie_gestosci_raport.txt")
OKNO_H = 72
BLOK_H = 3
N_BLOKOW = 2 * OKNO_H // BLOK_H
PROG_BLOKU = 0.5
CEL_PILOTAZU = 30  # „ok. 30 burz” z §6 planu


def pokrycie(df: pd.DataFrame, t0s: pd.Series) -> tuple[np.ndarray, float]:
    df = df.drop_duplicates(KOLUMNY)
    nominal = df.groupby(df["t_gps"].dt.normalize()).size().median() / (24 / BLOK_H)
    prog = PROG_BLOKU * nominal
    t = np.sort(df["t_utc"].values.astype("datetime64[s]").astype(np.int64))
    wynik = []
    for t0 in t0s:
        start = np.datetime64(t0, "s").astype(np.int64) - OKNO_H * 3600
        granice = start + np.arange(N_BLOKOW + 1) * BLOK_H * 3600
        liczby = np.diff(np.searchsorted(t, granice, side="left"))
        wynik.append(int((liczby >= prog).sum()))
    return np.array(wynik), prog


def main():
    kat = pd.read_csv(PLIK_KATALOG, parse_dates=["t0"])
    a = pd.read_csv(PLIK_A_NO)[["id", "A_NO_lnAp", "A_NO_splAp"]]
    kat = kat.merge(a, on="id", how="left", validate="one_to_one")
    kat["jest_A_NO"] = kat["A_NO_lnAp"].notna()

    out = kat[["id", "t0", "dst_min", "izolowana", "jest_A_NO"]].copy()
    L = ["POKRYCIE BURZ PILOTAŻU DANYMI GĘSTOŚCI — Sutton v2.3 (D011 pkt 8)",
         f"Katalog: {PLIK_KATALOG} ({len(kat)} burz); A_NO (tylko obecność): {PLIK_A_NO}, kolumna A_NO_lnAp",
         f"Okno [t₀ − {OKNO_H} h, t₀ + {OKNO_H} h) UTC, {N_BLOKOW} bloków po {BLOK_H} h; blok pokryty przy "
         f"≥ {PROG_BLOKU:.0%} nominalnej liczby wierszy; pełne = {N_BLOKOW}/{N_BLOKOW}",
         "Nie liczono y ani gęstości w oknach burz; nie zestawiano gęstości z A_NO.", ""]
    for sat in SATELITY:
        df = wczytaj(sat)
        bloki, prog = pokrycie(df, kat["t0"])
        out[f"bloki_{sat}"] = bloki
        out[f"pelne_{sat}"] = bloki == N_BLOKOW
        L.append(f"{sat}: próg bloku {prog:.0f} wierszy; pełne pokrycie {(bloki == N_BLOKOW).sum()}/{len(kat)}; "
                 f"rozkład brakujących bloków: "
                 + ", ".join(f"{k}: {v}" for k, v in pd.Series(N_BLOKOW - bloki).value_counts().sort_index().items()))
    out.to_csv(PLIK_WYNIK, index=False)

    L.append("\nLiczba burz spełniających warunki danych (§5.2 + A_NO z etapu 3d):")
    L.append("  satelita        | pełne pokrycie | + A_NO | + A_NO, izolowane | + A_NO, rok: 2002/2003/2004/2005")
    for nazwa, maska in [("CHAMP (główny)", out["pelne_champ"]), ("GRACE-A", out["pelne_graceA"]),
                         ("oba", out["pelne_champ"] & out["pelne_graceA"]),
                         ("którykolwiek", out["pelne_champ"] | out["pelne_graceA"])]:
        m2 = maska & out["jest_A_NO"]
        lata = "/".join(str((m2 & (out["t0"].dt.year == r)).sum()) for r in range(2002, 2006))
        L.append(f"  {nazwa:15s} | {maska.sum():14d} | {m2.sum():6d} | {(m2 & out['izolowana']).sum():17d} | {lata}")
    n_gl = int((out["pelne_champ"] & out["jest_A_NO"]).sum())
    L.append(f"\nCel §6: ok. {CEL_PILOTAZU} burz. Satelita główny (CHAMP) z A_NO: {n_gl} → "
             + ("WYSTARCZA" if n_gl >= CEL_PILOTAZU else "ZA MAŁO"))
    niepelne = out[~out["pelne_champ"]]
    L.append("Burze bez pełnego pokrycia CHAMP (id, t₀, bloki): "
             + "; ".join(f"{r.id} {r.t0:%Y-%m-%d %H}h {r.bloki_champ}" for r in niepelne.itertuples()))
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYNIK}, {PLIK_RAPORT}")


if __name__ == "__main__":
    main()
