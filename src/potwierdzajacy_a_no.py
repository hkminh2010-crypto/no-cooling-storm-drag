"""
potwierdzajacy_a_no.py — A_NO dla burz testu potwierdzającego (t₀ w 2006–2024), metoda etapu 3d bez zmian.

D009 + D014 (D025 pkt 4): model ln P (MeasuredPower) dopasowany na wszystkich dniach 2002–2024, poza próbą
„bez roku t₀”; A_NO = średnia reszt z dni −3…−1 (min. 2 dni). Kolumna główna A_NO_lnAp (D014); A_NO_splAp
— wyłącznie do testów odporności. Funkcje wzięte bez zmian z src/etap3d_anomalia.py.
Skrypt nie czyta żadnych danych gęstości.

Użycie:  python src/potwierdzajacy_a_no.py   →  results/anomalia_no_v4_2006_2024.csv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from etap3c_anomalia import dane_dzienne  # noqa: E402
from etap3d_anomalia import PLIK_KATALOG_PELNY, WARIANTY, a_no, modele_bez_roku  # noqa: E402

PLIK_WYNIK = Path("results/anomalia_no_v4_2006_2024.csv")


def main():
    df = dane_dzienne()
    kat = pd.read_csv(PLIK_KATALOG_PELNY, parse_dates=["t0"])
    kat = kat[(kat["t0"].dt.year >= 2006) & (kat["t0"].dt.year <= 2024)].reset_index(drop=True)
    dni = pd.DatetimeIndex(kat["t0"].dt.normalize())
    wyn = kat[["id", "t0", "trwanie_h", "dst_min", "izolowana"]].copy()
    wyn["faza_dzien_m1"] = df["faza"].reindex(dni - pd.Timedelta(days=1)).to_numpy()
    wyn["orientacja_dzien_m1"] = df["orientacja"].reindex(dni - pd.Timedelta(days=1)).to_numpy()
    lata = sorted(set(df.index.year))
    for war in WARIANTY:
        mod = modele_bez_roku(df, war, lata)
        wyn[f"A_NO_{war}"] = np.array([a_no(mod[d.year][0], d) for d in dni])
    wyn.to_csv(PLIK_WYNIK, index=False, float_format="%.5g")
    print(f"Burze: {len(wyn)}; z A_NO_lnAp: {wyn['A_NO_lnAp'].notna().sum()}; zapisano {PLIK_WYNIK}")


if __name__ == "__main__":
    main()
