"""
potwierdzenie_a_no.py — A_NO dla burz testu potwierdzającego (t₀ w 2006–2024; D012, D025 pkt 1 i 8).

Metoda bez zmian z etapu 3d (src/etap3d_anomalia.py, D009): model ln P(d) dopasowany na wszystkich dniach
2002–2024 bez dni roku burzy (poza próbą), A_NO = średnia reszt z dni −3…−1 (min. 2 dni). Wariant główny lnAp
(D014), wariant splAp — tylko odporność. Skrypt NIE czyta danych gęstości ani y.

Kontrola zgodności: te same funkcje dla burz 2002–2005 muszą odtworzyć results/anomalia_no_v4_2002_2005.csv.

Użycie:  python src/potwierdzenie_a_no.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from etap3c_anomalia import dane_dzienne  # noqa: E402
from etap3d_anomalia import WARIANTY, a_no, modele_bez_roku  # noqa: E402

PLIK_KATALOG = Path("results/katalog_burz_2002_2024_laczenie24h.csv")
PLIK_PILOT = Path("results/anomalia_no_v4_2002_2005.csv")
PLIK_WYNIK = Path("results/anomalia_no_v4_2006_2024.csv")


def main() -> None:
    df = dane_dzienne()
    kat = pd.read_csv(PLIK_KATALOG, parse_dates=["t0"])
    lata = sorted(set(df.index.year))
    dni = pd.DatetimeIndex(kat["t0"].dt.normalize())
    wyn = kat[["id", "t0", "trwanie_h", "dst_min", "izolowana"]].copy()
    wyn["faza_dzien_m1"] = df["faza"].reindex(dni - pd.Timedelta(days=1)).to_numpy()
    for war in WARIANTY:
        mod = modele_bez_roku(df, war, lata)
        wyn[f"A_NO_{war}"] = [a_no(mod[d.year][0], d) for d in dni]

    pil = pd.read_csv(PLIK_PILOT)
    por = wyn.merge(pil[["id"] + [f"A_NO_{w}" for w in WARIANTY]], on="id", suffixes=("", "_pilot"))
    for w in WARIANTY:
        a, b = por[f"A_NO_{w}"], por[f"A_NO_{w}_pilot"]
        zgodne = ((a.isna() & b.isna()) | ((a - b).abs() < 1e-4)).all()
        print(f"zgodność z {PLIK_PILOT} ({w}, {len(por)} burz 2002–2005): {'TAK' if zgodne else 'NIE'}")
        if not zgodne:
            raise SystemExit("A_NO dla pilotażu nie odtwarza się — zatrzymuję.")

    out = wyn[wyn["t0"].dt.year >= 2006].reset_index(drop=True)
    out.to_csv(PLIK_WYNIK, index=False, float_format="%.5g")
    print(f"burze 2006–2024: {len(out)}; z A_NO (lnAp): {out['A_NO_lnAp'].notna().sum()}")
    print(f"Zapisano: {PLIK_WYNIK}")


if __name__ == "__main__":
    main()
