"""
pilotaz_kontrola_d022.py — warunek D022: na próbce wierszy CHAMP sprawdza, że ρ400/MSIS400 = ρ_obs/MSIS_sat.

Pliki Suttona nie mają kolumny MSIS na 400 km, więc MSIS400 liczy pymsis (NRLMSISE-00, version=0,
indeksy z zamrożonej kopii data/raw/SW-All.csv). Raportowane dwie różnice (ln, na wiersz):
  d_def  = ln(ρ400/MSIS400_pymsis) − ln(ρ_obs/MSIS_sat_pymsis)  — ta sama wersja i indeksy MSIS w obu członach
                                                                  (czysta kontrola definicji D400);
  d_plik = ln(ρ400/MSIS400_pymsis) − ln(ρ_obs/MSIS_sat_plik)    — mianownik z kolumny pliku (wielkość używana
                                                                  w D022), różnica zawiera rozbieżność indeksów.
Kryterium D022: mediana różnicy ≈ 0. Nie używa A_NO ani y.

Użycie:  PYMSIS_SPACE_WEATHER_FILE=data/raw/SW-All.csv python src/pilotaz_kontrola_d022.py
"""

import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from gestosc_sutton import wczytaj  # noqa: E402

N_PROBKA = 3000
ZIARNO = 20261209
PLIK_RAPORT = Path("results/pilotaz_kontrola_d022.txt")


def proc(x: np.ndarray) -> str:
    p = np.percentile(x, [1, 5, 50, 95, 99])
    return (f"mediana {p[2]:+.5f}  p1 {p[0]:+.5f}  p5 {p[1]:+.5f}  p95 {p[3]:+.5f}  p99 {p[4]:+.5f}  "
            f"śr {x.mean():+.5f}")


def main():
    if "PYMSIS_SPACE_WEATHER_FILE" not in os.environ:
        sys.exit("Ustaw PYMSIS_SPACE_WEATHER_FILE=data/raw/SW-All.csv")
    import pymsis
    df = wczytaj("champ")
    s = df.sample(N_PROBKA, random_state=ZIARNO)
    t = s["t_utc"].to_numpy().astype("datetime64[s]")
    lon, lat = s["lon"].to_numpy(), s["lat"].to_numpy()
    m400 = pymsis.calculate(t, lon, lat, np.full(len(s), 400.0), version=0)[..., pymsis.Variable.MASS_DENSITY].ravel()
    mh = pymsis.calculate(t, lon, lat, s["h_km"].to_numpy(), version=0)[..., pymsis.Variable.MASS_DENSITY].ravel()
    lewa = np.log(s["rho400"].to_numpy() / m400)
    d_def = lewa - np.log(s["rho"].to_numpy() / mh)
    d_plik = lewa - np.log(s["rho"].to_numpy() / s["rho_msis"].to_numpy())
    L = ["KONTROLA D022: ρ400/MSIS400 = ρ_obs/MSIS_sat (CHAMP, Sutton v2.3)",
         f"Próbka losowa n = {N_PROBKA} wierszy 2002–2005 (ziarno {ZIARNO}); pymsis {pymsis.__version__}, "
         "NRLMSISE-00 (version=0), indeksy data/raw/SW-All.csv.",
         f"  d_def  (oba MSIS z pymsis):              {proc(d_def)}",
         f"  d_plik (MSIS_sat z kolumny pliku):       {proc(d_plik)}"]
    ok = abs(np.median(d_def)) < 0.005 and abs(np.median(d_plik)) < 0.005
    L.append(f"  Warunek D022 (|mediana| < 0,005 w obu): {'SPEŁNIONY' if ok else 'NIESPEŁNIONY'}")
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
