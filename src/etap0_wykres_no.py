"""
etap0_wykres_no.py — wykres dziennej globalnej mocy chłodzenia NO (SABER), 2002–2024.

Uruchomienie (z głównego folderu repozytorium):
    python src/etap0_wykres_no.py                      # kolumna GlobalPower
    python src/etap0_wykres_no.py --kolumna MeasuredPower

Wynik: results/etap0_moc_no_2002_2024.png

Czego się spodziewać (fizyka, nie dane!): moc NO powinna wyraźnie rosnąć w maksimach
cyklu słonecznego (ok. 2002 i 2014, oraz 2024) i spadać w minimach (ok. 2008–2009, 2019–2020),
a na tym tle powinny być widoczne krótkie skoki w czasie burz geomagnetycznych.
Jeśli wykres tego nie pokazuje, coś jest nie tak z wczytywaniem.
"""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # zapis do pliku bez otwierania okna
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

from saber import wczytaj_moc_no

FOLDER_WYNIKI = Path("results")
START, KONIEC = "2002-01-01", "2024-12-31"
OKNO_SREDNIEJ = 27  # dni ≈ jeden obrót Słońca; wygładza zmiany z dnia na dzień

# Kolory: jeden odcień niebieski (dzienne wartości jaśniejsze, średnia ciemniejsza)
KOLOR_DZIENNE = "#9DB9E8"
KOLOR_SREDNIA = "#1F4E9E"


def main() -> None:
    parser = argparse.ArgumentParser(description="Wykres dziennej mocy NO z SABER.")
    parser.add_argument("--kolumna", default="GlobalPower",
                        help="Kolumna mocy do narysowania (domyślnie GlobalPower, patrz decyzje.md D002).")
    parser.add_argument("--plik", default=None, help="Ścieżka do pliku SABER (domyślnie szukam w data/raw/).")
    args = parser.parse_args()

    df = wczytaj_moc_no(args.plik)
    if args.kolumna not in df.columns:
        raise SystemExit(f"Brak kolumny {args.kolumna}. Dostępne: {list(df.columns)}")

    moc = df.loc[START:KONIEC, args.kolumna]
    # Średnia krocząca wyśrodkowana; wymagamy co najmniej połowy dni z danymi w oknie
    srednia = moc.rolling(OKNO_SREDNIEJ, center=True, min_periods=OKNO_SREDNIEJ // 2).mean()

    # Krótkie podsumowanie w konsoli (do wklejenia)
    print(f"Kolumna: {args.kolumna}, okres {moc.index.min().date()} – {moc.index.max().date()}")
    print(f"Dni z danymi: {moc.notna().sum()} z {len(moc)}")
    print(f"Maksimum dzienne: {moc.max():.3e}  ({moc.idxmax().date()})")
    print(f"Minimum dzienne:  {moc.min():.3e}  ({moc.idxmin().date()})")
    print("Średnie roczne:")
    print(moc.groupby(moc.index.year).mean().map("{:.3e}".format).to_string())

    # --- Wykres ---
    fig, ax = plt.subplots(figsize=(12, 4.5), dpi=150)
    ax.plot(moc.index, moc.values, color=KOLOR_DZIENNE, lw=0.6, label="wartości dzienne")
    ax.plot(srednia.index, srednia.values, color=KOLOR_SREDNIA, lw=2,
            label=f"średnia krocząca {OKNO_SREDNIEJ} dni")

    # Skala logarytmiczna: moc NO zmienia się o rząd wielkości między minimum a maksimum cyklu
    ax.set_yscale("log")
    ax.set_ylabel("średnia dobowa moc [W]")
    ax.set_title(f"Dzienna moc chłodzenia termosfery przez NO (SABER/TIMED, {args.kolumna}), 2002–2024")
    ax.xaxis.set_major_locator(mdates.YearLocator(2))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.grid(True, which="major", color="#DDDDDD", lw=0.6)
    for strona in ("top", "right"):
        ax.spines[strona].set_visible(False)
    ax.legend(frameon=False, loc="upper right")
    fig.tight_layout()

    FOLDER_WYNIKI.mkdir(exist_ok=True)
    wyjscie = FOLDER_WYNIKI / "etap0_moc_no_2002_2024.png"
    fig.savefig(wyjscie)
    print(f"\nZapisano wykres: {wyjscie}")


if __name__ == "__main__":
    main()
