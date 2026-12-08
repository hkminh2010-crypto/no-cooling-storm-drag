"""
saber.py — wczytywanie dziennej mocy chłodzenia NO z SABER (Version 2.0).

Dwa zastosowania:
1. Jako moduł:  from saber import wczytaj_moc_no
2. Jako skrypt diagnostyczny:  python src/saber.py [ścieżka_do_pliku]
   Wypisuje nagłówek, kolumny, zakres dat, braki i sumę SHA-256 pliku,
   żebyśmy SPRAWDZILI format, a nie zakładali go.

Co wiemy o formacie (z podglądu pliku, do potwierdzenia przez diagnostykę):
- linie nagłówka zaczynają się od '#', ostatnia z nich zawiera nazwy kolumn
  (Year Day MeasuredPower GlobalPower + 4 pasy szerokości),
- dane rozdzielone spacjami, notacja naukowa (np. 2.972831E+11),
- dni bez danych mają wszystkie moce = 0 (patrz notes/decyzje.md, D003).
Jednostki NIE są podane w pliku — sprawdzamy w dokumentacji (README PDF).
"""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd

# Domyślny folder z surowymi danymi (względem głównego folderu repozytorium)
FOLDER_RAW = Path("data/raw")


def znajdz_plik_no(folder: Path = FOLDER_RAW) -> Path:
    """Zwraca ścieżkę do pliku SABER_NO_POWER_*.txt w data/raw/.
    Jeśli plików jest kilka, przerywa — chcemy świadomie wybrać jedną wersję (D001)."""
    pliki = sorted(folder.glob("SABER_NO_POWER_*.txt"))
    if not pliki:
        sys.exit(f"Nie znaleziono pliku SABER_NO_POWER_*.txt w {folder.resolve()}.\n"
                 "Pobierz go (link w data/README.md) i zapisz w data/raw/.")
    if len(pliki) > 1:
        sys.exit("W data/raw/ jest kilka plików SABER_NO_POWER_*.txt:\n  "
                 + "\n  ".join(p.name for p in pliki)
                 + "\nZostaw jeden (ten zapisany w notes/decyzje.md, D001).")
    return pliki[0]


def sha256(sciezka: Path) -> str:
    """Suma kontrolna pliku — pozwala później udowodnić, na jakiej wersji danych liczyliśmy."""
    h = hashlib.sha256()
    with open(sciezka, "rb") as f:
        for blok in iter(lambda: f.read(1 << 20), b""):
            h.update(blok)
    return h.hexdigest()


def czytaj_naglowek(sciezka: Path) -> tuple[list[str], list[str]]:
    """Zwraca (linie_naglowka, nazwy_kolumn).
    Nagłówek = wszystkie początkowe linie zaczynające się od '#'.
    Nazwy kolumn bierzemy z OSTATNIEJ linii nagłówka (tej z 'Year Day ...')."""
    naglowek = []
    with open(sciezka, "r", encoding="ascii", errors="replace") as f:
        for linia in f:
            if linia.lstrip().startswith("#"):
                naglowek.append(linia.rstrip("\n"))
            else:
                break
    if not naglowek:
        raise ValueError("Plik nie ma nagłówka z '#'. Format inny niż oczekiwany — wklej mi pierwsze 20 linii.")
    kolumny = naglowek[-1].lstrip("#").split()
    if kolumny[:2] != ["Year", "Day"]:
        raise ValueError(f"Ostatnia linia nagłówka nie wygląda na nazwy kolumn: {naglowek[-1]!r}")
    return naglowek, kolumny


def wczytaj_moc_no(sciezka: Path | None = None) -> pd.DataFrame:
    """Wczytuje plik dziennej mocy NO.

    Zwraca DataFrame:
    - indeks: data (DatetimeIndex, jeden wiersz na dzień),
    - kolumny: wszystkie kolumny mocy z pliku (float), dni bez danych = NaN.
    """
    if sciezka is None:
        sciezka = znajdz_plik_no()
    sciezka = Path(sciezka)

    naglowek, kolumny = czytaj_naglowek(sciezka)

    # Dane: separator = dowolna liczba spacji; pomijamy linie nagłówka
    df = pd.read_csv(sciezka, sep=r"\s+", skiprows=len(naglowek),
                     header=None, engine="python")

    # Kontrola: czy liczba kolumn w danych zgadza się z nagłówkiem
    if df.shape[1] != len(kolumny):
        raise ValueError(f"Nagłówek ma {len(kolumny)} kolumn, a dane {df.shape[1]}. "
                         "Wklej mi wynik diagnostyki.")
    df.columns = kolumny

    # Rok + dzień roku (1–366) -> data kalendarzowa
    df["Year"] = df["Year"].astype(int)
    df["Day"] = df["Day"].astype(int)
    if not df["Day"].between(1, 366).all():
        raise ValueError("Kolumna Day ma wartości spoza 1–366 — to nie jest dzień roku?")
    df["data"] = pd.to_datetime(df["Year"].astype(str), format="%Y") \
        + pd.to_timedelta(df["Day"] - 1, unit="D")
    df = df.set_index("data").drop(columns=["Year", "Day"])

    # Kontrola duplikatów dat
    duplikaty = df.index.duplicated()
    if duplikaty.any():
        raise ValueError(f"W pliku jest {duplikaty.sum()} powtórzonych dni — trzeba to obejrzeć.")

    # D003: wiersz z samymi zerami = brak danych
    kol_mocy = list(df.columns)
    same_zera = (df[kol_mocy] == 0).all(axis=1)
    df.loc[same_zera, kol_mocy] = np.nan
    # Pojedyncze zera lub wartości ujemne w innych wierszach też są niefizyczne -> NaN (zliczamy je w diagnostyce)
    df[kol_mocy] = df[kol_mocy].where(df[kol_mocy] > 0)

    # Uzupełnienie brakujących dat w kalendarzu (dni, których w ogóle nie ma w pliku) jako NaN
    pelny = pd.date_range(df.index.min(), df.index.max(), freq="D")
    df = df.reindex(pelny)
    df.index.name = "data"
    return df


def diagnostyka(sciezka: Path) -> None:
    """Wypisuje wszystko, co trzeba wiedzieć o pliku przed użyciem go w analizie."""
    print(f"Plik: {sciezka}")
    print(f"Rozmiar: {sciezka.stat().st_size:,} B")
    print(f"SHA-256: {sha256(sciezka)}   <- wpisz do data/README.md\n")

    naglowek, kolumny = czytaj_naglowek(sciezka)
    print(f"--- Nagłówek ({len(naglowek)} linii) ---")
    for linia in naglowek:
        print(linia)
    print(f"\nKolumny: {kolumny}\n")

    # Surowe zliczenia, zanim cokolwiek zamienimy na NaN
    surowe = pd.read_csv(sciezka, sep=r"\s+", skiprows=len(naglowek), header=None, engine="python")
    surowe.columns = kolumny
    moc = surowe.columns[2:]
    print(f"Wierszy danych w pliku: {len(surowe)}")
    print(f"Wiersze z samymi zerami (brak danych): {(surowe[moc] == 0).all(axis=1).sum()}")
    print(f"Pojedyncze wartości <= 0 w pozostałych wierszach: "
          f"{((surowe[moc] <= 0) & ~(surowe[moc] == 0).all(axis=1).values[:, None]).sum().sum()}\n")

    df = wczytaj_moc_no(sciezka)
    print(f"Zakres dat: {df.index.min().date()} – {df.index.max().date()}  ({len(df)} dni kalendarzowych)")
    for k in df.columns:
        n = df[k].notna().sum()
        print(f"  {k:>16}: dni z danymi {n:5d} ({100*n/len(df):5.1f}%), "
              f"min {df[k].min():.3e}, mediana {df[k].median():.3e}, max {df[k].max():.3e}")

    # Najdłuższe przerwy w danych (dla kolumny GlobalPower, jeśli istnieje)
    kol = "GlobalPower" if "GlobalPower" in df.columns else df.columns[0]
    brak = df[kol].isna()
    grupy = (brak != brak.shift()).cumsum()
    przerwy = brak[brak].groupby(grupy[brak]).agg(lambda s: (s.index.min(), len(s)))
    przerwy = sorted(przerwy.tolist(), key=lambda x: -x[1])[:10]
    print(f"\n10 najdłuższych przerw w {kol}:")
    for start, dlugosc in przerwy:
        print(f"  od {start.date()}  przez {dlugosc} dni")

    print("\n--- Pierwsze 5 i ostatnie 5 dni po wczytaniu ---")
    print(df.head().to_string())
    print(df.tail().to_string())


if __name__ == "__main__":
    plik = Path(sys.argv[1]) if len(sys.argv) > 1 else znajdz_plik_no()
    diagnostyka(plik)
