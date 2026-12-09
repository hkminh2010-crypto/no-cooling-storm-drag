"""
omni.py — wczytywanie godzinowych danych OMNI2 (NASA SPDF) z rocznych plików omni2_YYYY.dat.

Użycie:
    python src/omni.py                  # diagnostyka: zakres, braki, SHA-256 plików
    from omni import wczytaj_omni       # DataFrame z indeksem godzinowym (UTC)

Format i kody braku danych są wzięte z oficjalnego opisu omni2.text
(https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2.text, kopia w data/raw/).
Numery słów (kolumn) poniżej to numery WORD z tego opisu, liczone od 1.
Uwaga: kod braku ma tyle dziewiątek, ile mieści format pola, i NIE jest taki sam dla
wszystkich zmiennych (np. prędkość: 9999., Dst: 99999), więc podajemy go jawnie.
"""

import hashlib
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd

FOLDER_RAW = Path("data/raw")
LATA_PILOTAZU = range(2002, 2006)
LICZBA_SLOW = 55  # tyle pól ma każdy wiersz omni2_YYYY.dat (omni2.text)

# nazwa w DataFrame: (numer słowa z omni2.text, kod braku danych z omni2.text, opis)
ZMIENNE = {
    "By_GSM": (16, 999.9, "By GSM [nT]"),
    "Bz_GSM": (17, 999.9, "Bz GSM [nT]"),
    "N":      (24, 999.9, "gęstość protonów [cm^-3]"),
    "V":      (25, 9999.0, "prędkość wiatru słonecznego [km/s]"),
    "Kp10":   (39, 99, "Kp×10 (np. 3+ = 33)"),
    "Dst":    (41, 99999, "Dst [nT], Kyoto"),
    "ap":     (50, 999, "ap [nT]"),
    "F107":   (51, 999.9, "F10.7 [sfu]"),
}


def sha256(sciezka: Path) -> str:
    h = hashlib.sha256()
    with open(sciezka, "rb") as f:
        for blok in iter(lambda: f.read(1 << 20), b""):
            h.update(blok)
    return h.hexdigest()


# Zapasowe źródło (2026-12-09, SPDF niedostępny: zerwane połączenia): ten sam zbiór OMNI2 godzinowy z interfejsu
# OMNIWeb (https://omniweb.gsfc.nasa.gov/cgi/nx1.cgi, res=hour, spacecraft=omni2), zapisany bez zmian jako
# data/raw/omniweb/omni2_hour_YYYY.html. Numery zmiennych OMNIWeb = numer słowa z omni2.text − 1; kolejność
# kolumn listingu = kolejność w ZMIENNE; kody braku jak w omni2.text. Plik SPDF, jeśli jest, ma pierwszeństwo.
FOLDER_OMNIWEB = FOLDER_RAW / "omniweb"


def plik_omniweb(rok: int, folder: Path = FOLDER_RAW) -> Path:
    return folder / "omniweb" / f"omni2_hour_{rok}.html"


def wczytaj_omniweb(p: Path) -> pd.DataFrame:
    linie = [l for l in p.read_text(encoding="ascii").splitlines() if l[:4].isdigit() and l[4:5] == " "]
    surowe = pd.read_csv(io.StringIO("\n".join(linie)), sep=r"\s+", header=None, engine="c")
    if surowe.shape[1] != 3 + len(ZMIENNE):
        raise ValueError(f"{p.name}: {surowe.shape[1]} kolumn zamiast {3 + len(ZMIENNE)}")
    czas = (pd.to_datetime(surowe[0].astype(str), format="%Y")
            + pd.to_timedelta(surowe[1] - 1, unit="D") + pd.to_timedelta(surowe[2], unit="h"))
    df = pd.DataFrame(index=pd.DatetimeIndex(czas, name="czas_utc"))
    for j, (nazwa, (_, kod, _)) in enumerate(ZMIENNE.items()):
        kol = surowe[3 + j].to_numpy(dtype=float, copy=True)
        kol[np.isclose(kol, kod)] = np.nan
        df[nazwa] = kol
    return df


def pliki_omni(lata=LATA_PILOTAZU, folder: Path = FOLDER_RAW) -> list[Path]:
    pliki = [folder / f"omni2_{rok}.dat" if (folder / f"omni2_{rok}.dat").exists() or not plik_omniweb(rok, folder).exists()
             else plik_omniweb(rok, folder) for rok in lata]
    brak = [p.name for p in pliki if not p.exists()]
    if brak:
        sys.exit(f"Brak plików OMNI w {folder.resolve()}: {', '.join(brak)}.\n"
                 "Pobierz je (adresy w data/README.md) i zapisz bez zmiany nazwy.")
    return pliki


def wczytaj_omni(lata=LATA_PILOTAZU, folder: Path = FOLDER_RAW) -> pd.DataFrame:
    """Zwraca DataFrame z indeksem godzinowym (UTC, początek godziny) i kolumnami z ZMIENNE.
    Kody braku danych są zamienione na NaN. Sprawdza, że godziny są ciągłe i bez powtórzeń."""
    czesci = []
    for p in pliki_omni(lata, folder):
        if p.suffix == ".html":
            czesci.append(wczytaj_omniweb(p))
            continue
        surowe = pd.read_csv(p, sep=r"\s+", header=None, engine="c")
        if surowe.shape[1] != LICZBA_SLOW:
            raise ValueError(f"{p.name}: {surowe.shape[1]} kolumn zamiast {LICZBA_SLOW}")
        czas = (pd.to_datetime(surowe[0].astype(str), format="%Y")
                + pd.to_timedelta(surowe[1] - 1, unit="D")
                + pd.to_timedelta(surowe[2], unit="h"))
        df = pd.DataFrame(index=pd.DatetimeIndex(czas, name="czas_utc"))
        for nazwa, (slowo, kod, _) in ZMIENNE.items():
            kol = surowe[slowo - 1].to_numpy(dtype=float, copy=True)
            kol[np.isclose(kol, kod)] = np.nan
            df[nazwa] = kol
        czesci.append(df)
    df = pd.concat(czesci)
    oczekiwane = pd.date_range(df.index[0], df.index[-1], freq="h")
    if not df.index.equals(oczekiwane):
        raise ValueError("Godziny OMNI nie są ciągłe albo się powtarzają.")
    return df


def main():
    for p in pliki_omni():
        print(f"{p.name}  SHA-256 {sha256(p)}")
    opis = FOLDER_RAW / "omni2.text"
    if opis.exists():
        print(f"{opis.name}  SHA-256 {sha256(opis)}")
    df = wczytaj_omni()
    print(f"\nZakres: {df.index[0]} … {df.index[-1]}, {len(df)} godzin "
          f"({len(df) / 24:.0f} dni)")
    print("\nzmienna   braki   %braków      min       max")
    for nazwa in ZMIENNE:
        s = df[nazwa]
        print(f"{nazwa:7s} {s.isna().sum():7d} {100 * s.isna().mean():8.2f} "
              f"{s.min():9.1f} {s.max():9.1f}")


if __name__ == "__main__":
    main()
