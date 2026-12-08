"""
yaw.py — okresy orientacji (yaw) satelity TIMED wyznaczone z samego pliku SABER.

Zasada (sprawdzona na danych w etapie 1, nie założona):
    MeasuredPower = Pow_NH0-55 + Pow_SH0-55 + (ten pas 55–90°, który SABER widział).
Pas 55–90°, który NIE wchodzi do MeasuredPower, jest interpolowany (README PDF, §4.0).
Stąd dla każdego dnia:
    'N'   — mierzony PowNH_55-90 (orientacja północna, pokrycie ok. 54°S–82°N),
    'S'   — mierzony Pow_SH55-90 (orientacja południowa, ok. 82°S–54°N),
    'oba' — MeasuredPower zawiera oba pasy (= GlobalPower); występuje pojedynczo co ~60 dni,
            czyli w dniu manewru,
    NaN   — brak danych.

Użycie:
    python src/yaw.py            # zapisuje data/yaw_okresy.csv i wypisuje podsumowanie
    from yaw import klasyfikuj_dni, wyznacz_okresy
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from saber import wczytaj_moc_no  # noqa: E402

PLIK_OKRESY = Path("data/yaw_okresy.csv")
# Dane mają 7 cyfr znaczących; różnicę liczymy względem MeasuredPower, więc błąd zaokrągleń
# jest rzędu 1e-7. Próg 1e-5 zostawia duży zapas, a błędne warianty różnią się o >1e-2.
TOLERANCJA = 1e-5

NAZWY = {"N": "północna", "S": "południowa"}


def klasyfikuj_dni(df: pd.DataFrame) -> pd.DataFrame:
    """Zwraca DataFrame (indeks = data) z kolumnami:
    klasa ('N' / 'S' / 'oba' / NaN) oraz blad (najmniejsza względna niezgodność wariantu)."""
    pas = df["MeasuredPower"] - df["Pow_NH0-55"] - df["Pow_SH0-55"]
    N, S = df["PowNH_55-90"], df["Pow_SH55-90"]
    bledy = pd.DataFrame({
        "N": (pas - N).abs() / df["MeasuredPower"],
        "S": (pas - S).abs() / df["MeasuredPower"],
        "oba": (pas - N - S).abs() / df["MeasuredPower"],
    })
    wynik = pd.DataFrame(index=df.index)
    ok = bledy.notna().all(axis=1)
    wynik["klasa"] = pd.Series(np.nan, index=df.index, dtype=object)
    wynik.loc[ok, "klasa"] = bledy[ok].idxmin(axis=1)
    wynik["blad"] = bledy.min(axis=1)
    # Drugi najlepszy wariant — żeby sprawdzić, że wybór był jednoznaczny
    wynik["blad_drugi"] = bledy.apply(lambda r: np.sort(r.values)[1] if r.notna().all() else np.nan, axis=1)
    niejasne = ok & (wynik["blad"] > TOLERANCJA)
    if niejasne.any():
        raise ValueError(f"{niejasne.sum()} dni nie pasuje do żadnego wariantu (próg {TOLERANCJA}): "
                         f"{list(wynik.index[niejasne].date)[:10]}")
    return wynik


def wyznacz_okresy(klasa: pd.Series) -> pd.DataFrame:
    """Łączy dni w okresy jednej orientacji.

    - Dzień 'oba' (manewr) zamyka okres i nie należy do żadnego okresu.
    - Luka w danych między dniami tej samej orientacji (bez dnia 'oba') NIE dzieli okresu.
    - Jeśli orientacja zmienia się w luce (bez dnia 'oba'), granica jest niepewna:
      okres kończy się na ostatnim dniu z danymi, następny zaczyna na pierwszym.
    """
    k = klasa.dropna()
    wiersze = []
    biezacy = None          # [orientacja, poczatek, koniec, dni_z_danymi]
    manewr_przed = None     # data dnia 'oba' bezpośrednio przed okresem
    for dzien, c in k.items():
        if c == "oba":
            if biezacy:
                wiersze.append(biezacy + [manewr_przed])
                biezacy = None
            manewr_przed = dzien
            continue
        if biezacy and biezacy[0] == c:
            biezacy[2] = dzien
            biezacy[3] += 1
        else:
            if biezacy:
                wiersze.append(biezacy + [manewr_przed])
                manewr_przed = None
            biezacy = [c, dzien, dzien, 1]
    if biezacy:
        wiersze.append(biezacy + [manewr_przed])

    ok = pd.DataFrame(wiersze, columns=["kod", "poczatek", "koniec", "dni_z_danymi", "manewr_przed"])
    ok["orientacja"] = ok["kod"].map(NAZWY)
    ok["dlugosc_dni"] = (ok["koniec"] - ok["poczatek"]).dt.days + 1
    ok["dni_brak"] = ok["dlugosc_dni"] - ok["dni_z_danymi"]

    # Dzień manewru po okresie = manewr_przed następnego okresu, jeśli przylega
    ok["manewr_po"] = ok["manewr_przed"].shift(-1)
    # Pewność granic: granica jest pewna, gdy między końcem poprzedniego okresu a początkiem
    # następnego nie ma ani jednego dnia bez danych (są tam tylko dni 'oba' albo nic).
    brak = klasa.isna()
    def bez_luki(od, do):
        srodek = brak.loc[od + pd.Timedelta(days=1): do - pd.Timedelta(days=1)]
        return not srodek.any()
    granica = [bez_luki(ok.loc[i - 1, "koniec"], ok.loc[i, "poczatek"]) for i in ok.index[1:]]
    ok["poczatek_pewny"] = [False] + granica
    ok["koniec_pewny"] = granica + [False]
    # Okresy ucięte początkiem / końcem pliku
    ok["uciety"] = False
    ok.loc[ok.index[0], "uciety"] = True
    ok.loc[ok.index[-1], "uciety"] = True
    # Kontrola naprzemienności N/S
    ok["naprzemiennie"] = ok["kod"] != ok["kod"].shift(1)
    ok.loc[ok.index[0], "naprzemiennie"] = True

    kolumny = ["poczatek", "koniec", "orientacja", "dlugosc_dni", "dni_z_danymi", "dni_brak",
               "manewr_przed", "manewr_po", "poczatek_pewny", "koniec_pewny", "uciety", "naprzemiennie"]
    ok = ok[kolumny]
    for c in ("poczatek", "koniec", "manewr_przed", "manewr_po"):
        ok[c] = pd.to_datetime(ok[c]).dt.date
    return ok


def faza_yaw(klasa: pd.Series, okresy: pd.DataFrame) -> pd.DataFrame:
    """Dla każdego dnia kalendarzowego: numer okresu, orientacja i dzień od początku okresu (0, 1, ...).
    Dni manewru i dni poza okresami dostają NaN."""
    wynik = pd.DataFrame(index=klasa.index, columns=["okres", "orientacja", "dzien_okresu"], dtype=object)
    for i, r in okresy.iterrows():
        zakres = pd.date_range(r["poczatek"], r["koniec"], freq="D")
        wynik.loc[zakres, "okres"] = i
        wynik.loc[zakres, "orientacja"] = r["orientacja"]
        wynik.loc[zakres, "dzien_okresu"] = np.arange(len(zakres))
    wynik["dzien_okresu"] = pd.to_numeric(wynik["dzien_okresu"])
    wynik["okres"] = pd.to_numeric(wynik["okres"])
    return wynik


def main() -> None:
    df = wczytaj_moc_no()
    kl = klasyfikuj_dni(df)
    licz = kl["klasa"].value_counts(dropna=False)
    print("Klasyfikacja dni:", licz.to_dict())
    print(f"Największa niezgodność wybranego wariantu: {kl['blad'].max():.2e} "
          f"(próg {TOLERANCJA:.0e}); najmniejsza niezgodność drugiego wariantu: {kl['blad_drugi'].min():.2e}")

    okresy = wyznacz_okresy(kl["klasa"])
    okresy.to_csv(PLIK_OKRESY, index=False)
    print(f"Okresów: {len(okresy)}; zapisano {PLIK_OKRESY}")
    print(f"Naprzemienność N/S złamana: {(~okresy['naprzemiennie']).sum()} razy")
    print(f"Granice niepewne (zmiana w luce danych): początek {(~okresy['poczatek_pewny']).sum()}, "
          f"koniec {(~okresy['koniec_pewny']).sum()} (w tym okresy ucięte plikiem: {okresy['uciety'].sum()})")


if __name__ == "__main__":
    main()
