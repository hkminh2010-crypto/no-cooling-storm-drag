"""
burze.py — katalog burz geomagnetycznych 2002–2005 z godzinowego Dst (OMNI2).

Definicja z planu (notes/plan.md, §5.2), stosowana DOSŁOWNIE:
    burza = ciągły odcinek godzin z Dst ≤ −50 nT; t₀ = pierwsza godzina odcinka.
Łączenie odcinków rozdzielonych krótką przerwą to opcja (--laczenie X), domyślnie wyłączona,
bo reguła łączenia nie jest jeszcze zapisana w notes/decyzje.md (propozycja D004).

Użycie:
    python src/burze.py                 # katalog bez łączenia -> results/katalog_burz_2002_2005.csv
    python src/burze.py --laczenie 24   # łączy odcinki z przerwą ≤ 24 h (zapis do osobnego pliku)

Kolumny katalogu:
    t0, koniec              pierwsza i ostatnia godzina z Dst ≤ próg (UTC)
    trwanie_h               koniec − t0 + 1
    dst_min, czas_dst_min   minimum Dst w odcinku
    przerwa_od_konca_h      godziny z Dst > próg między końcem poprzedniej burzy a t₀
    od_poczatku_poprz_h     t₀ − t₀ poprzedniej burzy [h]
    po_poprz_od_konca       przerwa_od_konca_h < 72  (burza „bezpośrednio po” — wariant D005)
    po_poprz_od_poczatku    od_poczatku_poprz_h < 72 (wariant alternatywny)
    izolowana               not po_poprz_od_konca
    orientacja_dzien_m1     orientacja TIMED w dniu −1 (data/yaw_okresy.csv)
    okno30_jeden_okres      dni −30…−1 leżą w jednym okresie orientacji
    okno3_jeden_okres       dni −3…−1 leżą w jednym okresie orientacji
    dni_od_poczatku_okresu  dni od początku okresu orientacji do dnia −1 (włącznie)
    saber_pelne_okno30      dzień −30 nie wcześniej niż pierwszy dzień danych SABER (2002-01-25)
Dni liczone od daty t₀ (UTC): dzień −1 = dzień kalendarzowy przed dniem t₀.
Pierwsza burza w danych nie ma poprzedniczki w pliku (przed 2002 nie wczytujemy),
więc ma puste kolumny przerw i jest liczona jako izolowana.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from omni import wczytaj_omni  # noqa: E402

PROG_DST = -50.0
OKNO_PO_POPRZ_H = 72
PLIK_OKRESY = Path("data/yaw_okresy.csv")
POCZATEK_SABER = pd.Timestamp("2002-01-25")
FOLDER_WYNIKI = Path("results")


def odcinki_ponizej_progu(dst: pd.Series, prog: float = PROG_DST) -> pd.DataFrame:
    """Ciągłe odcinki godzin z dst ≤ prog. Zwraca DataFrame (t0, koniec)."""
    if dst.isna().any():
        raise ValueError("Dst ma braki — definicja odcinków wymaga pełnej serii.")
    pod = (dst <= prog).to_numpy().astype(int)
    zmiany = np.diff(np.concatenate([[0], pod, [0]]))
    starty = np.flatnonzero(zmiany == 1)
    konce = np.flatnonzero(zmiany == -1) - 1
    return pd.DataFrame({"t0": dst.index[starty], "koniec": dst.index[konce]})


def polacz(odcinki: pd.DataFrame, max_przerwa_h: int) -> pd.DataFrame:
    """Łączy kolejne odcinki, jeśli między nimi jest ≤ max_przerwa_h godzin powyżej progu."""
    wynik = [odcinki.iloc[0].to_dict()]
    for _, o in odcinki.iloc[1:].iterrows():
        przerwa = (o["t0"] - wynik[-1]["koniec"]) / pd.Timedelta(hours=1) - 1
        if przerwa <= max_przerwa_h:
            wynik[-1]["koniec"] = o["koniec"]
        else:
            wynik.append(o.to_dict())
    return pd.DataFrame(wynik)


def opisz(odcinki: pd.DataFrame, dst: pd.Series) -> pd.DataFrame:
    kat = odcinki.copy()
    h = pd.Timedelta(hours=1)
    kat["trwanie_h"] = ((kat["koniec"] - kat["t0"]) / h + 1).astype(int)
    kat["dst_min"] = [dst.loc[a:b].min() for a, b in zip(kat["t0"], kat["koniec"])]
    kat["czas_dst_min"] = [dst.loc[a:b].idxmin() for a, b in zip(kat["t0"], kat["koniec"])]
    kat["przerwa_od_konca_h"] = (kat["t0"] - kat["koniec"].shift()) / h - 1
    kat["od_poczatku_poprz_h"] = (kat["t0"] - kat["t0"].shift()) / h
    kat["po_poprz_od_konca"] = kat["przerwa_od_konca_h"] < OKNO_PO_POPRZ_H
    kat["po_poprz_od_poczatku"] = kat["od_poczatku_poprz_h"] < OKNO_PO_POPRZ_H
    kat["izolowana"] = ~kat["po_poprz_od_konca"]
    return kat


def dodaj_yaw(kat: pd.DataFrame, plik_okresy: Path = PLIK_OKRESY) -> pd.DataFrame:
    okresy = pd.read_csv(plik_okresy, parse_dates=["poczatek", "koniec"])

    def okres_dnia(dzien):
        trafione = okresy[(okresy["poczatek"] <= dzien) & (okresy["koniec"] >= dzien)]
        return trafione.index[0] if len(trafione) else None

    orient, ok30, ok3, od_pocz = [], [], [], []
    for t0 in kat["t0"]:
        d0 = t0.normalize()
        dm1, dm3, dm30 = (d0 - pd.Timedelta(days=k) for k in (1, 3, 30))
        o = okres_dnia(dm1)
        orient.append(okresy.loc[o, "orientacja"] if o is not None else None)
        ok30.append(o is not None and okresy.loc[o, "poczatek"] <= dm30)
        ok3.append(o is not None and okresy.loc[o, "poczatek"] <= dm3)
        od_pocz.append((dm1 - okresy.loc[o, "poczatek"]).days + 1 if o is not None else np.nan)
    kat["orientacja_dzien_m1"] = orient
    kat["okno30_jeden_okres"] = ok30
    kat["okno3_jeden_okres"] = ok3
    kat["dni_od_poczatku_okresu"] = od_pocz
    kat["saber_pelne_okno30"] = (kat["t0"].dt.normalize() - pd.Timedelta(days=30)) >= POCZATEK_SABER
    return kat


def zbuduj_katalog(dst: pd.Series, laczenie_h: int | None = None) -> pd.DataFrame:
    odc = odcinki_ponizej_progu(dst)
    if laczenie_h is not None:
        odc = polacz(odc, laczenie_h)
    kat = dodaj_yaw(opisz(odc, dst))
    kat.insert(0, "id", range(1, len(kat) + 1))
    return kat


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--laczenie", type=int, default=None,
                    help="łącz odcinki z przerwą ≤ X h (domyślnie: bez łączenia, jak w planie)")
    args = ap.parse_args()

    dst = wczytaj_omni()["Dst"]
    kat = zbuduj_katalog(dst, args.laczenie)

    FOLDER_WYNIKI.mkdir(exist_ok=True)
    nazwa = ("katalog_burz_2002_2005.csv" if args.laczenie is None
             else f"katalog_burz_2002_2005_laczenie{args.laczenie}h.csv")
    kat.to_csv(FOLDER_WYNIKI / nazwa, index=False)

    iz = kat[kat["izolowana"]]
    print(f"Zapisano {FOLDER_WYNIKI / nazwa}")
    print(f"Burz: {len(kat)}; mediana trwania {kat['trwanie_h'].median():.0f} h; "
          f"1-godzinnych: {(kat['trwanie_h'] == 1).sum()}; najsilniejsza: "
          f"{kat['dst_min'].min():.0f} nT ({kat.loc[kat['dst_min'].idxmin(), 't0']})")
    print(f"Bezpośrednio po poprzedniej (< 3 dni): od końca {kat['po_poprz_od_konca'].sum()}, "
          f"od początku {kat['po_poprz_od_poczatku'].sum()}; izolowanych: {len(iz)}")
    print(f"Okno −30…−1 w jednym okresie yaw: wszystkie {kat['okno30_jeden_okres'].sum()}/{len(kat)}, "
          f"izolowane {iz['okno30_jeden_okres'].sum()}/{len(iz)}")
    print(f"Okno −3…−1 w jednym okresie yaw:  wszystkie {kat['okno3_jeden_okres'].sum()}/{len(kat)}, "
          f"izolowane {iz['okno3_jeden_okres'].sum()}/{len(iz)}")
    print(f"Izolowane bez pełnego okna SABER −30…−1: {(~iz['saber_pelne_okno30']).sum()}")

    print("\nWpływ reguły łączenia (do decyzji D004):")
    print("łączę przerwy ≤ [h] | zdarzeń | izolowanych")
    for x in (0, 6, 24, 72):
        k = zbuduj_katalog(dst, x)
        print(f"{x:19d} | {len(k):7d} | {k['izolowana'].sum():11d}")


if __name__ == "__main__":
    main()
