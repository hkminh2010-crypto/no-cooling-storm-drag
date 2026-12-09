"""
potwierdzenie_pobierz.py — pobiera dzienne pliki ESA Swarm DISS (TU Delft / ESA DNS) potrzebne do tabeli testu
potwierdzającego: dla każdej burzy przypisanej (D025 pkt 2, W2) do GRACE-A-TUD, GRACE-FO lub Swarm (POD C i A)
dni UTC zachodzące na [t₀ − 120 h, t₀ + 72 h) z zapasem 1 dnia. Zapis: data/raw/esa_dns/<produkt>/<plik>
(jak src/inwentaryzacja_2006_2024.py; najnowsza wersja pliku dla dnia; rozmiar sprawdzany z listą serwera).
Archiwa Suttona v2.3 pobiera się osobno (data/README.md). Skrypt nie czyta wartości gęstości.

Użycie:  python src/potwierdzenie_pobierz.py
"""

import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import inwentaryzacja_2006_2024 as inw  # noqa: E402

KOLEJNOSC_D025 = ["S_CHAMP", "S_GRACEA", "T_GRACE1", "T_GRACEFO1", ("T_SWC_POD", "T_SWA_POD")]


def potrzebne() -> pd.DataFrame:
    burze = pd.read_csv(inw.PLIK_WYNIK, parse_dates=["t0"])
    burze["sat"] = inw.przypisz(burze, KOLEJNOSC_D025, "w2")
    wiersze = []
    for _, b in burze.dropna(subset=["sat"]).iterrows():
        if b.sat.startswith("S_"):
            continue
        dni = pd.date_range((b.t0 - pd.Timedelta(hours=120)).normalize() - pd.Timedelta(days=1),
                            (b.t0 + pd.Timedelta(hours=72)).normalize() + pd.Timedelta(days=1), freq="D")
        for prod in b.sat.split("|"):
            wiersze += [{"produkt": prod, "dzien": d} for d in dni]
    return pd.DataFrame(wiersze).drop_duplicates()


def pobierz(r) -> str:
    cel = inw.FOLDER_ESA / r.produkt / r.plik
    if cel.exists() and cel.stat().st_size == r.rozmiar:
        return "jest"
    cel.parent.mkdir(parents=True, exist_ok=True)
    dane = inw.curl([f"{inw.URL}?do=download&file={inw.urllib.parse.quote(r.sciezka)}"])
    if len(dane) != r.rozmiar:
        raise RuntimeError(f"rozmiar {r.plik}: {len(dane)} ≠ {r.rozmiar}")
    cel.write_bytes(dane)
    return "pobrany"


def main() -> None:
    lista = inw.lista_esa()
    pot = potrzebne()
    do = pot.merge(lista, on=["produkt", "dzien"], how="left")
    brak = do["plik"].isna()
    print(f"potrzebnych dni-plików: {len(do)}; brak na serwerze: {int(brak.sum())}")
    print(do[~brak].groupby("produkt").size().to_string())
    with ThreadPoolExecutor(8) as ex:
        st = list(ex.map(pobierz, do[~brak].itertuples()))
    print(pd.Series(st).value_counts().to_string())


if __name__ == "__main__":
    main()
