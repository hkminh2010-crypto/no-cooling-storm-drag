"""
potwierdzajacy_pobierz.py — pobranie danych dla tabeli testu potwierdzającego (D025), bez żadnych obliczeń.

Pobiera tylko to, czego wymaga przypisanie satelitów z D025 pkt 2 (wariant Swarm POD, wiersze W2):
  1. Sutton v2.3 ASCII z Zenodo (DOI 10.5281/zenodo.13287614): CHAMP 2006–2010, GRACE-A 2006–2012; MD5 z rekordu.
  2. Pliki dzienne ESA Swarm DISS (TU Delft) dla burz przypisanych do GRACE-A (TUD), GRACE-FO 1, Swarm C/A (POD):
     dni zachodzące na [t₀ − 120 h, t₀ + 72 h) ± 1 dzień (jak w inwentaryzacji), najnowsza wersja pliku dnia.
  3. OMNI2 godzinowe 2001–2024 z OMNIWeb (D026; SPDF niedostępny 2026-12-09) jako data/raw/omniweb/omni2_hour_YYYY.html;
     opcja --omni-spdf: pliki omni2_YYYY.dat z SPDF (2005–2024) jak dotąd.
Przypisanie satelity jest brane z flag pełnego pokrycia w results/inwentaryzacja_2006_2024_burze.csv
(sprawdzane ponownie w src/potwierdzajacy_dane.py).

Użycie:  python src/potwierdzajacy_pobierz.py [--bez-omni] [--tylko-omni] [--omni-spdf]
"""

import hashlib
import json
import sys
import urllib.parse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import inwentaryzacja_2006_2024 as inw  # noqa: E402

PLIK_INW = Path("results/inwentaryzacja_2006_2024_burze.csv")
FOLDER_OMNI = Path("data/raw")
URL_OMNI = "https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/"
# OMNIWeb (D026): zmienne 15, 16 (By, Bz GSM), 23 (N), 24 (V), 38 (Kp), 40 (Dst), 49 (ap), 50 (F10.7)
URL_OMNIWEB = ("https://omniweb.gsfc.nasa.gov/cgi/nx1.cgi?activity=retrieve&res=hour&spacecraft=omni2"
               "&start_date={r}0101&end_date={r}1231&vars=15&vars=16&vars=23&vars=24&vars=38&vars=40&vars=49&vars=50"
               "&scale=Linear&view=0&nsum=1&paper=0&table=0&imagex=640&imagey=480")
ZENODO = "https://zenodo.org/api/records/13287614"
# D025 pkt 2 — kolejność; Swarm: POD (D025), wiersze W2
KOLEJNOSC = ["S_CHAMP", "S_GRACEA", "T_GRACE1", "T_GRACEFO1", "T_SWC_POD", "T_SWA_POD"]
PRODUKTY_ESA = ("T_GRACE1", "T_GRACEFO1", "T_SWC_POD", "T_SWA_POD")
PLIK_LISTA = inw.FOLDER_ESA / "lista_swarm_diss_d025.txt"


def przypisanie() -> pd.DataFrame:
    out = pd.read_csv(PLIK_INW, parse_dates=["t0"])
    out["produkt"] = inw.przypisz(out, KOLEJNOSC, "w2")
    return out


def dni_burzy(t0: pd.Timestamp) -> pd.DatetimeIndex:
    return pd.date_range((t0 - pd.Timedelta(hours=120)).normalize() - pd.Timedelta(days=1),
                         (t0 + pd.Timedelta(hours=72)).normalize() + pd.Timedelta(days=1), freq="D")


def md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sutton():
    pliki = {f["key"]: f for f in json.loads(inw.curl([ZENODO]))["files"]}
    potrzebne = [f"Density_champ_3deg_{r}_v2.3.ascii.tar.gz" for r in range(2006, 2011)] + \
                [f"Density_graceA_3deg_{r}_v2.3.ascii.tar.gz" for r in range(2006, 2013)]
    inw.FOLDER_SUTTON.mkdir(parents=True, exist_ok=True)
    for n in potrzebne:
        cel = inw.FOLDER_SUTTON / n
        oczek = pliki[n]["checksum"].split(":")[1]
        if not cel.exists() or md5(cel) != oczek:
            cel.write_bytes(inw.curl([f"https://zenodo.org/api/records/13287614/files/{n}/content"]))
        assert md5(cel) == oczek, n
        print(f"Sutton {n}: MD5 OK", flush=True)


def esa(out: pd.DataFrame):
    inw.ESA = {k: v for k, v in inw.ESA.items() if k in PRODUKTY_ESA}
    inw.PLIK_LISTA_ESA = PLIK_LISTA
    lista = inw.lista_esa()
    zadania = []
    for prod in PRODUKTY_ESA:
        dni = set()
        for t0 in out.loc[out["produkt"] == prod, "t0"]:
            dni.update(dni_burzy(t0))
        zadania += lista[(lista["produkt"] == prod) & lista["dzien"].isin(dni)].to_dict("records")

    def jeden(w):
        cel = inw.FOLDER_ESA / w["produkt"] / w["plik"]
        if cel.exists() and cel.stat().st_size == w["rozmiar"]:
            return
        cel.parent.mkdir(parents=True, exist_ok=True)
        d = inw.curl([f"{inw.URL}?do=download&file={urllib.parse.quote(w['sciezka'])}"])
        if len(d) != w["rozmiar"]:
            raise RuntimeError(f"rozmiar {w['plik']}")
        cel.write_bytes(d)

    with ThreadPoolExecutor(4) as ex:
        for i, _ in enumerate(ex.map(jeden, zadania)):
            if i % 200 == 0:
                print(f"ESA {i}/{len(zadania)}", flush=True)
    print(f"ESA: {len(zadania)} plików", flush=True)


def omni():
    for rok in range(2005, 2025):
        cel = FOLDER_OMNI / f"omni2_{rok}.dat"
        if not cel.exists():
            cel.write_bytes(inw.curl([URL_OMNI + cel.name]))
        print(f"OMNI {cel.name}: {hashlib.sha256(cel.read_bytes()).hexdigest()}", flush=True)
    cel = FOLDER_OMNI / "omni2.text"
    if not cel.exists():
        cel.write_bytes(inw.curl([URL_OMNI + "omni2.text"]))


def omniweb():
    folder = FOLDER_OMNI / "omniweb"
    folder.mkdir(parents=True, exist_ok=True)
    for rok in range(2001, 2025):
        cel = folder / f"omni2_hour_{rok}.html"
        if not cel.exists():
            cel.write_bytes(inw.curl([URL_OMNIWEB.format(r=rok)]))
        print(f"OMNIWeb {cel.name}: {hashlib.sha256(cel.read_bytes()).hexdigest()}", flush=True)


if __name__ == "__main__":
    if "--tylko-omni" in sys.argv:
        omniweb()
        sys.exit()
    out = przypisanie()
    print(out["produkt"].value_counts(dropna=False).to_string(), flush=True)
    sutton()
    esa(out)
    if "--bez-omni" not in sys.argv:
        omni() if "--omni-spdf" in sys.argv else omniweb()
