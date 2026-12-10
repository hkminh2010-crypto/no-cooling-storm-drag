"""
esa_naglowki.py — wersja zbiorów TU Delft/ESA odczytana z nagłówków plików (atrybuty globalne CDF), do opisu danych w artykule.

Dla każdego produktu ESA użytego w teście potwierdzającym (results/potwierdzajacy_pliki.csv):
  1. wersje plików z nazw (ostatnie 4 cyfry) — sprawdzam, że w produkcie jest dokładnie jedna;
  2. pierwszy użyty plik produktu: atrybuty globalne CDF (TITLE, ORIGINAL_PRODUCT_NAME, PROCESSING_CENTRE, SOFTWARE_VERSION,
     INPUT_FILES, CREATOR, DESCRIPTION ...). Plik brany z data/raw/esa_dns/<produkt>/, a gdy go nie ma — pobierany ze
     Swarm DISS (bez zapisu na dysk).
Wynik: results/esa_naglowki.txt.

Uwaga: serwer swarm-diss.eo.esa.int nie wysyła certyfikatu pośredniego. Jeśli curl zgłasza „unable to get local issuer
certificate”, ustaw ESA_CA na plik PEM z zaufanymi CA uzupełnionymi o certyfikat pośredni Sectigo Public Server
Authentication CA OV R36 (adres w polu AIA certyfikatu serwera). Weryfikacja TLS pozostaje włączona.
"""
import io
import json
import os
import subprocess
import tempfile
import urllib.parse
import zipfile
from pathlib import Path

import cdflib
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
URL = "https://swarm-diss.eo.esa.int/"
FOLDER = {
    "T_GRACE1": "swarm/Multimission/GRACE/DNS/Sat_1/{rok}/",
    "T_GRACEFO1": "swarm/Multimission/GRACE-FO/DNS/Sat_1/{rok}/",
    "T_SWC_POD": "swarm/Level2daily/Latest_baselines/DNS/POD/Sat_C/",
    "T_SWA_POD": "swarm/Level2daily/Latest_baselines/DNS/POD/Sat_A/",
}


def pobierz(sciezka: str) -> bytes:
    ca = ["--cacert", os.environ["ESA_CA"]] if os.environ.get("ESA_CA") else []
    u = f"{URL}?do=download&file={urllib.parse.quote(sciezka)}"
    return subprocess.run(["curl", "-sS", "-f", "--retry", "3", "-m", "300", *ca, u], capture_output=True, check=True).stdout


def atrybuty(plik: str, dane: bytes) -> dict:
    if plik.endswith(".ZIP"):
        with zipfile.ZipFile(io.BytesIO(dane)) as z:
            dane = z.read(next(n for n in z.namelist() if n.endswith(".cdf")))
    with tempfile.NamedTemporaryFile(suffix=".cdf") as f:
        f.write(dane)
        f.flush()
        return cdflib.CDF(f.name).globalattsget()


def main():
    pl = pd.read_csv(ROOT / "results/potwierdzajacy_pliki.csv")
    pl = pl[pl["produkt"].isin(FOLDER)]
    linie = ["Wersja zbiorów TU Delft/ESA z nagłówków plików (atrybuty globalne CDF); src/esa_naglowki.py", ""]
    for prod, d in pl.groupby("produkt", sort=False):
        wersje = sorted(d["plik"].str.extract(r"_(\d{4})\.(?:cdf|ZIP)$")[0].unique())
        plik = sorted(d["plik"])[0]
        lok = ROOT / "data/raw/esa_dns" / prod / plik
        dane = lok.read_bytes() if lok.exists() else pobierz(FOLDER[prod].format(rok=plik.split("__")[1][:4]) + plik)
        linie += [f"== {prod}: {len(d)} plików, wersje plików w nazwach: {', '.join(wersje)}",
                  f"   plik odczytany: {plik} ({'lokalny' if lok.exists() else 'pobrany ze Swarm DISS'})"]
        for k, v in atrybuty(plik, dane).items():
            if k in ("TITLE", "FILE_NAME"):
                continue
            linie.append(f"   {k} = {json.dumps(v, ensure_ascii=False)}")
        linie.append("")
    (ROOT / "results/esa_naglowki.txt").write_text("\n".join(linie), encoding="utf-8")
    print("\n".join(linie))


if __name__ == "__main__":
    main()
