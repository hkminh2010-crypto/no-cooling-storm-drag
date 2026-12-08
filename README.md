# Anomalia chłodzenia NO a reakcja termosfery na burze geomagnetyczne

Samodzielny projekt badawczy (obliczeniowy, Python). Pełny plan: `notes/plan.md`.

## Struktura

```
data/raw/      surowe pliki pobrane ze źródeł (nie są w Git, patrz data/README.md)
data/          (później) dane przetworzone
src/           skrypty .py
notes/         plan, decyzje metodologiczne, notatki z literatury
results/       wykresy i tabele wyników
```

## Jak uruchomić (etap 0)

```
python -m venv .venv
# Windows:  .venv\Scripts\activate     macOS/Linux:  source .venv/bin/activate
pip install -r requirements.txt

python src/saber.py                 # diagnostyka pliku SABER (format, zakres dat, braki)
python src/etap0_wykres_no.py       # wykres dziennej mocy NO 2002–2024
```

Wszystkie skrypty uruchamiamy z głównego folderu repozytorium.
