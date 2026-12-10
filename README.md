# Pre-storm nitric oxide cooling and storm-time thermospheric density

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25040509.svg)](https://doi.org/10.5281/zenodo.25040509)

Code, results and manuscript for the preprint

> Hoang, K. M. (2026). *Does pre-storm nitric oxide cooling improve storm-time thermospheric density
> prediction? A pre-specified test on 269 geomagnetic storms.* ESS Open Archive (preprint). https://doi.org/10.5281/zenodo.25046042

Code and results are archived at Zenodo: https://doi.org/10.5281/zenodo.25040509 (all versions; resolves to the latest).
Repository: https://github.com/hkminh2010-crypto/no-cooling-storm-drag

**Result in one sentence.** Adding a pre-storm anomaly of SABER nitric oxide (NO) cooling power (A_NO) to a
baseline model of the storm-time density response did not improve out-of-sample prediction in a confirmatory test on
269 storms (2006–2024); the outcome is **INCONCLUSIVE** under the pre-specified rules, and an effect larger than about
3.9% of density per standard deviation of A_NO (lower 90% bound, confirmatory sample; 3.2% when
scaled by the pilot standard deviation) is unlikely. All numbers are in `results/`; the manuscript is
`paper/manuscript.pdf`.

**About "pre-specified".** The analysis plan and every methodological decision were recorded, with dates, in an
internal decision log kept under version control (`notes/decyzje.md`, in Polish; plan in `notes/plan.md`). This is
**not** a formal preregistration on an external registry. Some entries were written after the fact; they are marked
as such in the log and listed in the manuscript (Methods, "Procedure and decision log").

**AI assistance.** Code, analyses and manuscript text were prepared with substantial assistance from an AI system
(Claude, Anthropic). The author made or approved the methodological decisions recorded in the decision log, reviewed
the outputs and takes responsibility for the content.

## Repository layout

```
src/        analysis scripts (comments and console output mostly in Polish)
results/    every number, table and figure produced by src/ (text, CSV, PNG/PDF)
paper/      LaTeX manuscript, bibliography, number macros, tests
notes/      plan.md (analysis plan) and decyzje.md (decision log), in Polish
data/       data/README.md: sources, download dates and SHA-256 of every raw file
data/raw/   raw data (not in Git, except two frozen files, see below)
```

Run every command from the repository root.

## 1. Environment

```
python3.13 -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -r requirements.txt
export PYMSIS_SPACE_WEATHER_FILE=data/raw/SW-All.csv    # Windows: set PYMSIS_SPACE_WEATHER_FILE=...
```

`requirements.txt` pins the exact package versions used. With these versions, re-running the pilot models
(`src/pilotaz_modele.py --dane-rzeczywiste`), the confirmatory models (`src/potwierdzajacy_modele.py
--dane-rzeczywiste`) and the Halloween 2003 case study (`src/halloween_2003.py`) gave files byte-identical to those in
`results/`. The full chain from raw downloads was run step by step during the project, not end-to-end in a single
fresh run; see "Known reproducibility caveats" below.

Building the manuscript also needs a TeX distribution with `latexmk`, `pdflatex`, `bibtex` and the `apacite`
and `tikz` packages (e.g. TeX Live).

## 2. Data

Raw data are public but large and are not stored in Git. `data/README.md` lists, for every file, the URL, the download
date and the SHA-256 checksum. Two files are frozen in Git because their providers overwrite them:

- `data/raw/SABER_NO_POWER_20261201.txt`: SABER daily NO cooling power, Version 2.0 (decision D017);
- `data/raw/SW-All.csv`: CelesTrak space-weather indices used by pymsis (decision D020).

To download:

| Data | How |
|---|---|
| OMNI2 hourly, 2001–2024 | from NASA SPDF (`omni2_YYYY.dat`) or from OMNIWeb (`omni2_hour_YYYY.html`); URLs in `data/README.md`. `src/omni.py` reads either and prints SHA-256. |
| Sutton v2.3 CHAMP / GRACE-A densities, 2002–2005 | Zenodo archives listed in `data/README.md` (section D011), saved in `data/raw/sutton_v2.3/`. |
| Sutton v2.3 2006–2012 and ESA Swarm DISS (TU Delft) daily files | downloaded by `python src/inwentaryzacja_2006_2024.py` (ESA file list) and `python src/potwierdzajacy_pobierz.py` (checks MD5 against the Zenodo record). |

Check the SHA-256 of each file against `data/README.md`. The OMNIWeb HTML files contain a "Last Update" date, so a
new download may have a different checksum with the same data.

## 3. Reproduce the results, step by step

Each step writes its outputs to `results/` (file names in the script headers). Steps are in the order in which the
analysis was done; later steps read earlier outputs.

**Stage 0–1: NO cooling power and TIMED yaw artefact**

```
python src/saber.py                     # SABER file diagnostics, SHA-256
python src/etap0_wykres_no.py           # daily NO power 2002–2024
python src/etap1_yaw.py                 # TIMED yaw periods and their imprint on NO power
```

**Stage 2: storm catalogue**

```
python src/omni.py                      # OMNI2 diagnostics, SHA-256
python src/burze.py                     # Dst storm catalogue 2002–2005
python src/burze.py --laczenie 24       # same, merging episodes separated by <= 24 h (main rule, D004)
```

**Stage 3: pre-storm NO anomaly A_NO** (3, 3b, 3c are the earlier variants that exposed the artefacts; 3d is final)

```
python src/etap3_anomalia.py
python src/etap3b_anomalia.py           # also writes the 2002–2024 storm catalogue
python src/etap3c_anomalia.py
python src/etap3d_anomalia.py           # final A_NO method (D009)
```

**Stage 4: densities and pilot (2002–2005)**

```
python src/gestosc_sutton.py            # read + quality-check Sutton v2.3 (optional: --msis 3000)
python src/pokrycie_gestosci.py         # storm coverage by density data
python src/pilotaz_dane.py              # pilot input table, CHAMP
python src/pilotaz_dane.py --sat graceA # pilot input table, GRACE-A
python src/pilotaz_kontrola_d022.py     # D022 check
python src/pilotaz_modele.py --dane-rzeczywiste   # pilot models A/B and GO/NO-GO (without the flag: synthetic test)
python src/pilotaz_odpornosc.py         # pilot robustness checks
```

**Stage 5: planning the confirmatory test (synthetic data only)**

```
python src/inwentaryzacja_2006_2024.py  # density availability for 2006–2024 storms
python src/moc_syntetyczna.py           # power analysis
python src/d025_kategorie_symulacja.py
python src/d025_kategorie_symulacja_v2.py
python src/d025_kategorie_symulacja_v3.py
```

**Stage 6: confirmatory test (2006–2024)**

```
python src/potwierdzajacy_pobierz.py    # downloads (no computation)
python src/kontrola_czasu_esa.py        # time scale of ESA/TU Delft files (I12)
python src/esa_naglowki.py              # data set versions from ESA/TU Delft file headers -> results/esa_naglowki.txt
python src/potwierdzajacy_a_no.py       # A_NO for 2006–2024 storms (stage-3d method, unchanged)
python src/kontrola_msis_burze.py       # storm-level MSIS check (D026 point 3)
python src/potwierdzajacy_dane.py       # confirmatory input table
python src/potwierdzajacy_modele.py --dane-rzeczywiste   # criteria K1–K4, verdict (without the flag: synthetic test)
python src/potwierdzajacy_odpornosc.py  # pre-specified robustness checks
python src/halloween_2003.py            # descriptive case study (needs OMNI 2003 and Sutton CHAMP 2003)
```

**Stage 7: manuscript numbers and figures**

```
python src/wykresy_artykul.py           # synthetic confounding test (text + figure)
python src/artykul_liczby_pochodne.py   # derived numbers (arithmetic only, no new model fits)
python src/artykul_rysunki.py           # Figures 1–5 (PDF + 300 dpi PNG); --bez-fig4 / --bez-fig5 to skip slow/raw-data figures
```

## 4. Build and check the manuscript

The AGU LaTeX class `agujournal2019.cls` is not included in this repository (it is AGU's file, not covered by the MIT
license). Download the AGU LaTeX template from AGU's Submission Checklists page
(https://www.agu.org/publications/authors/journals/submission-checklists) and copy `agujournal2019.cls` from the template
archive into `paper/`. The file is listed in `.gitignore`.

```
python paper/liczby.py                 # reads results/ and writes paper/liczby.tex (every number in the text is a macro)
python paper/test_liczby.py            # (1) liczby.tex is up to date, (2) every number in manuscript.tex occurs in results/
python paper/weryfikuj_literature.py   # checks every DOI in references.bib via doi.org/Crossref -> paper/weryfikacja_literatury.txt
cd paper && latexmk -pdf manuscript.tex   # -> paper/manuscript.pdf
```

No number in `paper/manuscript.tex` is typed by hand: each is a macro defined in `paper/liczby.tex`, generated by
`paper/liczby.py` from a named file and line in `results/`. `paper/test_liczby.py` fails if any number in the text
does not occur in `results/`.

## Known reproducibility caveats

- Scripts were written and run incrementally over the project; the decision log records which commit produced which
  result. Re-running everything from scratch has not been done in one pass.
- The NASA SPDF server was unreachable during part of the project; OMNI2 was then taken from OMNIWeb. Equivalence of
  the two sources was checked (see `data/README.md`).
- Downloads from Zenodo and ESA Swarm DISS depend on those services; checksums are in `data/README.md`.

## License

Code (`src/`, `paper/*.py`): MIT, see `LICENSE`. The AGU LaTeX class `agujournal2019.cls` is not distributed
here (see section 4). Raw data belong to their providers (NASA, ESA/TU Delft, Zenodo record authors, CelesTrak);
see `data/README.md`. Cite via `CITATION.cff`.
