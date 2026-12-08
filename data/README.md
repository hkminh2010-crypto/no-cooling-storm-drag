# Źródła danych

Surowe pliki zapisuj w `data/raw/` BEZ zmiany nazwy. Po pobraniu dopisz datę pobrania
i sumę SHA-256 (wypisuje ją `python src/saber.py`) w tabeli poniżej.

| Plik | Źródło | Data pobrania | SHA-256 |
|---|---|---|---|
| SABER_NO_POWER_20261106.txt | https://data.gats-inc.com/saber/Version2_0/SABER_cooling/Daily_Global_Power/ | 2026-12-08 (12:56 UTC) | 5a8ca459f4faf388c31cb19e508fdcde697ba7d9639b77876513a5ab65fe1bc0 |
| README_SABER_GlobalDailyPower_Dataset.pdf | https://data.gats-inc.com/saber/Version2_0/SABER_cooling/Documentation/ | 2026-12-08 (12:56 UTC) | 320189890f3bcc2ae4c0e205a05123646fa7f01ba5202f5503e04b7a31a25935 |
| omni2_2002.dat | https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/ | 2026-12-08 (14:13 UTC) | ad0316866abee6f17741e8940d02f8199570ce8a107e2cb45c2eff01972a560a |
| omni2_2003.dat | https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/ | 2026-12-08 (14:13 UTC) | cb1fcee0f95af4c318b239617bbb46f6e41c811bdca8464cf397eb7fd2fb7fc9 |
| omni2_2004.dat | https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/ | 2026-12-08 (14:13 UTC) | 5538ae44d3476bb84eb963d6892537a085a9707a296cd57d6a1960ea43f89b90 |
| omni2_2005.dat | https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/ | 2026-12-08 (14:13 UTC) | 9b99d08300d8e2a2cbeaeab073b2e0d83e31b5c925c0f465860430602ad07102 |
| omni2.text | https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/ | 2026-12-08 (14:13 UTC) | be4aca7bdf030a3eb6ed584fb6960913e3be909d5627b2a69fe93a4765962d7f |

Dokumentacja zbioru (do przeczytania, PDF):
https://data.gats-inc.com/saber/Version2_0/SABER_cooling/Documentation/README_SABER_GlobalDailyPower_Dataset.pdf

## OMNI2 (godzinowe, 2002–2005)

Roczne pliki `omni2_YYYY.dat` z SPDF (adres w tabeli). Opis formatu i kody braku danych:
`omni2.text` (kopia w `data/raw/`); `src/omni.py` czyta numery pól i kody braku dokładnie z tego opisu.
Sumy SHA-256 wypisuje `python src/omni.py`.

- Zakres: 2002-01-01 00 UTC … 2005-12-31 23 UTC, 35 064 godziny, bez przerw.
- Braki: Dst, ap, Kp, By/Bz GSM — 0; F10.7 — 120 h (0,34%); V — 97 h (0,28%); N — 1547 h (4,41%).
- Używane zmienne: By i Bz w GSM (do sprzężenia Newella), N, V, Kp×10, Dst, ap, F10.7.
- NIE sprawdzone: czy Dst za 2002–2005 jest ostateczny czy prowizoryczny. `omni2.text` odsyła
  po tę informację do https://omniweb.gsfc.nasa.gov/html/ow_data.html.
