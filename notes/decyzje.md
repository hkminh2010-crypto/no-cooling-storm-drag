# Rejestr decyzji metodologicznych

Zasada: każdą decyzję wpisuję z datą i uzasadnieniem PRZED analizą pełnych danych.
Decyzji raz zapisanej nie usuwam. Jeśli ją zmieniam, dopisuję nowy wpis z powodem zmiany.
Kryteria z §2 i reguła pilotażu z §6 planu są zamrożone od wersji 1.0 planu (8.12.2026).

---

## D001 — Źródło dziennej mocy NO (2026-12-08)

- **Decyzja:** SABER Version 2.0, plik `SABER_NO_POWER_20261106.txt`
  z https://data.gats-inc.com/saber/Version2_0/SABER_cooling/Daily_Global_Power/
- **Uzasadnienie:** oficjalny zbiór zespołu SABER (GATS/NASA), ten sam rodzaj danych co w pracach Mlynczaka.
- **Uwaga:** dostawca podmienia plik na nowszy (nazwa zawiera datę). Do całego projektu używam
  JEDNEJ zamrożonej kopii; jej SHA-256 zapisuję w data/README.md.

## D002 — Która kolumna mocy NO (OTWARTA, rozstrzygnąć w etapie 0)

- **Opcje:** `MeasuredPower` (moc z obserwowanego pasa szerokości) lub `GlobalPower` (przeliczona na cały glob).
- **Do zrobienia:** przeczytać README_SABER_GlobalDailyPower_Dataset.pdf i wpisać tu, jak dokładnie
  liczona jest każda kolumna, potem wybrać jedną i uzasadnić.
- **Wstępnie (do potwierdzenia):** GlobalPower.

## D003 — Brakujące dni (2026-12-08)

- **Decyzja:** wiersze, w których wszystkie kolumny mocy są równe 0, traktuję jako brak danych (NaN), nie jako zero.
- **Uzasadnienie:** zerowa moc chłodzenia NO jest fizycznie niemożliwa; w pliku występują takie wiersze
  np. dla 2002, dzień 60. Do potwierdzenia w dokumentacji zbioru.
