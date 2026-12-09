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

---

> **Numeracja:** wpisy D004–D010 istnieją na razie tylko jako SZKIC na gałęzi `ccr-4a6d3f58-06chdz`
> (do zatwierdzenia przez autora). Ten wpis ma numer D011, żeby nie kolidować z tamtymi numerami.

## D011 — Zmiana źródła gęstości: Sutton v2.3 (Zenodo) zamiast TU Delft (ZAPISANE PRZED ANALIZĄ A_NO–GĘSTOŚĆ, 2026-12-09)

- **Decyzja:** w pilotażu (§6, CHAMP i GRACE-A 2002–2005) gęstość termosfery biorę ze zbioru
  Sutton, E. K. (2011), *Accelerometer-Derived Atmospheric Densities from the CHAMP and GRACE Satellites:
  Version 2.3*, AFRL Technical Memo, DTIC ADA537198, DOI 10.5281/zenodo.13287614 (licencja CC BY 4.0),
  pliki ASCII. Zastępuje to źródło z §5.1 planu (TU Delft, https://thermosphere.tudelft.nl) TYLKO dla pilotażu.
  Wybór źródła dla pełnej analizy (2002–2024, Swarm i GRACE-FO, których w zbiorze Suttona nie ma) zostaje
  otwarty i będzie osobnym wpisem przed pełną analizą.
- **Powód zmiany:** źródło wskazane przez autora jako publiczna alternatywa; z tej sesji serwer TU Delft był
  nieosiągalny (2026-12-09: HTTP 503, potem zerwane połączenia). Zbiór Suttona ma stały DOI, sumy kontrolne MD5
  w rekordzie Zenodo i gotową kolumnę gęstości sprowadzonej do 400 km.
- **Stan w chwili zapisu:** pobrane i sprawdzone dane (sumy, kompletność, jednostki, jakość:
  `results/gestosc_sutton_kontrola.txt`, skrypt `src/gestosc_sutton.py`). Zależności A_NO a gęstość NIE liczyłem
  ani nie oglądałem; nie liczyłem też y (§5.3) dla żadnej burzy. Reguła pokrycia poniżej jest zapisana przed
  policzeniem pokrycia burz.
- **Hipoteza i kryteria:** bez zmian. §2 i reguła GO/NO-GO z §6 pozostają zamrożone (wersja 1.0 planu).

### Zasady użycia danych (ustalone przed analizą)

1. **Wersja i pliki:** tylko v2.3 ASCII, archiwa `Density_{champ,graceA}_3deg_{2002..2005}_v2.3.ascii.tar.gz`,
   MD5 zgodne z rekordem Zenodo; SHA-256 w `data/README.md`. Pliki nie są w Git.
2. **Czas:** kolumna 3 to sekunda dnia w czasie GPS. Dla 2002–2005 GPS − UTC = 13 s, więc t_UTC = t_GPS − 13 s
   (tablica sekund przestępnych w kodzie). Daty burz (OMNI, Dst) są w UTC, więc wszystko porównuję w UTC.
3. **Wysokość 400 km:** używam kolumny „Density @ 400km” (ρ400) z pliku. To jest dokładnie wzór z §5.3
   ρ400 = ρ_obs · ρ_MSIS(400)/ρ_MSIS(h), tyle że z NRLMSISE-00 zamiast NRLMSIS 2.0 (sprawdzone z pymsis na próbce
   3000 wierszy na satelitę: mediana różnicy 0,0%). Zamiana modelu na NRLMSIS 2.0 zmienia czynnik normalizacji
   o medianę < 1% (GRACE-A: 5.–95. percentyl od −2,8% do +0,7%), więc nie przeliczam. Wariant z NRLMSIS 2.0 może być
   liczony wyłącznie jako test odporności (§5.5 pkt 4).
4. **Duplikaty:** wiersze identyczne we wszystkich 19 kolumnach usuwam (GRACE-A: 54, CHAMP: 0).
5. **Brak odrzucania po wartości w analizie głównej.** Zbiór nie ma kodów braku danych (0 wartości NaN, ≤ 0 lub
   wypełniaczy); niepewność dostawcy już ograniczyła dane w przedziałach. W GRACE-A są wartości fizycznie
   wątpliwe: ln(ρ/ρ_MSIS) < −2 (ρ ponad 7× poniżej MSIS) w 197 wierszach w 51 dniach (najwięcej 2003-03-21: 69).
   Ich odrzucenie (|ln(ρ/ρ_MSIS)| > 2) to wyłącznie test odporności. W CHAMP takich wierszy nie ma.
6. **Kolumna 18** ma różne znaczenie: CHAMP — punkty z interpolowaną orientacją; GRACE-A — punkty zakłócone
   przez silniczki (rozstrzyga nagłówek każdego pliku; README.density.v2.3.txt i Dodatek C raportu podają
   po jednej z tych wersji). Nie filtruję po niej w analizie głównej.
7. **Satelita główny pilotażu: CHAMP; GRACE-A — test odporności (osobno, §5.5 pkt 4).** Uzasadnienie wyłącznie
   z właściwości danych: CHAMP leci w latach 2002–2005 na 345–461 km, więc sprowadzenie do 400 km zmienia gęstość
   o mediana ×0,92 (zakres ×0,28–×2,68); GRACE-A leci na 459–535 km, więc ρ400 to ekstrapolacja modelem o ~90 km
   (mediana ×4,8, do ×12,5) i jest bardziej zależna od MSIS. CHAMP ma dane przez cały okres pilotażu, GRACE-A
   dopiero od 2002-08-01. Nie łączę satelitów w jednej regresji (§9: porównania wewnątrz satelity).
8. **„Pełne pokrycie” z §5.2 (t₀ − 3 dni … t₀ + 3 dni):** okno [t₀ − 72 h, t₀ + 72 h) w UTC dzielę na 48 bloków
   3-godzinnych. Blok jest pokryty, jeśli ma co najmniej połowę nominalnej liczby wierszy
   (nominalnie = mediana wierszy na dzień danego satelity / 8, ok. 230; próg ok. 115 ≈ jedna pełna orbita).
   Burza ma pełne pokrycie, gdy pokryte są wszystkie 48 bloków. Nie ma wariantu łagodniejszego.
   *Wynik (policzony PO zapisaniu tej reguły, `src/pokrycie_gestosci.py`):* pełne pokrycie CHAMP 106/115 burz,
   GRACE-A 95/115; z policzonym A_NO (etap 3d): CHAMP 99, GRACE-A 92. Ocena dla §6:
   `notes/pilotaz_gotowosc_danych.md`.
9. **Geometria orbity** (zmienne kontrolne §5.3): czas lokalny węzła wstępującego i średnia wysokość z kolumn
   pliku (LT, h). Precesja węzła: CHAMP ok. 5,4 min/d, GRACE-A ok. 4,5 min/d (Siemes i in. 2023, tab. 2), czyli
   pełne 24 h LT węzła wstępującego w ok. 265 dni (CHAMP) i ok. 320 dni (GRACE-A); oba węzły razem obejmują
   wszystkie LT w połowie tego czasu. W danych: CHAMP przesuwa się o ok. 2,8 h LT na miesiąc.

### Porównanie metodologii: Sutton v2.3 a TU Delft (wersje March i in. 2019–2021, Siemes i in. 2023)

| Element | Sutton v2.3 (2011) | TU Delft (March i in. 2021; Siemes i in. 2023) |
|---|---|---|
| Geometria satelity | uproszczony model panelowy | szczegółowe modele CAD, współczynniki z symulacji DSMC (SPARTA) |
| Oddziaływanie gaz–powierzchnia | Sentman (1961), metoda Sutton (2009); w HISTORY v2.0: z „thermal drag” | Sentman/DRIA ze stałym współczynnikiem akomodacji energii α_E = 0,85 (CHAMP, GRACE-A) |
| Skład i temperatura do C_D | NRLMSISE-00 | NRLMSISE-00 |
| Wiatry | raport v2.3: założenie, że wiatry są znane lub pomijalne (założenie 4); model wiatru nie podany | HWM07 wzdłuż osi x satelity |
| Ciśnienie promieniowania | modelowane (raport: Słońce, albedo, IR) | ray tracing z cieniowaniem i emisją cieplną (Siemes 2023) |
| Kalibracja akcelerometru | obciążenia przetworzone i wygładzone (HISTORY v2.0) | kalibracja przez POD (GEODYN), dzienne obciążenia, stałe skale; model termicznych zmian obciążenia GRACE |
| Rozdzielczość | średnie w przedziałach 3° szerokości (~1840 wierszy/dzień) | co 10 s |
| Sprowadzenie do wysokości | gotowe kolumny 400 i 410 km (NRLMSISE-00) | tylko gęstość w położeniu satelity; ρ400 liczę sam (§5.3) |
| Czas | GPS | nie potwierdzone (strona TU Delft niedostępna) |

- **Skutek dla projektu:** różnice dotyczą głównie SKALI gęstości (March i in. 2021: różnice zbiorów do ±10%,
  lokalnie do 15% na biegunach, największe przy niskiej aktywności; nowsze wartości α_E dają gęstości niższe).
  Zmienna y w §5.3 jest LOGARYTMEM STOSUNKU gęstości tego samego satelity (burza / tło sprzed 1–3 dni), więc stały
  czynnik skali się skraca. Nie skraca się część zależna od warunków (C_D zależy od temperatury i składu z MSIS,
  które zmieniają się w czasie burzy); jej wielkości nie da się ocenić bez danych TU Delft. Dlatego wynik pilotażu
  na danych Suttona będzie opisany jako uzyskany na tym zbiorze, a kontrola na drugim zbiorze — dodana do testów
  odporności (§5.5 pkt 4), gdy TU Delft będzie dostępny.
- **Nieuzupełnione:** dokładnej etykiety „V2” TU Delft i jej opisu nie potwierdziłem u źródła (strona
  niedostępna); porównanie opiera się na pracach March i in. (2021, JSWSC 11:54, doi:10.1051/swsc/2021035)
  i Siemes i in. (2023, JSWSC 13:16, doi:10.1051/swsc/2023014).
