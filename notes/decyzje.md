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

> **Wpisy D004–D009 są ZAPISANE PO FAKCIE (2026-12-08).** Reguły były ustalane w rozmowie i stosowane w kodzie,
> ale nie trafiły do rejestru przed analizą. Przy każdym wpisie podaję commit, w którym regułę zastosowano,
> i commit z wynikami. W tym projekcie kod i wyniki każdego etapu są w jednym commicie, więc oba hashe są
> zwykle te same. Tych wpisów nie można traktować jako zapisanych przed analizą.

## D004 — Łączenie odcinków Dst w jedną burzę (ZAPISANE PO FAKCIE, 2026-12-08)

- **Decyzja:** odcinki z Dst ≤ −50 nT rozdzielone przerwą ≤ 24 h łączę w jedną burzę; t₀ = pierwsza godzina
  pierwszego odcinka. Katalog pilotażu: `results/katalog_burz_2002_2005_laczenie24h.csv` (115 burz).
  Ta sama reguła dla katalogu 2002–2024 (408 burz, od etapu 3b).
- **Zastosowano:** opcja `--laczenie` w `src/burze.py` od `dd5dd53`; jako reguła główna od `f0aa53e` (etap 3).
- **Commit z wynikami:** `f0aa53e` (katalog 2002–2005), `6f77883` (katalog 2002–2024).
- **Uzasadnienie:** Jedna burza często ma kilka spadków Dst poniżej progu. Bez łączenia w latach 2002–2005
  wychodzi 297 „burz”, z których wiele to fragmenty tego samego zdarzenia. Łączenie przerw do 24 h scala fazy
  jednej burzy, a zarazem oddziela zdarzenia niezależne (115 burz).

## D005 — Burze „bezpośrednio po” poprzedniej (ZAPISANE PO FAKCIE, 2026-12-08)

- **Decyzja (zastosowana):** burza jest „bezpośrednio po”, gdy przerwa od KOŃCA poprzedniej burzy do t₀ < 72 h
  (kolumna `po_poprz_od_konca`; `izolowana` = jej zaprzeczenie). Wariant alternatywny liczony obok: < 72 h
  od POCZĄTKU poprzedniej (`po_poprz_od_poczatku`). Burze „bezpośrednio po” NIE są wykluczane; w etapie 3
  raportowane osobno (izolowane / nieizolowane), w 3b–3d wchodzą do wszystkich 115.
- **Rozstrzygnięcie §5.2 (zapisane 2026-12-08, przed zestawieniem A_NO z gęstością):** osobna kategoria,
  nie wykluczenie. W modelu dodaję zmienną binarną „burza po burzy”, a na końcu robię analizę odporności
  bez tych burz.
- **Zastosowano:** `dd5dd53`. **Commit z wynikami:** `dd5dd53` (katalog), `f0aa53e` (podział w etapie 3).
- **Uzasadnienie:** Burze krótko po poprzedniej mają najwyższą aktywność i najwięcej NO przed burzą, więc są
  kluczowe dla testu hipotezy, a ich wykluczenie zawęziłoby go. Decyzja podjęta przed zestawieniem A_NO
  z gęstością.

## D006 — NUMER NIEWYKORZYSTANY (ZAPISANE PO FAKCIE, 2026-12-08)

- W repozytorium (kod, raporty, opisy commitów) nie ma żadnego odwołania do D006 i jej treści nie da się
  odtworzyć. Numer zostaje pusty, żeby nie przenumerowywać D007–D010, do których odwołują się kod i raporty.
  Nic tu nie jest wpisywane po fakcie: odejście od metody lokalnej opisuje D007, a wybór MeasuredPower —
  zamknięcie D002.

## D007 — A_NO z jednego globalnego modelu na dniach spokojnych (ZAPISANE PO FAKCIE, 2026-12-08)

- **Decyzja:** zamiast lokalnej regresji z §5.3 planu (dni −30…−4 osobno dla każdej burzy) jeden model ln P
  dla 2002–2024, osobno dla MeasuredPower i GlobalPower:
  F10.7 i Ap z dni d, d−1, d−2; F10.7_81 (średnia centrowana); sin/cos pory roku; B-spline fazy orientacji
  TIMED osobno dla N i S. Dopasowanie na dniach spokojnych: Ap(d) < 15 i d poza [t₀−3, t₀+5] każdej burzy
  2002–2024. A_NO = średnia reszt z dni −3…−1 (min. 2 dni) dla wszystkich 115 burz 2002–2005
  (bez warunku jednego okresu orientacji). Kontrole tylko liczone i zapisywane, bez poprawiania metody.
- **Moje wybory szczegółowe:**
  - próg dnia spokojnego Ap < 15; wykluczenie wokół burzy t₀−3…t₀+5;
  - spline fazy: stopień 3, węzły wewnętrzne 8, 16, …, 56 dnia okresu, faza obcinana do 64; dni poza okresami
    orientacji (manewry, przerwy) = brak danych;
  - F10.7_81 jako średnia CENTROWANA (używa dni po d);
  - placebo: 1000 losowych dni spokojnych 2002–2024, bez powtórzeń, ziarno 20261208;
  - min. 2 z 3 dni −3…−1 do policzenia A_NO.
- **Zastosowano i wyniki:** `6f77883` (`results/etap3b_kontrole.txt`, `anomalia_no_v2_2002_2005.csv`, `placebo_no_v2.csv`).
- **Uzasadnienie zmiany względem planu (§5.3):** Lokalna regresja z §5.3 planu dawała A_NO silnie zależne
  od fazy orientacji satelity (r = 0,61, etap 3). Faza orientacji nie ma związku z aktywnością Słońca, więc
  była to wada pomiaru, a nie fizyka. Model globalny z jawną krzywą fazy usunął tę zależność (r = −0,07)
  i opiera się na tysiącach dni zamiast 27.

## D008 — Stabilizacja A_NO: model poza próbą na dniach spoza okien burz (ZAPISANE PO FAKCIE, 2026-12-08)

- **Decyzja:** tylko MeasuredPower. Model ln P dopasowany na WSZYSTKICH dniach 2002–2024 poza oknami
  [t₀−3, t₀+5] burz 2002–2024, bez progu Ap. Dwa warianty Ap: ln(Ap+1) z dni d, d−1, d−2 (główny) i B-spline Ap
  (kontrolny). W obu: EWS Ap = Σ_{j=1..7} Ap(d−j)·exp(−j/τ), τ = 2 dni; F10.7(d); F10.7_81 WSTECZ (dni d−80…d);
  sin/cos pory roku; spline fazy N/S jak w D007. A_NO poza próbą: dla burzy z t₀ w roku Y model bez dni roku Y.
- **Moje wybory szczegółowe:**
  - τ = 2 dni, EWS z 7 dni; min. 40 dni do średniej F10.7_81 wstecz;
  - węzły wewnętrzne spline'u Ap: 3, 5, 7, 9, 12, 15, 22, 32, 48, 80; zakres Ap 0–401;
  - placebo dobrane pod Ap: 10 na burzę, najbliższy (euklidesowo) wektor ln(Ap+1) z dni −3, −2, −1;
    kandydat d₀: dni d₀−3…d₀ poza oknami burz, ≥ 2 kompletne dni z −3…−1, d₀ ≥ 2002-02-01;
    ten sam dzień może być placebo dla kilku burz; A_NO placebo z modelu bez roku placebo.
- **Zastosowano i wyniki:** `aea257c` (`results/etap3c_kontrole.txt`, `anomalia_no_v3_2002_2005.csv`, `placebo_no_v3.csv`).
- **Wynik, który doprowadził do D009:** wariant spline'owy niestabilny (Pearson r między wariantami −0,15);
  przyczyna: w próbie bez dni burzowych max Ap = 48, a 19 ze 115 burz miało wyższe Ap w dniach −5…−1.
- **Uzasadnienie:** Model z etapu 3b był dopasowany tylko na dniach z Ap < 15, więc przed burzami, gdy Ap jest
  wyższe, zawyżał przewidywaną moc (korelacja A_NO z Ap: r = −0,74). Dlatego wprowadziłem ln(Ap+1), ważoną
  sumę Ap z poprzednich dni (NO gromadzi się przez kilka dni), F10.7 81-dniowe liczone tylko wstecz oraz
  liczenie A_NO poza próbą (model bez roku burzy).

## D009 — A_NO z modelu na wszystkich dniach 2002–2024 i warunek stabilności (ZAPISANE PO FAKCIE, 2026-12-08)

- **Decyzja:** jak D008, ale model dopasowany na WSZYSTKICH dniach 2002–2024 (bez wycinania okien burz),
  żeby próba obejmowała wysokie Ap. Wariant spline'owy zastąpiony ograniczonym (naturalnym) spline'em
  sześciennym Ap, liniowym poniżej pierwszego i powyżej ostatniego węzła; węzły jak w D008.
  „Bez roku”: dla burzy rok dnia t₀, dla placebo rok udawanego t₀.
- **Warunek stabilności (GO tego etapu, NIE warunek GO z §6 planu):**
  (1) Pearson r A_NO burz między wariantami ≥ 0,7;
  (2) |średnia A_NO placebo| ≤ 0,05 ln P w obu wariantach.
  Kontrola fazy: jeśli Pearson p < 0,05 dla korelacji A_NO burz z fazą dnia −1, liczony jest dodatkowo
  wariant z interakcją spline fazy × F10.7_81 (wynik obok, bez wybierania).
- **Moje wybory szczegółowe (ustalone przed uruchomieniem 3d, ale zapisane tu po fakcie):**
  - próg placebo 0,05 ln P (ok. 5% mocy);
  - przedział ufności placebo liczony z 728 unikalnych dni (dzień może być przypisany kilku burzom);
  - placebo dobierane jak w D008;
  - przedziały Ap do oceny jakości doboru placebo: 0, 10, 15, 25, 40, ∞.
- **Zastosowano i wyniki:** `6cea2d5` (`results/etap3d_kontrole.txt`, `anomalia_no_v4_2002_2005.csv`, `placebo_no_v4.csv`).
- **Poprawka raportu (2026-12-08, PO FAKCIE):** w (2) średnią placebo liczę teraz z tej samej próby co
  przedział ufności (728 unikalnych dni), a nie ze wszystkich 1150 przydziałów. Wartości: lnAp −0,024
  (było −0,019), splAp −0,020 (było −0,026). Rozstrzygnięcie się nie zmienia (oba |·| ≤ 0,05).
  Model nie był liczony ponownie; wiersze raportu przeliczone z `placebo_no_v4.csv`. Commit: `d3d03c8`.
- **Uzasadnienie:** Odstępstwo od D008: po wycięciu okien wszystkich burz w próbie zabrakło wysokiego Ap
  (maks. 48), a 19 burz miało przed sobą wyższe, przez co wariant ze spline'em ekstrapolował (r = −0,15 między
  wariantami). Walidacja „bez roku burzy” już gwarantuje, że burza nie wpływa na własny model, więc dopasowanie
  na wszystkich dniach jest uprawnione. Warunek stabilności pozostał bez zmian, a decyzję podjąłem bez
  oglądania danych gęstości.

## D002 — ZAMKNIĘCIE: kolumna mocy NO (ZAPISANE PO FAKCIE, 2026-12-08)

- **Decyzja:** analiza główna — `MeasuredPower`; test odporności — `GlobalPower`.
- **Stan faktyczny:** etapy 3 i 3b liczone równolegle dla obu kolumn (`f0aa53e`, `6f77883`);
  od etapu 3c (`aea257c`) i w 3d (`6cea2d5`) liczona tylko `MeasuredPower`. Wstępny wybór z D002
  (GlobalPower) zostaje zmieniony tym wpisem.
- **Uzasadnienie:** MeasuredPower jest w całości zmierzona w obrębie jednego okresu orientacji TIMED.
  GlobalPower zawiera interpolowany pas polarny (stosunek Global/Measured 1,00–1,96), czyli właśnie obszar,
  w którym burze wytwarzają najwięcej NO, więc interpolacja mogłaby wprowadzać sztuczną zmienność. GlobalPower
  służy jako test odporności; obie wersje A_NO są silnie zgodne (r = 0,975 w etapie 3, r = 0,99 w etapie 3b).

## D010 — Wariant faza orientacji × F10.7_81 tylko jako test odporności (ZAPISANE PRZED LICZENIEM, 2026-12-08)

- **Decyzja:** wariant modelu ln P z interakcją spline fazy orientacji TIMED × F10.7 81-dniowe będzie liczony
  WYŁĄCZNIE jako test odporności na końcu projektu, razem z pozostałymi testami z §5.5 pkt 4.
  Nie będzie używany do wyboru metody liczenia A_NO ani do oceny warunków GO.
- **Stan w chwili zapisu:** wariant nie był liczony. W 3d korelacja A_NO burz z fazą dnia −1 wyniosła
  Pearson p = 0,059 (lnAp) i 0,085 (splAp), więc reguła z D009 go nie uruchomiła.
- **Uzasadnienie:** W etapie 3d zależność A_NO od fazy orientacji wyszła graniczna (p = 0,059). Dodawanie
  kolejnych wariantów modelu po zobaczeniu takiego wyniku grozi wybieraniem wersji, która »wychodzi lepiej«.
  Dlatego wariant faza × F10.7 81-dniowe zostanie policzony tylko raz, na końcu projektu, jako test odporności,
  i nie posłuży do wyboru metody.

---

> **Numeracja (dopisane przy scaleniu, 2026-12-09):** wpis D011 powstał na gałęzi `ccr-7968fc36-kvfgff`,
> gdy D004–D010 były jeszcze SZKICEM na gałęzi `ccr-4a6d3f58-06chdz`; numer D011 wybrano, żeby nie kolidował
> z tamtymi numerami. Obie gałęzie scalone do `main` 2026-12-09 (najpierw D004–D010, potem D011). Treść D011 bez zmian.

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

---

> **Wpisy D012–D016 są ZAPISANE PRZED ANALIZĄ (2026-12-09).** W chwili zapisu pilotaż nie był uruchomiony:
> nie liczyłem modeli A ani B, zależności A_NO–gęstość ani y (§5.3) dla żadnej burzy.

## D012 — Podział na pilotaż i test potwierdzający (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** pilotaż = burze 2002–2005. Test potwierdzający wyłącznie na burzach 2006–2024.
  Metoda jest zamrażana po pilotażu i w teście potwierdzającym nie jest zmieniana.

## D013 — Energia w modelu A (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** energia w modelu A = całka funkcji sprzężenia Newella w oknie 0…+2 dni (od t₀).
  Całka Ap w tym samym oknie — wyłącznie test odporności.

## D014 — Postać A_NO w modelu (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** w analizie głównej A_NO z wariantu ln(Ap+1) (D008/D009). Wariant ze spline'em Ap — wyłącznie test odporności.

## D015 — Kryteria „B nie gorszy od A” i stabilności znaku (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **„B nie gorszy od A”:** RMSE_B ≤ RMSE_A w walidacji „zostaw jedną burzę” (leave-one-storm-out).
- **Stabilność znaku:** współczynnik przy A_NO jest ujemny przy każdym z trzech okien tła:
  dni −3…−1, −2…−1 oraz −5…−1.

## D016 — Akceptacja D011 (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** akceptuję D011 w całości. Satelita główny pilotażu: CHAMP. GRACE-A oraz filtr wartości
  GRACE-A (|ln(ρ/ρ_MSIS)| > 2, D011 pkt 5) — wyłącznie w testach odporności.

---

## D017 — Zmiana zamrożonej kopii SABER: `SABER_NO_POWER_20261201.txt` (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** od teraz zamrożona kopia mocy NO (D001) to `SABER_NO_POWER_20261201.txt`
  z https://data.gats-inc.com/saber/Version2_0/SABER_cooling/Daily_Global_Power/,
  pobrana 2026-12-09 (09:13 UTC), 862 763 bajty,
  SHA-256 `a275f74155fc4266cb6d26dabe8c5fcc7965a46930ad44445f222ddd8e20be7f`.
  Nagłówek pliku: `# SABER_NO_POWER run 2024-02-11 17:05:57`, lata 2002–2024.
  Plik jest w Git (`data/raw/`, wyjątek w `.gitignore`), żeby nie zależeć od dostawcy.
- **Powód:** plik `SABER_NO_POWER_20261106.txt` (SHA-256 `5a8ca459…`), na którym policzono etapy 0–3d,
  zniknął u dostawcy (2026-12-09: HTTP 404; w katalogu jest tylko wersja 20261201). Kopii nie ma ani autor,
  ani kontener, ani Wayback Machine (brak migawki pod tym adresem).
- **Sprawdzenie (przed pilotażem, bez zmian w metodzie):** etapy 1–3d przeliczone tymi samymi skryptami na nowym
  pliku i porównane z `results/anomalia_no_v4_2002_2005.csv` oraz kontrolami D009 z Git: Pearson r, maks. |różnica|
  A_NO, liczba burz z A_NO. Jeśli r < 0,99 — zatrzymanie i decyzja autora przed dalszą pracą.
  Wynik porównania dopisuję poniżej po jego policzeniu. Zmiennej y (§5.3) nie liczę.
- **Stan w chwili zapisu:** pilotaż nie był uruchomiony; nie liczyłem ponownie A_NO ani niczego z gęstością.
- **Wynik sprawdzenia (2026-12-09, policzony PO zapisaniu tego wpisu):** etapy 0, 1, 2 (katalogi burz) i 3–3d
  przeliczone na nowym pliku, bez zmian w kodzie i metodzie. Wszystkie pliki CSV w `results/` (A_NO v1–v4,
  placebo v2–v4, katalogi burz) są **identyczne co do bajtu** z wersjami w Git. A_NO v4: Pearson r = 1,000000,
  maks. |różnica| = 0 w obu wariantach (lnAp, splAp), burz z A_NO 108/115 przed i po. Kontrole D009: wiersze
  raportu identyczne, łącznie z ręcznie poprawionymi wierszami placebo (2026-12-08); warunek stabilności spełniony
  jak wcześniej. Jedyna zmiana: ostatni, wciąż trwający okres orientacji TIMED w `data/yaw_okresy.csv` sięga teraz
  2026-12-01, a nie 2026-11-06 (plik obejmuje dłuższy okres); lata 2002–2024 są bez zmian. Wniosek: dla projektu
  dane z 20261201 są równoważne danym z 20261106 w zakresie 2002–2024. Zmiennej y nie liczyłem.

---

> **Wpisy D018–D020 są ZAPISANE PRZED ANALIZĄ (2026-12-09).** Treść przepisana dosłownie z polecenia autora
> (etap przygotowania pilotażu). W chwili zapisu nie istniał kod z kroku 3 (`src/pilotaz_dane.py`,
> `src/pilotaz_modele.py`); y (§5.3) nie było liczone dla żadnej burzy, modele A i B nie były dopasowywane.

## D018 — Akceptacja wpisów D004–D010 (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** akceptuję wpisy D004–D005 i D007–D010 w obecnym brzmieniu. D006: numer niewykorzystany; nie wpływa na metodę.

## D019 — Zmienna y i okna czasowe (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

Satelita: CHAMP; GRACE-A tylko w odporności (D016).

- Okna liczę w godzinach od t₀ (UTC): „dni −k…−1” = [t₀ − 24k h, t₀); „0…+2 dni” = [t₀, t₀ + 72 h).
- Gęstość uśredniona po orbicie: orbitę wyznacza przejście przez równik na północ (węzeł wstępujący),
  z kolumny szerokości. Średnia ρ400 z wierszy orbity; orbita ważna, gdy ma ≥ 90% nominalnej liczby
  przedziałów 3° (120). Czas orbity = jej środek.
- Tło = mediana średnich orbitalnych ze środkiem w oknie tła. y = ln(maks. średnia orbitalna ze środkiem
  w [t₀, t₀+72 h) / tło).
- D015 „okno tła” = tło GĘSTOŚCI w y (−3…−1 główne; −2…−1 i −5…−1). Okno A_NO pozostaje −3…−1 (D007–D009).
- Próba: burze 2002–2005 z A_NO (etap 3d) i z pokryciem CHAMP według D011 pkt 8.
  Wariant −5…−1 wymaga dodatkowo pokrycia [t₀ − 120 h, t₀) tą samą regułą bloków 3 h.
  Kryterium RMSE (D015) liczę na próbie głównej z tłem −3…−1. Stabilność znaku (D015) oceniam na
  WSPÓLNEJ próbie burz spełniających warunki wszystkich trzech wariantów; wynik na pełnych próbach wariantów
  raportuję obok, bez wpływu na decyzję GO.

## D020 — Zmienne modeli i procedura (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- Energia (D013): Newell dΦ/dt = V^(4/3) · B_T^(2/3) · sin^(8/3)(θ_c/2), B_T = √(By²+Bz²) GSM,
  θ_c = atan2(By, Bz); godziny OMNI w [t₀, t₀+72 h). Brak godzin: przy ≥ 66 z 72 godzin
  całka = suma × 72/n; przy mniej burza odpada. Wariant odporności: całka Ap tą samą regułą.
- F10.7: średnia 81-dniowa WSTECZNA (dni d−80…d, min. 40 dni) dla dnia t₀ oraz F10.7 z dnia t₀.
- Pora roku: sin i cos(2π·dzień roku t₀/365,25).
- Geometria orbity: sin i cos czasu lokalnego węzła wstępującego (2π·LT/24) oraz średnia wysokość CHAMP,
  obie jako średnie z orbit w [t₀, t₀+72 h).
- „Burza po burzy” (D005, kolumna po_poprz_od_konca): zmienna binarna w modelu A i B.
- A_NO: wariant lnAp (D014).
- Stan tła: anom_tlo = ln(tło / tło_MSIS), gdzie tło_MSIS = mediana gęstości NRLMSISE-00 na 400 km dla tych samych
  orbit (średnia orbitalna z tych samych wierszy co ρ400, potem mediana po orbitach okna tła). Źródło: kolumna modelu
  z plików Suttona, jeśli jest; jeśli nie — pymsis (wersja NRLMSISE-00, nie 2.0); jeśli żadne nie działa — zatrzymaj
  się i zapytaj. Liczone dla każdego z 3 okien tła; w danym wariancie tła model używa anom_tlo z tego samego okna.
- Model A: y ~ energia + anom_tlo + F10.7_81 + F10.7(t₀) + sin/cos pory roku + sin/cos LT + wysokość + burza_po_burzy.
- Model B: model A + A_NO. Zwykła regresja liniowa (OLS), bez standaryzacji, bez doboru zmiennych.
- Walidacja „zostaw jedną burzę” (D015). Współczynnik A_NO i jego 95% CI z OLS na pełnej próbie.
- Test permutacyjny (§5.5 pkt 2) NIE jest liczony w pilotażu.
- GO wyłącznie według §6 + D015. Wszystko inne = odporność, liczona po decyzji GO/NO-GO.

---

> **Wpisy D021–D024 są ZAPISANE PRZED ANALIZĄ (2026-12-09).** W chwili zapisu modele A i B nie były dopasowywane
> na danych rzeczywistych (`src/pilotaz_modele.py` uruchamiany tylko na danych syntetycznych); nie liczyłem
> żadnej zależności y od A_NO. Interpretacje I1–I7 i M1–M2 są opisane w nagłówkach `src/pilotaz_dane.py`
> i `src/pilotaz_modele.py` oraz w `results/pilotaz_dane_kontrole.txt` (commit `92cac8d`).

## D021 — Akceptacja interpretacji I1–I7 i M1–M2 (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** akceptuję interpretacje I1–I7 i M1–M2 w brzmieniu z raportu, z wyjątkiem I6 (zastąpione przez D022):
  - I1 orbita z ukrytym przejściem przez węzeł (czas od pierwszego do ostatniego wiersza > 1,1 × mediana) jest nieważna;
  - I2 środek orbity = połowa między pierwszym i ostatnim wierszem;
  - I3 LT węzła wstępującego = LT pierwszego wiersza orbity;
  - I4 Newell z |sin(θ_c/2)|; godzina ważna przy V, By, Bz; jednostki surowe;
  - I5 dzień t₀ = data UTC; dzień roku całkowity; F10.7 dzienne = średnia godzinowych OMNI;
  - I6 (ZASTĄPIONE przez D022) pymsis NRLMSISE-00 z indeksami CelesTrak;
  - I7 y, tło, LT, wysokość tylko z orbit ważnych;
  - M1 LOSO-RMSE wzorem e_i / (1 − h_ii) (równe ponownemu dopasowaniu);
  - M2 „ujemny” = estymata punktowa < 0; remis RMSE_B = RMSE_A liczy się jako GO.

## D022 — anom_tlo bez pymsis (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** dla każdego wiersza CHAMP r = ρ_obs / ρ_MSIS na wysokości satelity (kolumny Suttona; z definicji D400
  równe ρ400/MSIS400). Średnia r w orbicie (te same wiersze co ρ400), potem mediana po orbitach okna tła,
  anom_tlo = ln(mediany).
- **Powód:** zgodność z normalizacją D400 Suttona i brak rozbieżności indeksów pymsis/CelesTrak (I6).
- **Warunek:** najpierw sprawdzić na próbce, że ρ400/MSIS400 = ρ_obs/MSIS_sat w plikach (mediana różnicy ≈ 0);
  jeśli nie — zatrzymać się i zapytać.

## D023 — Burze 63 i 64 (Halloween 2003) (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** burze 63 i 64 (Halloween 2003) zostają poza analizą główną zgodnie z D020; wchodzą do wariantu
  odporności z całką Ap i zostaną opisane osobno jako studium przypadku.

## D024 — Częstość fałszywych GO reguły pilotażu (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Decyzja:** reguła GO pilotażu ma w symulacji ok. 7% fałszywych GO przy braku efektu
  (`results/pilotaz_modele_test_syntetyczny.txt`: 6,9% w 1000 powtórzeniach); akceptuję, bo potwierdzenie jest
  w teście permutacyjnym na burzach 2006–2024 (D012).

## D025 — Protokół testu potwierdzającego (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

1. Burze: katalog 2002–2024 (D004), t₀ w 2006–2024, pełne pokrycie wg D011 pkt 8, flaga jakości W2.
2. Satelita dla burzy — pierwszy z pełnym pokryciem: CHAMP (Sutton) → GRACE-A (Sutton) → GRACE-A (TU Delft/ESA) →
   GRACE-FO 1 → Swarm C (POD) → Swarm A (POD). Kategorie: CHAMP-Sutton, GRACE-A-Sutton, GRACE-A-TUD, GRACE-FO, Swarm.
   W modelach dopasowanych osobno dla cyklu (K4) kategoria z < 5 burzami w tym cyklu jest łączona z kategorią
   odniesienia (kategoria odniesienia = najliczniejsza w danym cyklu).
3. Wysokość: y na wysokości satelity; średnia wysokość orbity w [t₀, t₀+72 h) jako zmienna.
   anom_tlo = ln(ρ_obs/ρ_MSIS) na wysokości satelity; dla danych bez kolumny MSIS — pymsis NRLMSISE-00.
4. Pozostała metoda bez zmian (D013–D024).
5. Kryteria z §2 planu; K4 = współczynnik A_NO ujemny w modelu B dopasowanym osobno w każdym cyklu
   (2006–2019 / 2020–2024).
6. K3: jednostronny test permutacyjny współczynnika A_NO metodą Freedmana–Lane'a, 10 000 permutacji,
   ziarno 20261209. ODSTĘPSTWO od §5.5: zwykła permutacja A_NO daje w symulacji 12,6–14,9% fałszywych odrzuceń
   przy b = 0, Freedman–Lane 5,3%. Test z §5.5 raportowany dodatkowo.
7. Interpretacja:
   – POTWIERDZENIE: spełnione wszystkie 4 kryteria;
   – OBALENIE: dolna granica 90% CI współczynnika A_NO > −0,10 (jednostronny test równoważności na poziomie 5%;
     −0,10 ≈ 2,8% gęstości na typowe odchylenie A_NO);
   – NIEROZSTRZYGNIĘTE: wszystko inne.
8. Burze z pilotażu (2002–2005) nie wchodzą do testu.

- **Podstawa:** `results/d025_kategorie_symulacja.txt`, `_v2.txt`, `_v3.txt` (dane syntetyczne, n = 277).
  Wariant ostateczny (`_v3`): fałszywe POTWIERDZENIE przy b = 0: 5,0%; OBALENIE przy b = −0,10: 4,7%;
  POTWIERDZENIE przy b = −0,20: 90%. Definicja kategorii odniesienia w pkt 2 dopisana na prośbę autora
  (szkic jej nie podawał; symulacja `_v3` używa tej definicji).

---

## D026 — OMNIWeb jako źródło OMNI, reguła I8 (orbity ESA/TU Delft) i kontrola MSIS przed budową tabeli (ZAPISANE PRZED ANALIZĄ, 2026-12-09)

- **Stan w chwili zapisu:** tabela testu potwierdzającego (`results/potwierdzajacy_tabela.csv`) w tej gałęzi nie istnieje;
  y, anom_tlo ani żadna zależność y–A_NO dla burz 2006–2024 nie były tu liczone ani oglądane. Kod tabeli
  (`src/potwierdzajacy_dane.py`) i A_NO 2006–2024 (`results/anomalia_no_v4_2006_2024.csv`, bez danych gęstości) pochodzą
  z commitu `13d2b5b` (gałąź `ccr-621c07a8-20w4nw`). Uwaga: sesja, która zrobiła `13d2b5b`, o 13:03 UTC uruchomiła budowę
  tabeli w swoim kontenerze; jej wyniku nie widziałem i z niego nie korzystam.

### 1. Źródło OMNI: OMNIWeb (akceptacja autora)

- **Decyzja:** godzinowe OMNI2 2001–2024 biorę z interfejsu OMNIWeb (`https://omniweb.gsfc.nasa.gov/cgi/nx1.cgi`,
  `res=hour`, `spacecraft=omni2`, zmienne 15, 16, 23, 24, 38, 40, 49, 50), zapis bez obróbki jako
  `data/raw/omniweb/omni2_hour_YYYY.html`; adres, sumy i opis w `data/README.md`. Pliki SPDF `omni2_YYYY.dat`, jeśli są
  w `data/raw/`, mają w `src/omni.py` pierwszeństwo (ten sam zbiór).
- **Powód:** SPDF (`spdf.gsfc.nasa.gov`) 2026-12-09 zrywał połączenia; OMNIWeb udostępnia ten sam zbiór OMNI2.
- **Wynik kontroli równoważności** (policzony w `13d2b5b`, PRZED tym wpisem; nie dotyczy danych gęstości):
  etap 3d przeliczony na danych z OMNIWeb daje `results/anomalia_no_v4_2002_2005.csv` i `placebo_no_v4.csv` identyczne
  co do bajtu z wersjami w Git; kolumny OMNI tabeli pilotażu (energia Newella, całka Ap, liczby godzin, F10.7_81,
  F10.7(t₀)) zgodne do zaokrąglenia zapisu CSV (względnie ≤ 4·10⁻⁶); braki 2002–2024 jak w pliku SPDF (201 624 h;
  Dst, ap: 0; F10.7: 264 h).
- **Powtórzenie w tej sesji (2026-12-09, ok. 13:10 UTC):** wszystkie 24 pliki pobrane ponownie mają SHA-256 identyczne
  z tabelą w `data/README.md`, więc dane są te same co w kontroli powyżej.

### 2. Reguła I8 — orbity w zbiorach TU Delft/ESA (akceptacja autora)

- Pliki ESA/TU Delft mają wiersze co 10 s lub 30 s (nie przedziały 3° jak u Suttona). Orbitę wyznacza węzeł wstępujący
  z kolumny szerokości (D019), na wszystkich wierszach. Orbitę dzielę na 120 równych przedziałów czasu (odpowiednik 120
  przedziałów 3°; długość orbity = czas do pierwszego wiersza następnej orbity, gdy ta nie jest odrzucona przez I1,
  inaczej mediana). Orbita ważna, gdy ≥ 108 przedziałów ma ≥ 1 wiersz W2 (odpowiednik D019). Średnia orbitalna ρ, r
  i wysokości = średnia średnich z przedziałów. Brzmienie jak w nagłówku `src/potwierdzajacy_dane.py` (`13d2b5b`).

### 3. Kontrola MSIS na poziomie burz, PRZED budową tabeli (reguła autora, ustalona z góry)

- **Cel:** D025 pkt 3 liczy anom_tlo z kolumny MSIS pliku dla Suttona i z pymsis dla danych ESA. Sprawdzam, czy obie
  drogi dają to samo anom_tlo na tych samych burzach.
- **Burze:** przypisane wg D025 pkt 2 do kategorii CHAMP-Sutton (35) i GRACE-A-Sutton (25), z ≥ 1 ważną orbitą w oknie tła.
- **Dwie drogi, te same wiersze i orbity** (wiersze Suttona po usunięciu duplikatów, czas GPS → UTC, orbity wg D019/I1–I3,
  okna tła wg D019): (a) r = ρ_obs / kolumna MSIS pliku (D022, D025 pkt 3); (b) r = ρ_obs / ρ_pymsis, pymsis NRLMSISE-00
  (`version=0`), indeksy z `data/raw/SW-All.csv`, wejście: czas UTC, długość, szerokość i wysokość z pliku Suttona.
  W obu: średnia r w orbicie, mediana po ważnych orbitach okna tła, anom_tlo = ln(mediany).
- **Statystyki:** korelacja Pearsona r między anom_tlo (a) i (b); SD różnicy (b − a); SD anom_tlo drogą (a); SD z ddof = 1.
- **Reguła:** decyduje okno tła −3…−1 (główne), oceniane OSOBNO w każdej z dwóch kategorii. Jeśli w obu kategoriach
  r ≥ 0,95 i SD różnicy < 1/3 SD anom_tlo — D025 zostaje bez zmian. Jeśli nie — zatrzymuję się i pytam autora przed
  budową tabeli. Okna −2…−1 i −5…−1 oraz obie kategorie łącznie raportuję obok, bez wpływu na decyzję.
- Wynik dopisuję poniżej po policzeniu (`src/kontrola_msis_burze.py`, `results/kontrola_msis_burze.txt`).
- **Wynik (2026-12-09, policzony PO zapisaniu reguły; `results/kontrola_msis_burze.txt`, commit z tym wpisem):**
  okno −3…−1: CHAMP-Sutton (35 burz) r = 0,979, SD różnicy 0,039 przy SD anom_tlo 0,159 (iloraz 0,24);
  GRACE-A-Sutton (25 burz) r = 0,977, SD różnicy 0,049 przy SD anom_tlo 0,219 (iloraz 0,22). Reguła spełniona w obu
  kategoriach → **D025 bez zmian**, budowa tabeli. Obok (bez wpływu na decyzję): okna −2…−1 i −5…−1 r = 0,961–0,982,
  iloraz 0,22–0,30; łącznie (60 burz, −3…−1) r = 0,977, iloraz 0,23. Do wiadomości: średnia różnica (pymsis − kolumna
  Suttona) = −0,031 (CHAMP) i −0,035 (GRACE-A), tzn. pymsis daje gęstość MSIS ok. 3% wyższą niż kolumna pliku, więc
  anom_tlo z pymsis (kategorie ESA) jest systematycznie o ok. 0,03 niższe niż z kolumny Suttona. Reguła z góry tego nie
  obejmowała; nic nie zmieniam.

### 4. I12 — skala czasu w plikach ESA/TU Delft (sprawdzone 2026-12-09, przed budową tabeli)

- Wszystkie 1809 plików dziennych ESA/TU Delft użytych w tabeli (GRACE-A 579, GRACE-FO 1 828, Swarm C POD 380,
  Swarm A POD 22): atrybut globalny `TIME SYSTEM = UTC`, zmienna `time` typu CDF_EPOCH z opisem „CDF Epoch (UTC time
  system)”. Czasu nie przeliczam; `src/potwierdzajacy_dane.py` przerywa pracę, gdy plik ma inny TIME SYSTEM.
- Sprawdzenie empiryczne (`results/kontrola_czasu_esa.txt`): 10 dni CHAMP i GRACE-A 2006–2010, TU Delft a Sutton po
  GPS → UTC — szerokości zgodne przy przesunięciu 0 s (mediana |Δszer.| < 0,001°); przy przesunięciu o GPS − UTC
  (14–15 s) rozjazd ok. 0,9–1,0°. Oba zbiory są więc w tej samej skali UTC, a przeliczenie Suttona (D011 pkt 2) jest
  poprawne. GRACE-FO i Swarm sprawdzone tylko z metadanych (brak drugiego zbioru do porównania).

---

> **Interpretacje I13–I14 są ZAPISANE PO FAKCIE (2026-12-09).** Oba wybory zastosowano w `src/potwierdzajacy_odpornosc.py`
> i opisano w nagłówku `results/potwierdzajacy_odpornosc.txt` (commit `9b75fa3`), ale nie trafiły do rejestru przed
> policzeniem testów odporności. Wpisuję je tu dla kompletności; nie można ich traktować jako zapisanych przed analizą.
> Werdykt testu potwierdzającego (NIEROZSTRZYGNIĘTE) liczono wcześniej i nie zależy od nich.

## I13 — Wariant Ap w teście odporności D010 (ZAPISANE PO FAKCIE, 2026-12-09)

- **Interpretacja (zastosowana):** D010 nie mówi, w którym wariancie Ap (ln(Ap+1) czy spline Ap, D008/D009) liczyć model ln P
  z interakcją spline fazy orientacji TIMED × F10.7_81. Liczony był w wariancie **ln(Ap+1)**, czyli tym z analizy głównej (D014);
  reszta jak w D009 (model na wszystkich dniach 2002–2024, A_NO poza próbą „bez roku t₀”).
- **Zastosowano i wyniki:** `9b75fa3` (`src/potwierdzajacy_odpornosc.py`, wariant R4; `results/potwierdzajacy_odpornosc.txt`,
  `results/anomalia_no_v4_warianty_2006_2024.csv`, kolumna `A_NO_lnAp_fazaxF81`).
- **Uzasadnienie:** test odporności zmienia jeden element analizy głównej naraz; analiza główna używa ln(Ap+1) (D014).
  Wariantu ze spline'em Ap z interakcją nie liczono.

## I14 — Liczność próby w teście odporności D013 (całka Ap) (ZAPISANE PO FAKCIE, 2026-12-09)

- **Interpretacja (zastosowana):** w wariancie R3 (energia = całka Ap, D013) próbę wyznaczono tą samą regułą co w analizie
  głównej (D020: ≥ 66 z 72 godzin w [t₀, t₀ + 72 h)), ale zastosowaną do godzin ap, a nie do godzin z V, By, Bz.
  Burze odrzucone w analizie głównej tylko z powodu braków wiatru słonecznego wracają więc do próby: n = 275 zamiast 269
  (burze 299, 356, 363, 377, 394, 397). Próba nie jest wspólna z analizą główną.
- **Zastosowano i wyniki:** `9b75fa3` (`src/potwierdzajacy_odpornosc.py`, wariant R3; `results/potwierdzajacy_odpornosc.txt`).
- **Uzasadnienie:** w pilotażu wariant D013 (z D023) też obejmował burze bez całki Newella (burze 63 i 64); całka Ap nie zależy
  od danych wiatru słonecznego. Wariantu R3 na próbie ograniczonej do 269 burz nie liczono.
