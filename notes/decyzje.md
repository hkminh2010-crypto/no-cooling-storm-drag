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

## D006 — [DO UZUPEŁNIENIA] (ZAPISANE PO FAKCIE, 2026-12-08)

- W repozytorium (kod, raporty, opisy commitów) nie ma żadnego odwołania do D006. Nie potrafię odtworzyć,
  czego dotyczyła. Kandydaci z historii: (a) przejście z metody lokalnej (etap 3, okno −30…−4, §5.3 planu)
  na model globalny — to jest odstępstwo od planu, które w kodzie opisuje dopiero D007;
  (b) liczenie od etapu 3c tylko MeasuredPower (patrz zamknięcie D002 poniżej).
- **Treść, commit zastosowania i z wynikami:** [DO UZUPEŁNIENIA]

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
