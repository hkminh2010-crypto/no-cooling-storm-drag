# Plan badawczy: anomalia chłodzenia NO a reakcja termosfery na burze geomagnetyczne

**Autor:** [imię i nazwisko]
**Wersja:** 1.0 (8 grudnia 2026)
**Cel praktyczny:** samodzielne badanie naukowe do Research Supplement w aplikacji na MIT (wybór kierunku: Aeronautics and Astronautics)
**Charakter pracy:** w 100% obliczeniowa (Python), weryfikowana na rzeczywistych pomiarach satelitarnych

---

## 1. Pytanie badawcze

Czy nietypowo wysoka moc chłodzenia termosfery przez tlenek azotu (NO), obserwowana w dniach **przed** burzą geomagnetyczną, pozwala lepiej przewidzieć, o ile wzrośnie gęstość atmosfery (a więc opór satelitów) w trakcie burzy, niż modele oparte wyłącznie na energii burzy i aktywności Słońca?

## 2. Hipotezy

**H₁ (główna):** Dla burz geomagnetycznych z lat 2002–2024 anomalia mocy chłodzenia NO z 1–3 dni przed burzą (względem modelu referencyjnego, patrz §5.3) jest **ujemnie** związana ze względnym przyrostem gęstości termosfery na wysokości ok. 400 km. Dodanie tej zmiennej do modelu bazowego istotnie zmniejsza błąd przewidywania na burzach niewykorzystanych do dopasowania, a znak efektu jest taki sam w dwóch niezależnych cyklach słonecznych.

**H₀ (zerowa):** Anomalia chłodzenia NO nie poprawia przewidywań ponad to, co daje model bazowy, a poprawa nie różni się od uzyskanej po losowym przetasowaniu tej zmiennej.

**Kryteria rozstrzygnięcia (zapisane z góry, przed analizą pełnych danych):**

1. Współczynnik przy anomalii NO jest ujemny.
2. Model B ma mniejszy błąd RMSE niż model A w walidacji krzyżowej „zostaw jedną burzę”.
3. Test permutacyjny daje p < 0,05.
4. Znak efektu powtarza się przy trenowaniu na jednym cyklu i testowaniu na drugim.

H₁ uznaję za potwierdzoną, gdy spełnione są wszystkie cztery warunki. Wielkość efektu raportuję zawsze, niezależnie od wyniku.

## 3. Uzasadnienie fizyczne

- Podczas burzy energia wiatru słonecznego ogrzewa termosferę, która się rozszerza. Gęstość na wysokości orbity rośnie, a satelity tracą wysokość szybciej.
- NO emituje promieniowanie podczerwone (5,3 µm) i działa jak „termostat”, który odprowadza ciepło w kosmos.
- Jeśli przed burzą w termosferze jest już nietypowo dużo NO, ta sama dawka energii powinna dać mniejszy wzrost temperatury i gęstości.

## 4. Stan wiedzy i luka badawcza

**Co już wiadomo:**

| Praca | Wniosek |
|---|---|
| Knipp i in. (2013), GRL | Wcześniejsza aktywność może zwiększyć produkcję NO, stłumić reakcję termosfery i zepsuć prognozy gęstości (kilka burz, analiza jakościowa). |
| McGranaghan i in. (2014), Space Weather | NO z aktywności przed burzą działa jak dodatkowe przygotowanie termosfery. |
| Knipp i in. (2017), Space Weather | Duża emisja NO skraca okres podwyższonej gęstości po burzach zaczynających się od fali uderzeniowej. |
| Mlynczak i in. (2015, 2018) | Dzienna moc NO z SABER silnie koreluje z F10.7, Ap i Dst; indeksy TCI (średnie 60-dniowe). |
| Zhang i in. (2026), GRL | Symulacje: promieniowanie Słońca przed burzą wpływa na odpowiedź gęstości, m.in. przez chłodzenie NO. |
| Pedersen i in. (2026) | 278 burz z lat 2010–2024: statystyczne badanie zmian gęstości, normalizacja do wspólnej wysokości. |

**Luka (do potwierdzenia w przeglądzie literatury):** nie znalazłem pracy, która jednocześnie

- używa wyłącznie przedburzowych obserwacji chłodzenia NO,
- liczy anomalię względem modelu opartego na F10.7 i Ap,
- sprawdza dodatkową wartość predykcyjną na wieloletniej próbie burz,
- testuje przenoszalność wyniku między cyklami słonecznymi.

**Zadanie na start:** przeczytać w całości Knipp 2013, Knipp 2017, McGranaghan 2014, Pedersen 2026 i Zhang 2026 oraz przejrzeć prace, które je cytują (Google Scholar → „Cytowane przez”).

## 5. Dane i metoda

### 5.1 Źródła danych (wszystkie bezpłatne)

| Dane | Źródło | Zakres |
|---|---|---|
| Gęstość termosfery (CHAMP, GRACE, GRACE-FO, Swarm) | TU Delft: https://thermosphere.tudelft.nl | 2000–2026 |
| Dzienna globalna moc NO i CO₂ | SABER (NASA/GATS): https://data.gats-inc.com/saber/Version2_0/SABER_cooling/ | od 2002 |
| Wiatr słoneczny, Ap, Kp, Dst/SYM-H, F10.7 | NASA OMNIWeb: https://omniweb.gsfc.nasa.gov | cały okres |
| Model referencyjny atmosfery | NRLMSIS 2.0 (pakiet Python `pymsis`) | — |

### 5.2 Wybór burz

- Kryterium: minimum Dst ≤ −50 nT (wartość do ustalenia w pilotażu; alternatywnie Kp ≥ 6).
- Początek burzy (t₀): pierwsze przekroczenie progu.
- Wymagania: pełne pokrycie danymi gęstości od t₀ − 3 dni do t₀ + 3 dni oraz dostępne dane SABER z dni −30…−1.
- Wykluczenie: burze, w których dni −3…−1 wypadają przy zmianie orientacji (yaw) satelity TIMED.
- Burze bezpośrednio po sobie: decyzja w pilotażu (osobna kategoria lub wykluczenie), zapisana przed pełną analizą.

### 5.3 Zmienne

**Odpowiedź (y):** względny przyrost gęstości

- gęstość uśredniona po orbicie, sprowadzona do 400 km przez stosunek do NRLMSIS: ρ₄₀₀ = ρ_obs · ρ_MSIS(400 km) / ρ_MSIS(h_sat),
- tło: mediana z dni −3…−1,
- y = log(maks. ρ₄₀₀ w oknie 0…+2 dni / tło).
- Wariant dodatkowy: całka przyrostu w oknie 0…+3 dni.

**Anomalia NO (A_NO), zmienna główna:**

1. Regresja log(P_NO) na F10.7 i Ap dopasowana **lokalnie**, tylko na dniach −30…−4 przed burzą.
2. A_NO = średnia reszt z dni −3…−1.

Lokalne okno ogranicza artefakty próbkowania SABER (wąski zakres godzin lokalnych w danym dniu, okresowe zmiany pokrycia szerokości geograficznych), bo w ciągu kilku tygodni geometria obserwacji zmienia się powoli. Faza cyklu orientacji TIMED wchodzi do modelu jako zmienna kontrolna.

Nazwa robocza: *anomalia obserwowanej mocy chłodzenia NO względem modelu referencyjnego*. To nie jest bezpośredni pomiar „nadmiaru NO”.

**Zmienne kontrolne:**

- energia burzy: całka funkcji sprzężenia Newella (z OMNI) lub całka Ap w oknie 0…+2 dni,
- F10.7 (średnia 81-dniowa) i F10.7 z dnia burzy,
- pora roku (sin i cos dnia roku),
- szerokość geograficzna i czas lokalny orbity satelity gęstościowego.

### 5.4 Modele

- **Model A (bazowy):** y ~ energia + F10.7 + pora roku + geometria orbity
- **Model B:** model A + A_NO

Najpierw regresja liniowa (interpretowalna). Opcjonalnie las losowy jako sprawdzenie, czy wynik nie zależy od wyboru modelu.

### 5.5 Testy

1. **Walidacja krzyżowa „zostaw jedną burzę”:** porównanie RMSE modelu A i B.
2. **Test permutacyjny:** 10 000 losowych przetasowań A_NO między burzami → rozkład poprawy RMSE przy braku efektu → p-wartość.
3. **Test między cyklami:** trening na CHAMP/GRACE (2002–2010), test na Swarm/GRACE-FO (2014–2024), i odwrotnie.
4. **Odporność:** inne okno tła, inny próg burzy, wariant całkowy y, osobno dla każdego satelity.

### 5.6 Przełożenie na inżynierię

Na koniec wynik zostanie przeliczony na stratę wysokości przykładowego satelity (np. CubeSat 3U na 400 km): o ile metrów mniej lub więcej spadnie w trakcie burzy przy wysokiej i niskiej anomalii NO.

## 6. Pilotaż (decyzja GO / NO-GO)

**Czas:** 4–6 tygodni
**Zakres:** ok. 30 burz z lat 2002–2005 (CHAMP, GRACE)

**Cel:** sprawdzić, czy cały proces danych działa i czy sygnał w ogóle jest widoczny.

**Reguła decyzji (zapisana z góry):**

- **GO:** współczynnik przy A_NO ujemny i stabilny przy zmianie okna tła, model B nie gorszy od A w walidacji krzyżowej → pełna analiza.
- **NO-GO:** znak niestabilny lub brak sygnału → przejście na plan B.

Wyniki pilotażu nie będą użyte do testu końcowego (burze z pilotażu raportuję osobno albo powtarzam na nich test na końcu jako kontrolę).

## 7. Plan B (te same dane i skrypty)

**Hipoteza zapasowa:** obserwacyjny test wpływu promieniowania Słońca przed burzą (F10.7) na względny przyrost gęstości na wielu burzach. Praca Zhang i in. (2026) pokazała ten efekt w symulacjach. Test na rzeczywistych danych z dwóch cykli słonecznych byłby jego niezależną weryfikacją.

## 8. Harmonogram

| Okres | Zadania | Rezultat |
|---|---|---|
| Grudzień 2026 | Przegląd literatury, konfiguracja środowiska (Python, Git), maile do potencjalnych opiekunów | Notatki z 10–15 prac, repozytorium |
| Styczeń 2027 | Pobranie danych, skrypty wczytujące, wykres jednej burzy (np. maj 2024) | Działający proces danych |
| Luty – połowa marca 2027 | **Pilotaż** (§6) | Decyzja GO / NO-GO |
| Marzec – maj 2027 | Pełny katalog burz, zmienne, modele A i B | Tabela burz, pierwsze wyniki |
| Czerwiec – lipiec 2027 | Testy permutacyjne, test między cyklami, testy odporności | Wyniki końcowe |
| Sierpień – wrzesień 2027 | Pisanie artykułu, poprawki po uwagach opiekuna | Preprint |
| Październik 2027 | Publikacja preprintu, Research Supplement, list od opiekuna | Gotowe materiały do aplikacji |
| Listopad 2027 – styczeń 2028 | Aplikacja na MIT (terminy sprawdzić na mitadmissions.org) | Złożona aplikacja |

## 9. Ryzyka i sposoby ograniczenia

| Ryzyko | Ograniczenie |
|---|---|
| Ktoś opublikował już to samo | Dokładny przegląd literatury w grudniu; w razie trafienia zawęzić pytanie lub przejść na plan B |
| Artefakty próbkowania SABER | Lokalna linia bazowa, wykluczenie burz przy zmianie orientacji, faza orientacji jako zmienna kontrolna |
| A_NO silnie skorelowana z energią burzy | Okno anomalii wyłącznie przed burzą; sprawdzenie współliniowości (VIF) |
| Za mało burz | Połączenie kilku satelitów, łagodniejszy próg burzy |
| Systematyczne różnice między zbiorami gęstości (nawet ok. 30%) | Porównania wewnątrz jednego satelity; względny, a nie bezwzględny przyrost |
| Wynik nierozstrzygający | Raportować przedziały ufności; plan B |
| Brak opiekuna | Napisać do kilku osób (np. Centrum Badań Kosmicznych PAN, uczelnie techniczne); ewentualnie konsultacje mailowe z autorami cytowanych prac |

## 10. Narzędzia

- Python 3: `numpy`, `pandas`, `scipy`, `matplotlib`, `scikit-learn`, `statsmodels`, `pymsis`
- Git i GitHub (publiczne repozytorium z kodem, żeby dało się powtórzyć wyniki)
- Jupyter do eksploracji, zwykłe skrypty `.py` do analizy końcowej
- Zotero do zarządzania literaturą

## 11. Rezultaty końcowe

1. Artykuł w języku angielskim (preprint, np. arXiv lub ESS Open Archive; ewentualnie zgłoszenie do czasopisma).
2. Publiczne repozytorium z kodem i instrukcją odtworzenia wyników.
3. Research Supplement do MIT: streszczenie, opis własnego wkładu, list od opiekuna.
4. Opcjonalnie: konkurs naukowy (np. E(x)plory, EUCYS).

## 12. Najbliższe kroki (ten tydzień)

- [ ] Założyć repozytorium i folder `data/`, `src/`, `notes/`
- [ ] Pobrać i przeczytać Knipp 2013 oraz McGranaghan 2014
- [ ] Pobrać plik dziennej mocy NO z SABER i zrobić wykres 2002–2024
- [ ] Pobrać dane OMNI (Dst, Ap, F10.7) dla tego samego okresu
- [ ] Napisać do 2–3 potencjalnych opiekunów
