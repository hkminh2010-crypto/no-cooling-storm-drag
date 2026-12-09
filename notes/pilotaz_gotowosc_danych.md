# Czy dane gęstości pozwalają zakończyć pilotaż (§6)? — stan 2026-12-09

Dotyczy zmiany źródła gęstości na Sutton v2.3 (D011). Kryteria GO/NO-GO z §6 i hipoteza z §2 są bez zmian.
Zależności A_NO a gęstość nie liczyłem ani nie oglądałem.

## 1. Jakość i kompletność danych (`results/gestosc_sutton_kontrola.txt`)

| | CHAMP | GRACE-A |
|---|---|---|
| Sumy MD5 vs Zenodo | zgodne (4 archiwa) | zgodne (4 archiwa) |
| Okres | 2002-01-01 … 2005-12-31 | 2002-08-01 … 2005-12-31 |
| Brakujące dni | 7 (2002-06-30, 10-09, 10-11; 2004-02-29…03-01; 2005-01-30…31) | 1 (2004-12-10) |
| Dni z < 50% wierszy | 3 | 1 |
| Wiersze | 2 665 542 | 2 315 107 (54 duplikaty) |
| Kody braku / NaN / wartości ≤ 0 | brak | brak |
| Wysokość | 345–461 km | 459–535 km |
| ρ400/ρ (sprowadzenie do 400 km) | mediana 0,92 | mediana 4,8 (do 12,5) |
| Niepewność względna u/ρ | mediana 6,5% | mediana 5,2% (12 wierszy > 50%) |
| ln(ρ/ρ_MSIS) < −2 (wątpliwe) | 0 | 197 wierszy w 51 dniach |

- **Jednostki:** kg/m³ (nagłówek każdego pliku); rzędy wielkości zgodne z NRLMSISE-00 (mediana ln(ρ/ρ_MSIS):
  CHAMP −0,04, GRACE-A −0,19 — znane przesunięcia skali między satelitami, patrz D011).
- **Czas:** GPS; dla 2002–2005 UTC = GPS − 13 s. Przesunięcie zmienia dzień dla < 0,04% wierszy;
  w kodzie uwzględnione.
- **Normalizacja do 400 km:** kolumna pliku odtwarza wzór z §5.3 (z NRLMSISE-00; mediana różnicy 0,0%);
  NRLMSIS 2.0 zamiast 00 zmienia czynnik o medianę < 1%.
- **Geometria orbity:** CHAMP nachylenie 87,3°, GRACE-A 89,0°; LT węzła przesuwa się ok. 2,8 h/miesiąc
  (CHAMP). Czas lokalny i wysokość są w każdym wierszu, więc zmienne kontrolne z §5.3 da się policzyć.

## 2. Pokrycie burz (`results/pokrycie_gestosci_raport.txt`, reguła D011 pkt 8 zapisana przed liczeniem)

| Satelita | pełne pokrycie t₀ ± 3 dni | + A_NO (etap 3d) | + A_NO, burze izolowane |
|---|---|---|---|
| CHAMP (główny) | 106/115 | 99 | 70 |
| GRACE-A (odporność) | 95/115 | 92 | 65 |

Brakujących obserwacji NIE uzupełniam (ani interpolacją, ani symulacją): burza bez pełnego pokrycia odpada
dla danego satelity.

## 3. Wniosek

**Od strony danych gęstości — tak.** Zbiór Sutton v2.3 jest kompletny, spójny i zgodny z wymaganiami §5.3
(normalizacja do 400 km, czas, geometria orbity). Liczba burz z pełnym pokryciem CHAMP i policzonym A_NO (99)
wielokrotnie przekracza „ok. 30 burz” z §6. GRACE-A daje niezależną kontrolę na 92 burzach.

**Pilotażu nie da się jednak jeszcze zakończyć.** Brakuje rzeczy niezwiązanych z jakością gęstości. Trzeba je
zapisać w rejestrze PRZED obliczeniem modeli A i B. Nie zmieniają one kryteriów, tylko je doprecyzowują:

1. **Doprecyzowanie reguły GO z §6** (decyzja autora):
   - które alternatywne okna tła sprawdzają „stabilność znaku” (§5.5 pkt 4 mówi tylko „inne okno tła”);
   - co znaczy „model B nie gorszy od A” (np. RMSE_B ≤ RMSE_A w walidacji „zostaw jedną burzę”);
   - która zmienna energii wchodzi do modelu A: całka sprzężenia Newella czy całka Ap (§5.3 podaje obie);
   - która wersja A_NO jest główna: lnAp czy splAp (etap 3d).
2. **Zatwierdzenie szkicu rejestru D004–D010** (gałąź `ccr-4a6d3f58-06chdz`), w tym rozstrzygnięcia
   „burza po burzy” (D005) i rezygnacji z wykluczania burz przy zmianie orientacji TIMED (§5.2 a D007).
3. **Surowe pliki OMNI i SABER** nie są w tym kontenerze (`data/raw/` zawiera tylko dane Suttona).
   Są potrzebne do zmiennych modelu A. Trzeba je pobrać ponownie i sprawdzić z SHA-256 w `data/README.md`.
   2026-12-09 serwer SPDF zrywał połączenia z tej sesji.
4. **Zmiana źródła danych**: wynik pilotażu będzie opisany jako uzyskany na zbiorze Suttona.
   Gdy TU Delft będzie dostępny, porównanie obu zbiorów wejdzie do testów odporności.
