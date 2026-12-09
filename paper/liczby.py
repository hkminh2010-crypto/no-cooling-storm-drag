"""
liczby.py — every number used in the manuscript, read from files in results/ (never typed by hand).

Each entry: LaTeX macro name, file in results/, a substring that selects the line (the n-th line containing it,
counting from 1), and a regular expression whose first group is the number exactly as printed in that file.
The value is written to paper/liczby.tex as \\newcommand{\\name}{value}. A leading '-' becomes a typographic minus;
a leading '+' is dropped. Flag 'abs' drops the sign (used where the text says "lower by X%").

paper/test_liczby.py checks that (1) every macro value is found again in its source file, and (2) every number
that appears in the manuscript (after macro expansion) occurs somewhere in results/ (or, for a short documented list
of method constants, in notes/decyzje.md).

Usage (from the repository root):  python paper/liczby.py   ->  paper/liczby.tex
"""

import re
import sys
from pathlib import Path

R = Path("results")
WYJ = Path("paper/liczby.tex")
N = r"([+-]?\d+(?:\.\d+)?)"           # a number as printed in results files

# (macro, file, line selector, n-th matching line, regex, flags)
W = []


def d(makro, plik, linia, wzor, nr=1, flagi=""):
    W.append((makro, plik, linia, nr, wzor, flagi))


PW = "potwierdzajacy_modele_wynik.txt"
# --- confirmatory test, main result --------------------------------------------------------------------------
d("nC", PW, "K1  współczynnik", r"próba główna n = (\d+)")
d("bC", PW, "K1  współczynnik", r"\): " + N)
d("seC", PW, "K1  współczynnik", r"\(SE (\d+\.\d+)\)")
d("loNinetyC", PW, "90% CI [", r"90% CI \[" + N, flagi="")
d("hiNinetyC", PW, "90% CI [", r"90% CI \[[^,]+, " + N)
d("loNinetyFiveC", PW, "90% CI [", r"95% CI \[" + N)
d("hiNinetyFiveC", PW, "90% CI [", r"95% CI \[[^,]+, " + N)
d("nCommonC", PW, "próba WSPÓLNA (n =", r"n = (\d+)")
d("bCmThree", PW, "tło −3…−1:", r"tło −3…−1: " + N)
d("bCmTwo", PW, "tło −2…−1:", r"tło −2…−1: " + N)
d("loCmTwo", PW, "tło −2…−1:", r"95% CI \[" + N)
d("hiCmTwo", PW, "tło −2…−1:", r"95% CI \[[^,]+, " + N)
d("bCmFive", PW, "tło −5…−1:", r"tło −5…−1: " + N)
d("loCmFive", PW, "tło −5…−1:", r"95% CI \[" + N)
d("hiCmFive", PW, "tło −5…−1:", r"95% CI \[[^,]+, " + N)
d("rmseAC", PW, "LOSO-RMSE", r"A = (\d+\.\d+)")
d("rmseBC", PW, "LOSO-RMSE", r"B = (\d+\.\d+)")
d("pFLC", PW, "Freedman–Lane", r"p = (\d+\.\d+)")
d("nPerm", PW, "Freedman–Lane", r"(\d+) permutacji")
d("nCycOne", PW, "2006–2019 (n =", r"n = (\d+)")
d("bCycOne", PW, "2006–2019 (n =", r"\): " + N)
d("loCycOne", PW, "2006–2019 (n =", r"95% CI \[" + N)
d("hiCycOne", PW, "2006–2019 (n =", r"95% CI \[[^,]+, " + N)
d("nCycTwo", PW, "2020–2024 (n =", r"n = (\d+)")
d("bCycTwo", PW, "2020–2024 (n =", r"\): " + N)
d("loCycTwo", PW, "2020–2024 (n =", r"95% CI \[" + N)
d("hiCycTwo", PW, "2020–2024 (n =", r"95% CI \[[^,]+, " + N)
d("pShuffleC", PW, "Test z §5.5", r"p = (\d+\.\d+)")

# --- robustness of the confirmatory test (summary table) ----------------------------------------------------------
PO = "potwierdzajacy_odpornosc.txt"
for mak, klucz in (("RA", "R1 D002 GlobalPower"), ("RB", "R2 D014 spline Ap"), ("RC", "R3 D013 całka Ap"),
                   ("RD", "R4 D010 faza × F10.7_81")):
    lin = r"\|\s*(\d+)\s*\|\s*([+-]?\d\.\d+)\s*\|\s*\[([+-]?\d\.\d+), ([+-]?\d\.\d+)\]\s*\|\s*\[([+-]?\d\.\d+), ([+-]?\d\.\d+)\]" \
          r"\s*\|\s*(\d\.\d+) / (\d\.\d+)\s*\|\s*(\d\.\d+)\s*\|\s*([+-]?\d\.\d+) / ([+-]?\d\.\d+)\s*\|\s*(\d\.\d+)"
    for j, pole in enumerate(("n", "b", "loNinety", "hiNinety", "loNinetyFive", "hiNinetyFive", "rmseA", "rmseB",
                              "pFL", "bCycOne", "bCycTwo", "pShuffle"), start=1):
        d(f"{pole}{mak}", PO, "  " + klucz + " ", lin, flagi=f"group{j}")
d("rNewellAp", PO, "Korelacja energii", r"całka Ap: (\d\.\d+)")
d("rGlobal", PO, "Korelacja z A_NO analizy głównej", r"GlobalPower (\d\.\d+)")
d("rSpline", PO, "Korelacja z A_NO analizy głównej", r"splAp (\d\.\d+)")
d("rPhase", PO, "Korelacja z A_NO analizy głównej", r"F10\.7_81 (\d\.\d+)")

# --- pilot ------------------------------------------------------------------------------------------------------
PP = "pilotaz_modele_wynik.txt"
d("nP", PP, "próba główna n =", r"próba główna n = (\d+)")
d("nCommonP", PP, "próba główna n =", r"wspólna n = (\d+)")
d("rmseAP", PP, "LOSO-RMSE", r"A = (\d+\.\d+)")
d("rmseBP", PP, "LOSO-RMSE", r"B = (\d+\.\d+)")
for mak, okno, nr in (("PmThree", "tło −3…−1:", 1), ("PmTwo", "tło −2…−1:", 1), ("PmFive", "tło −5…−1:", 1)):
    d(f"b{mak}", PP, okno, r": " + N, nr)
    d(f"lo{mak}", PP, okno, r"\[" + N, nr)
    d(f"hi{mak}", PP, okno, r"\[[^,]+, " + N, nr)
d("bP", PP, "tło −3…−1 (n = 97)", r"\): " + N)
d("loP", PP, "tło −3…−1 (n = 97)", r"\[" + N)
d("hiP", PP, "tło −3…−1 (n = 97)", r"\[[^,]+, " + N)
PR = "pilotaz_odpornosc.txt"
d("rmseBPspline", PR, "LOSO-RMSE (tło −3…−1, próba główna): A = 0.21521, B = 0.21540", r"B = (\d+\.\d+)")
d("nPgrace", PR, "próba główna n = 90", r"n = (\d+)")
d("nPapint", PR, "próba główna n = 99", r"n = (\d+)")

# --- data and samples ---------------------------------------------------------------------------------------------
PD = "potwierdzajacy_dane_kontrole.txt"
d("nStormsConf", PD, "burze: 293", r"burze: (\d+)")
d("nAssigned", PD, "burze: 293", r"z przypisanym satelitą: (\d+)")
d("nCatChampS", PD, "CHAMP-Sutton           33", r"CHAMP-Sutton\s+\d+\s+\d+\s+(\d+)")
d("nCatGraceS", PD, "GRACE-A-Sutton         25", r"GRACE-A-Sutton\s+\d+\s+\d+\s+(\d+)")
d("nCatGraceT", PD, "GRACE-A-TUD            69", r"GRACE-A-TUD\s+\d+\s+\d+\s+(\d+)")
d("nCatGfo", PD, "GRACE-FO               12", r"GRACE-FO\s+\d+\s+\d+\s+(\d+)")
d("nCatSwarm", PD, "Swarm                  50", r"Swarm\s+\d+\s+\d+\s+(\d+)")
d("nStormAfter", PD, "burza_po_burzy = 1:", r"= 1: (\d+)")
d("sdY", PD, "  y_m3             n=269", r"SD (\d+\.\d+)")
d("medY", PD, "  y_m3             n=269", r"med (\d+\.\d+)")
d("nMsisChamp", "kontrola_msis_burze.txt", "m3    CHAMP-Sutton", r"CHAMP-Sutton\s+(\d+)")
d("rMsisChamp", "kontrola_msis_burze.txt", "m3    CHAMP-Sutton", r"CHAMP-Sutton\s+\d+\s+(\d\.\d+)")
d("qMsisChamp", "kontrola_msis_burze.txt", "m3    CHAMP-Sutton", r"(\d\.\d+)\s+-\d\.\d+\s+\d\.\d+\s*$")
d("rMsisGrace", "kontrola_msis_burze.txt", "m3    GRACE-A-Sutton", r"GRACE-A-Sutton\s+\d+\s+(\d\.\d+)")
d("qMsisGrace", "kontrola_msis_burze.txt", "m3    GRACE-A-Sutton", r"(\d\.\d+)\s+-\d\.\d+\s+\d\.\d+\s*$")
d("offMsisChamp", "kontrola_msis_burze.txt", "m3    CHAMP-Sutton", r"(-\d\.\d+)\s+\d\.\d+\s*$", flagi="abs")
d("offMsisGrace", "kontrola_msis_burze.txt", "m3    GRACE-A-Sutton", r"(-\d\.\d+)\s+\d\.\d+\s*$", flagi="abs")
d("nPilotCat", "pilotaz_dane_kontrole.txt", "burze w katalogu: 115", r"burze w katalogu: (\d+)")
d("nPilotANO", "pilotaz_dane_kontrole.txt", "burze w katalogu: 115", r"z A_NO: (\d+)")
d("nPilotCov", "pilotaz_dane_kontrole.txt", "burze w katalogu: 115", r"z pełnym pokryciem CHAMP: (\d+)")
d("nCatalog", "etap3b_kontrole.txt", "Katalog 2002–2024", r"(\d+) burz")

# --- A_NO construction and artefacts ---------------------------------------------------------------------------
E3 = "etap3d_kontrole.txt"
d("nDaysFit", E3, "Dni z kompletnymi danymi", r"danymi: (\d+)")
d("rSquared", E3, "Model lnAp bez 2005", r"R² = (\d\.\d+)")
d("sdResid", E3, "Model lnAp bez 2005", r"SD reszt = (\d\.\d+)")
d("rVarFinal", E3, "(1) r między wariantami", r"r = (\d\.\d+)")
d("placeboMean", E3, "(2) |średnia placebo", r"lnAp (-\d\.\d+)")
d("rPhaseFinal", E3, "Faza orientacji (dzień −1): burze", r"Pearson r = (-\d\.\d+)")
d("pPhaseFinal", E3, "Faza orientacji (dzień −1): burze", r"\(p = (\d\.\d+)\)")
d("nANOpilot", E3, "Burze: A_NO dla", r"dla (\d+)/115")
d("nPlaceboDays", E3, "Placebo (unikalne dni, n =", r"n = (\d+)\)")
E3C = "etap3c_kontrole.txt"
d("maxApFit", E3C, "Ap w próbie dopasowania: max", r"max (\d+)\.0")
d("nAboveMax", E3C, "burze z max Ap w dniach −5…−1 > max próby", r"próby: (\d+) z")
d("rVarThreeC", E3C, "Korelacja A_NO lnAp a splAp (burze)", r"Pearson r = (-\d\.\d+)")
E3B = "etap3b_kontrole.txt"
d("rApThreeB", E3B, "MeasuredPower: Pearson r = -0.739", r"r = (-\d\.\d+)")

# --- derived numbers (src/artykul_liczby_pochodne.py) -------------------------------------------------------------
LP = "artykul_liczby_pochodne.txt"
d("sdANOC", LP, "SD A_NO, confirmatory main sample", r": (\d\.\d+)$")
d("sdANOP", LP, "SD A_NO, pilot main sample", r": (\d\.\d+)$")
d("effNinetyLn", LP, "confirmatory lower 90% bound -0.1146; x SD", r"x SD = (-\d\.\d+) ln", flagi="abs")
d("effNinetyPct", LP, "confirmatory lower 90% bound -0.1146; x SD", r"= (-\d\.\d)%", flagi="abs")
d("effNinetyFivePct", LP, "confirmatory lower 95% bound", r"= (-\d\.\d)%", flagi="abs")
d("effNinetyPilotSDPct", LP, "confirmatory lower 90% bound x pilot SD", r"= (-\d\.\d)%", flagi="abs")
d("effPointPct", LP, "confirmatory b = -0.0242", r"= (-\d\.\d)%", flagi="abs")
d("marginPct", LP, "refutation margin -0.10 x pilot SD", r"ln = (-\d\.\d)%;", flagi="abs")
d("pilotEffPct", LP, "pilot b (main sample)", r"= (-\d\.\d)%", flagi="abs")
d("ratioPilotConf", LP, "ratio pilot b / confirmatory b", r"= (\d+\.\d)")
d("rmseDiffC", LP, "LOSO-RMSE difference B - A", r"= (\+\d\.\d+)")
d("rYawLocal", LP, "stage 3 (local regression", r"= (\d\.\d+) \(p")
d("nYawLocal", LP, "stage 3 (local regression", r"n = (\d+)\)")
d("maxSplineC", LP, "stage 3c: Pearson r", r"max \|A_NO splAp\| = (\d+\.\d)")
d("rConfPilot", LP, "Pearson r(A_NO, anom_tlo -3..-1)", r"pilot main sample (\d\.\d+)")
d("rConfConf", LP, "Pearson r(A_NO, anom_tlo -3..-1)", r"confirmatory main sample (\d\.\d+)")

# --- protocol simulation (D025, synthetic) ------------------------------------------------------------------------
SV = "d025_kategorie_symulacja_v3.txt"
d("nSim", SV, "n = 277 burz", r"n = (\d+)")
d("simKThreeFL", SV, "K3  Freedman–Lane", r":\s+(\d\.\d+)")
d("simKThreeNaive", SV, "K3b tasowanie A_NO", r":\s+(\d\.\d+)")
d("simFalseConf", SV, "  +0.00  |     0.050", r"\|\s+(\d\.\d+)\s+\|")
d("simRefNull", SV, "  +0.00  |     0.050", r"\|\s+\d\.\d+\s+\|\s+(\d\.\d+)")
d("simRefTen", SV, "  -0.10  |     0.441", r"\|\s+\d\.\d+\s+\|\s+(\d\.\d+)")
d("simConfTen", SV, "  -0.10  |     0.441", r"\|\s+(\d\.\d+)\s+\|")
d("simConfTwenty", SV, "  -0.20  |     0.903", r"\|\s+(\d\.\d+)\s+\|")
d("nSimRep", SV, "1000 powtórzeń na b", r"(\d+) powtórzeń")
PS = "pilotaz_modele_test_syntetyczny.txt"
d("pilotFalseGo", PS, "częstość GO 0.068", r"GO (\d\.\d+)")
d("pilotTrueGo", PS, "częstość GO 0.986", r"GO (\d\.\d+)")
d("pilotConfGoWith", PS, "BEZ anom_tlo częstość GO", r"częstość GO (\d\.\d+);")
d("pilotConfGoWithout", PS, "BEZ anom_tlo częstość GO", r"BEZ anom_tlo częstość GO (\d\.\d+)")
SZ = "artykul_test_syntetyczny_zaklocenie.txt"
d("confMeanWith", SZ, "200 powtórzeń: śr. b̂ -0.0036", r"śr\. b̂ (-\d\.\d+)")
d("confSdWith", SZ, "200 powtórzeń: śr. b̂ -0.0036", r"SD (\d\.\d+)")
d("confPotWith", SZ, "200 powtórzeń: śr. b̂ -0.0036", r"POTWIERDZENIE (\d\.\d+)")
d("confRefWith", SZ, "200 powtórzeń: śr. b̂ -0.0036", r"OBALENIE (\d\.\d+)")
d("confMeanWithout", SZ, "200 powtórzeń: śr. b̂ -0.2101", r"śr\. b̂ (-\d\.\d+)")
d("confPotWithout", SZ, "200 powtórzeń: śr. b̂ -0.2101", r"POTWIERDZENIE (\d\.\d+)")
d("confCovWithout", SZ, "200 powtórzeń: śr. b̂ -0.2101", r"pokrycie 95% CI (\d\.\d+)")
d("nRep", SZ, "200 powtórzeń: śr. b̂ -0.0036", r"(\d+) powtórzeń")
d("confCorr", "potwierdzajacy_modele_test_syntetyczny.txt", "corr(A_NO, anom_tlo_m3) w próbie głównej", r"\+(\d\.\d+)")

# --- Halloween 2003 -------------------------------------------------------------------------------------------------
HW = "halloween_2003.txt"
d("dstMinHw", HW, "Dst: minimum", r"minimum (-\d+) nT", flagi="abs")
d("anoSixtyThree", HW, "A_NO (lnAp, D014) -0.155", r"D014\) (-\d\.\d+)")
d("anoSixtyFour", HW, "A_NO (lnAp, D014) -0.144", r"D014\) (-\d\.\d+)")
d("hoursSixtyThree", HW, "godziny OMNI z V, By, Bz", r": (\d+) z 72", 1)
d("hoursSixtyFour", HW, "godziny OMNI z V, By, Bz", r": (\d+) z 72", 2)
d("noRatioHw", HW, "stosunek maks. / średnia", r"= ×(\d\.\d)")
d("rhoRatioHw", HW, "ρ400: mediana 18–26.10", r"×(\d\.\d)$")
d("gapHw", HW, "burza 64 zaczyna się", r"(\d+) h po")


def latex(s: str, flagi: str) -> str:
    if "abs" in flagi:
        s = s.lstrip("+-")
    s = s.lstrip("+")
    return s.replace("-", r"\ensuremath{-}")


def wartosci() -> dict:
    out = {}
    for makro, plik, linia, nr, wzor, flagi in W:
        linie = [l for l in (R / plik).read_text(encoding="utf-8").splitlines() if linia in l]
        if len(linie) < nr:
            sys.exit(f"{makro}: no line {nr} containing {linia!r} in {plik}")
        m = re.search(wzor, linie[nr - 1])
        if not m:
            sys.exit(f"{makro}: pattern {wzor!r} not found in line {linie[nr - 1]!r} ({plik})")
        g = int(flagi[5:]) if flagi.startswith("group") else None
        if g is not None:
            s = m.group(g)
        else:
            s = next(x for x in m.groups() if x is not None)
        assert re.fullmatch(r"[+-]?\d+(\.\d+)?", s), (makro, s)
        out[makro] = {"surowa": s, "tex": latex(s, flagi), "plik": plik, "linia": linie[nr - 1].strip()}
    return out


def main():
    v = wartosci()
    L = ["% Generated by paper/liczby.py from files in results/. Do not edit by hand.", ""]
    for k, w in v.items():
        assert re.fullmatch(r"[A-Za-z]+", k), k
        L.append(f"\\newcommand{{\\{k}}}{{{w['tex']}}}  % results/{w['plik']}")
    WYJ.write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"{len(v)} numbers -> {WYJ}")


if __name__ == "__main__":
    main()
