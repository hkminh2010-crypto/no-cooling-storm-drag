"""
potwierdzajacy_odpornosc.py — testy odporności testu potwierdzającego (D025), wyłącznie te zapisane wcześniej.

Liczone PO werdykcie (results/potwierdzajacy_modele_wynik.txt: NIEROZSTRZYGNIĘTE). Werdyktu nie zmieniają.
Każdy wariant zmienia JEDEN element analizy głównej; reszta metody bez zmian (src/potwierdzajacy_modele.analiza:
K1–K4, Freedman–Lane, test z §5.5, te same permutacje dla tej samej liczności próby, ziarno 20261209):
  R1  D002  — A_NO z GlobalPower zamiast MeasuredPower: model D009 (etap 3d), wariant ln(Ap+1), poza próbą
              „bez roku t₀”, kod src/etap3d_anomalia.py z podmienioną kolumną mocy;
  R2  D014  — A_NO z wariantu ze spline'em Ap (kolumna A_NO_splAp tabeli);
  R3  D013  — energia = całka Ap w [t₀, t₀+72 h) (kolumna energia_ap, ta sama reguła ≥ 66 z 72 h);
  R4  D010  — A_NO z modelu ln P z interakcją spline fazy orientacji × F10.7_81 (osobno N i S;
              src/etap3d_anomalia.macierz(interakcja_fazy=True)), wariant ln(Ap+1) (D014), poza próbą „bez roku”.
  Test z §5.5 pkt 2 jest już w wyniku głównym (D025 pkt 6) i raportowany tu w każdym wariancie.
Próby wariantów wyznaczane tymi samymi warunkami co w src/potwierdzajacy_dane.py (sprawdzane: dla analizy głównej
odtwarzają kolumny proba_*). Wiersz „kategoria” to reguła D025 pkt 7 zastosowana do wariantu — WYŁĄCZNIE
informacyjnie.

Kontrole: A_NO z MeasuredPower tym samym kodem = results/anomalia_no_v4_2006_2024.csv.

Użycie:  python src/potwierdzajacy_odpornosc.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import etap3c_anomalia as e3c  # noqa: E402
import etap3d_anomalia as e3d  # noqa: E402
from potwierdzajacy_modele import CYKLE, OKNA, analiza, raport  # noqa: E402

PLIK_TAB = Path("results/potwierdzajacy_tabela.csv")
PLIK_A_NO = Path("results/anomalia_no_v4_2006_2024.csv")
PLIK_A_NO_WAR = Path("results/anomalia_no_v4_warianty_2006_2024.csv")
PLIK_WYNIK = Path("results/potwierdzajacy_odpornosc.txt")
KOLUMNY_MODELU = ["energia_newell", "F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt",
                  "h_sr_km", "burza_po_burzy", "A_NO"]


def a_no_lnap(moc: str, interakcja_fazy: bool = False) -> pd.Series:
    """A_NO (lnAp, D009) dla burz z t₀ w 2006–2024; kod etapu 3d z wybraną kolumną mocy / interakcją fazy."""
    e3c.MOC = e3d.MOC = moc
    df = e3c.dane_dzienne()
    kat = pd.read_csv(e3d.PLIK_KATALOG_PELNY, parse_dates=["t0"])
    kat = kat[(kat["t0"].dt.year >= 2006) & (kat["t0"].dt.year <= 2024)].reset_index(drop=True)
    dni = pd.DatetimeIndex(kat["t0"].dt.normalize())
    mod = e3d.modele_bez_roku(df, "lnAp", sorted(set(df.index.year)), interakcja_fazy)
    return pd.Series([e3d.a_no(mod[d.year][0], d) for d in dni], index=kat["id"])


def proby(tab: pd.DataFrame, energia: str) -> pd.DataFrame:
    """Flagi prób jak w potwierdzajacy_dane.py, z wybraną kolumną energii i bieżącą kolumną A_NO."""
    t = tab.copy()
    t["energia_newell"] = t[energia]          # analiza() czyta energię z tej kolumny
    wsp = (t["produkt"].notna() & t["pokrycie_glowne"].fillna(False).astype(bool) & (t["n_orbit_burza"] > 0)
           & t["A_NO"].notna() & t["energia_newell"].notna() & t["F107_81"].notna() & t["F107_t0"].notna())
    for k in OKNA:
        m = wsp & (t[f"n_orbit_tlo_{k}"] > 0) & t[KOLUMNY_MODELU + [f"y_{k}", f"anom_tlo_{k}"]].notna().all(axis=1)
        if k == "m5":
            m &= t["pokrycie_m5"].fillna(False).astype(bool)
        t[f"proba_{k}"] = m
    t["proba_glowna"] = t["proba_m3"]
    t["proba_wspolna"] = t["proba_m3"] & t["proba_m2"] & t["proba_m5"]
    return t


def wiersz(nazwa: str, r: dict) -> str:
    g = r["glowny"]
    return (f"  {nazwa:30s} | {r['n_glowna']:3d} | {g['b']:+.4f} | [{g['lo90']:+.4f}, {g['hi90']:+.4f}] | "
            f"[{g['lo95']:+.4f}, {g['hi95']:+.4f}] | {r['rmse_A']:.5f} / {r['rmse_B']:.5f} | {r['p_fl']:.4f} | "
            f"{r['cykl_' + CYKLE[0]]['b']:+.4f} / {r['cykl_' + CYKLE[1]]['b']:+.4f} | {r['p_55']:.4f} | {r['WERDYKT']}")


def main():
    tab = pd.read_csv(PLIK_TAB, parse_dates=["t0"])
    v4 = pd.read_csv(PLIK_A_NO).set_index("id")

    kontrola = proby(tab, "energia_newell")
    for c in ["proba_m3", "proba_m2", "proba_m5", "proba_wspolna"]:
        assert (kontrola[c] == tab[c]).all(), c

    a_mp = a_no_lnap("MeasuredPower")
    roz_mp = np.nanmax(np.abs(a_mp.to_numpy() - v4.loc[a_mp.index, "A_NO_lnAp"].to_numpy()))
    zg_brak = (a_mp.isna() == v4.loc[a_mp.index, "A_NO_lnAp"].isna()).all()
    assert roz_mp < 1e-4 and zg_brak, roz_mp
    a_gp = a_no_lnap("GlobalPower")
    a_fx = a_no_lnap("MeasuredPower", interakcja_fazy=True)
    pd.DataFrame({"id": a_gp.index, "A_NO_lnAp_GlobalPower": a_gp.to_numpy(),
                  "A_NO_lnAp_fazaxF81": a_fx.to_numpy()}).to_csv(PLIK_A_NO_WAR, index=False, float_format="%.5g")

    gl = tab["proba_glowna"]
    ids_gl = tab.loc[gl, "id"]

    def kor(a, b):
        m = a.notna() & b.notna()
        return f"{np.corrcoef(a[m], b[m])[0, 1]:.4f} (n = {int(m.sum())})"

    warianty = []
    t = tab.copy(); t["A_NO"] = t["id"].map(a_gp)
    warianty.append(("R1 (D002) A_NO z GlobalPower zamiast MeasuredPower", "R1 D002 GlobalPower", proby(t, "energia_newell")))
    t = tab.copy(); t["A_NO"] = t["A_NO_splAp"]
    warianty.append(("R2 (D014) A_NO z wariantu ze spline'em Ap", "R2 D014 spline Ap", proby(t, "energia_newell")))
    warianty.append(("R3 (D013) energia = całka Ap zamiast całki Newella", "R3 D013 całka Ap", proby(tab, "energia_ap")))
    t = tab.copy(); t["A_NO"] = t["id"].map(a_fx)
    warianty.append(("R4 (D010) A_NO z modelu z interakcją faza × F10.7_81", "R4 D010 faza × F10.7_81", proby(t, "energia_newell")))

    r0 = analiza(tab)
    L = ["TEST POTWIERDZAJĄCY (D025) — TESTY ODPORNOŚCI zapisane wcześniej (D002, D014, D013, D010; §5.5 w wyniku głównym)",
         "Liczone PO werdykcie. WERDYKT TESTU POTWIERDZAJĄCEGO POZOSTAJE: " + r0["WERDYKT"]
         + " (results/potwierdzajacy_modele_wynik.txt).",
         "Każdy wariant zmienia jeden element analizy głównej. Wiersz „a) WERDYKT” w wariancie to reguła D025 pkt 7",
         "zastosowana do wariantu — WYŁĄCZNIE informacyjnie, nie zastępuje werdyktu.",
         "Wybór interpretacyjny (D010 nie podaje wariantu Ap): interakcja faza × F10.7_81 liczona w wariancie ln(Ap+1)",
         "(analiza główna, D014). R3: próba wyznaczana z warunkiem na całkę Ap zamiast Newella, więc liczność może się różnić.",
         f"Kontrole: flagi prób odtworzone dla analizy głównej; A_NO z MeasuredPower tym samym kodem = "
         f"{PLIK_A_NO} (maks. |różnica| {roz_mp:.1e}, te same braki).",
         f"Korelacja z A_NO analizy głównej (lnAp, MeasuredPower), próba główna: GlobalPower {kor(a_gp[ids_gl], a_mp[ids_gl])}; "
         f"splAp {kor(tab.loc[gl, 'A_NO_splAp'], tab.loc[gl, 'A_NO'])}; faza × F10.7_81 {kor(a_fx[ids_gl], a_mp[ids_gl])}.",
         f"Korelacja energii (próba główna): Newell a całka Ap: {kor(tab.loc[gl, 'energia_newell'], tab.loc[gl, 'energia_ap'])}.",
         ""]
    L += ["=== ANALIZA GŁÓWNA (dla porównania) ==="] + ["  " + x for x in raport(r0)] + [""]
    wyniki = [("analiza główna", r0)]
    for nazwa, krotka, t in warianty:
        r = analiza(t)
        wyniki.append((krotka, r))
        roznica = set(t.loc[t["proba_glowna"], "id"]) ^ set(ids_gl)
        L += [f"=== {nazwa} ===",
              f"  próba główna n = {r['n_glowna']} (różnica względem analizy głównej: "
              f"{', '.join(map(str, sorted(roznica))) if roznica else 'brak'})"]
        L += ["  " + x for x in raport(r)] + [""]

    L += ["=== PODSUMOWANIE (model B, próba główna, tło −3…−1) ===",
          "  wariant                        |   n |  b A_NO | 90% CI             | 95% CI             | "
          "LOSO-RMSE A / B   | p FL   | b cykle 06–19 / 20–24 | p §5.5 | kategoria D025 pkt 7 (inform.)"]
    L += [wiersz(n, r) for n, r in wyniki]
    L += ["", f"Werdykt testu potwierdzającego bez zmian: {r0['WERDYKT']}."]
    PLIK_WYNIK.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
