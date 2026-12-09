"""
pilotaz_odpornosc.py — testy odporności pilotażu zapisane PRZED analizą (liczone PO decyzji GO, D020).

Tylko warianty z rejestru, każdy zmienia JEDEN element względem analizy głównej (CHAMP, A_NO lnAp z MeasuredPower,
energia Newella); reszta metody bez zmian (src/pilotaz_modele.analiza):
  R1  D002       — A_NO z GlobalPower zamiast MeasuredPower: model D009 (etap 3d), wariant ln(Ap+1), poza próbą
                   „bez roku”, kod src/etap3d_anomalia.py z podmienioną kolumną mocy;
  R2  D014       — A_NO z wariantu ze spline'em Ap (kolumna A_NO_splAp, results/anomalia_no_v4_2002_2005.csv);
  R3  D013, D023 — energia = całka Ap w [t₀, t₀+72 h) (ta sama reguła ≥ 66 z 72 h); próba bez warunku Newella,
                   więc wchodzą burze 63 i 64 (Halloween 2003);
  R4  D011/D016  — GRACE-A zamiast CHAMP (results/pilotaz_tabela_graceA.csv, `pilotaz_dane.py --sat graceA`),
                   bez filtra wartości |ln(ρ/ρ_MSIS)| > 2 (to osobny test D016, tu nie liczony).
Próby każdego wariantu wyznaczane tymi samymi warunkami co w pilotaz_dane.py (sprawdzane: dla analizy głównej
odtwarzają kolumny proba_*). Wyniki nie zmieniają metody ani decyzji GO.

Użycie:  python src/pilotaz_odpornosc.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import etap3c_anomalia as e3c  # noqa: E402
import etap3d_anomalia as e3d  # noqa: E402
from pilotaz_modele import OKNA, analiza, opis  # noqa: E402

PLIK_TAB = Path("results/pilotaz_tabela.csv")
PLIK_TAB_GRACE = Path("results/pilotaz_tabela_graceA.csv")
PLIK_A_NO = Path("results/anomalia_no_v4_2002_2005.csv")
PLIK_A_NO_GP = Path("results/anomalia_no_v4_globalpower_2002_2005.csv")
PLIK_WYNIK = Path("results/pilotaz_odpornosc.txt")
STALE = ["F107_81", "F107_t0", "sin_rok", "cos_rok", "sin_lt", "cos_lt", "h_sr_km", "burza_po_burzy", "A_NO"]


def a_no_lnap(moc: str) -> pd.Series:
    """A_NO (wariant lnAp, D009) dla burz pilotażu z podaną kolumną mocy SABER."""
    e3c.MOC = e3d.MOC = moc
    df = e3c.dane_dzienne()
    kat = pd.read_csv(e3d.PLIK_KATALOG_PILOT, parse_dates=["t0"])
    dni = pd.DatetimeIndex(kat["t0"].dt.normalize())
    mod = e3d.modele_bez_roku(df, "lnAp", sorted(set(df.index.year)))
    return pd.Series([e3d.a_no(mod[d.year][0], d) for d in dni], index=kat["id"])


def proby(tab: pd.DataFrame, energia: str) -> pd.DataFrame:
    """Flagi prób jak w pilotaz_dane.py, z wybraną kolumną energii i bieżącą kolumną A_NO."""
    t = tab.copy()
    wsp = (t["A_NO"].notna() & t["pokrycie_glowne"] & t[energia].notna() & t["F107_81"].notna()
           & t["F107_t0"].notna() & (t["n_orbit_burza"] > 0))
    for k in OKNA:
        m = wsp & (t[f"n_orbit_tlo_{k}"] > 0) & t[STALE + [f"y_{k}", f"anom_tlo_{k}"]].notna().all(axis=1)
        if k == "m5":
            m &= t["pokrycie_m5"]
        t[f"proba_{k}"] = m
    t["proba_glowna"] = t["proba_m3"]
    t["proba_wspolna"] = t["proba_m3"] & t["proba_m2"] & t["proba_m5"]
    t["energia_newell"] = t[energia]          # analiza() czyta energię z tej kolumny
    return t


def main():
    tab = pd.read_csv(PLIK_TAB, parse_dates=["t0"])
    v4 = pd.read_csv(PLIK_A_NO).set_index("id")

    # kontrola: wyznaczanie prób odtwarza próby analizy głównej
    kontrola = proby(tab, "energia_newell")
    for c in ["proba_m3", "proba_m2", "proba_m5", "proba_wspolna"]:
        assert (kontrola[c] == tab[c]).all(), c

    # R1: A_NO z GlobalPower; kontrola, że ten sam kod z MeasuredPower odtwarza A_NO_lnAp z etapu 3d
    a_mp = a_no_lnap("MeasuredPower")
    roz_mp = np.nanmax(np.abs(a_mp.to_numpy() - v4.loc[a_mp.index, "A_NO_lnAp"].to_numpy()))
    zg_brak = (a_mp.isna() == v4.loc[a_mp.index, "A_NO_lnAp"].isna()).all()
    assert roz_mp < 1e-4 and zg_brak, roz_mp
    a_gp = a_no_lnap("GlobalPower")
    pd.DataFrame({"id": a_gp.index, "A_NO_lnAp_GlobalPower": a_gp.to_numpy()}).to_csv(
        PLIK_A_NO_GP, index=False, float_format="%.5g")

    warianty = []
    t = tab.copy()
    t["A_NO"] = t["id"].map(a_gp)
    warianty.append(("R1 (D002) A_NO z GlobalPower zamiast MeasuredPower", proby(t, "energia_newell")))
    t = tab.copy()
    t["A_NO"] = t["id"].map(v4["A_NO_splAp"])
    warianty.append(("R2 (D014) A_NO z wariantu ze spline'em Ap", proby(t, "energia_newell")))
    warianty.append(("R3 (D013, D023) energia = całka Ap; burze 63 i 64 w próbie", proby(tab, "energia_ap")))
    grace = pd.read_csv(PLIK_TAB_GRACE, parse_dates=["t0"])
    warianty.append(("R4 (D011/D016) GRACE-A zamiast CHAMP", proby(grace, "energia_newell")))

    L = ["PILOTAŻ — TESTY ODPORNOŚCI (zapisane przed analizą: D002, D011/D016, D013, D014, D023)",
         "Liczone PO decyzji GO; nie zmieniają metody ani decyzji. Każdy wariant zmienia jeden element analizy głównej.",
         "Wiersz „decyzja” to ta sama reguła §6 + D015 zastosowana do wariantu — wyłącznie informacyjnie.",
         f"Kontrole: flagi prób odtworzone dla analizy głównej; A_NO z MeasuredPower tym samym kodem co R1 "
         f"= etap 3d (maks. |różnica| {roz_mp:.1e}); corr(A_NO GlobalPower, MeasuredPower) wśród burz z obiema: "
         f"{a_gp.corr(a_mp):.4f} (n = {int((a_gp.notna() & a_mp.notna()).sum())}).", ""]
    L += opis(analiza(tab), "=== ANALIZA GŁÓWNA (dla porównania; results/pilotaz_modele_wynik.txt) ===") + [""]
    for nazwa, t in warianty:
        L += opis(analiza(t), f"=== {nazwa} ===")
        if "63 i 64" in nazwa:
            L.append("  burze 63 i 64 w próbie głównej / wspólnej: "
                     + ", ".join(f"{i}: {bool(t.loc[t['id'] == i, 'proba_glowna'].iloc[0])}/"
                                 f"{bool(t.loc[t['id'] == i, 'proba_wspolna'].iloc[0])}" for i in (63, 64)))
        L.append("")
    PLIK_WYNIK.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
