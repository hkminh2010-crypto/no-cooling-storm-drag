"""
halloween_2003.py — studium przypadku burz 63 i 64 (Halloween 2003), D023. Opis, bez testów statystycznych.

Burze 63 (t₀ 2003-10-27 04 UTC) i 64 (t₀ 2003-10-29 07 UTC) są poza analizą główną pilotażu (brak całki Newella:
< 66 z 72 h OMNI z V, By, Bz; D020), weszły do wariantu odporności z całką Ap (results/pilotaz_odpornosc.txt, R3).
Tu tylko przebieg w czasie:
  1) Dst godzinowe (OMNI2, OMNIWeb) — z zaznaczonymi t₀ burz z katalogu pilotażu (D004);
  2) dzienna moc chłodzenia NO (SABER v2.0, D017: MeasuredPower — analiza główna, GlobalPower — D002);
  3) gęstość CHAMP (Sutton v2.3, D011): średnie orbitalne ρ na wysokości satelity i ρ400 (orbity wg D019/I1–I3,
     wiersze po usunięciu duplikatów, czas GPS → UTC), oraz ρ/ρ_MSIS (r, D022).
Liczby w raporcie pochodzą z tabel pilotażu (results/pilotaz_tabela.csv, anomalia_no_v4_2002_2005.csv) albo są
prostymi wartościami (min., maks., średnie) z danych powyżej.

Dane: data/raw/omniweb/omni2_hour_2003.html, data/raw/SABER_NO_POWER_20261201.txt,
      data/raw/sutton_v2.3/ascii/champ/2003 (archiwum Density_champ_3deg_2003_v2.3.ascii.tar.gz; data/README.md).
Użycie:  python src/halloween_2003.py  →  results/halloween_2003.png, results/halloween_2003.txt
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from gestosc_sutton import KOLUMNY, wczytaj  # noqa: E402
from omni import wczytaj_omni  # noqa: E402
from pilotaz_dane import orbity  # noqa: E402
from saber import wczytaj_moc_no  # noqa: E402

START, KONIEC = pd.Timestamp("2003-10-18"), pd.Timestamp("2003-11-08")
BURZE = (63, 64)
PLIK_KAT = Path("results/katalog_burz_2002_2005_laczenie24h.csv")
PLIK_TAB = Path("results/pilotaz_tabela.csv")
PLIK_A_NO = Path("results/anomalia_no_v4_2002_2005.csv")
PLIK_WYKRES = Path("results/halloween_2003.png")
PLIK_RAPORT = Path("results/halloween_2003.txt")

NIEB, POM, SZARY, CIEMNY = "#2a6fbb", "#d9731a", "#8a8a8a", "#333333"


def main():
    omni = wczytaj_omni(range(2003, 2004)).loc[START:KONIEC]
    moc = wczytaj_moc_no()[["MeasuredPower", "GlobalPower"]].loc[START:KONIEC]
    rho = wczytaj("champ", range(2003, 2004))
    rho = rho.drop_duplicates(KOLUMNY).sort_values("t_utc")
    rho = rho[(rho["t_utc"] >= START - pd.Timedelta(days=1)) & (rho["t_utc"] < KONIEC + pd.Timedelta(days=1))]
    rho = rho.assign(r=rho["rho"] / rho["rho_msis"]).reset_index(drop=True)
    orb = orbity(rho)
    g = rho.assign(orbita=np.cumsum(np.r_[False, (rho["lat"].to_numpy()[:-1] < 0) & (rho["lat"].to_numpy()[1:] >= 0)]))
    orb["rho"] = g.groupby("orbita")["rho"].mean()
    orb = orb[orb["wazna"] & (orb["srodek"] >= START) & (orb["srodek"] < KONIEC)]

    kat = pd.read_csv(PLIK_KAT, parse_dates=["t0", "koniec", "czas_dst_min"])
    kat = kat[(kat["t0"] >= START) & (kat["t0"] < KONIEC)]
    tab = pd.read_csv(PLIK_TAB, parse_dates=["t0"]).set_index("id")
    ano = pd.read_csv(PLIK_A_NO).set_index("id")

    # ------------------------------------------------------------------ wykres
    fig, ax = plt.subplots(3, 1, figsize=(10, 9), sharex=True, constrained_layout=True)
    a1, a2, a3 = ax
    a1.plot(omni.index, omni["Dst"], color=CIEMNY, linewidth=1.1)
    a1.axhline(-50, color=SZARY, linewidth=0.8, linestyle="--")
    a1.text(KONIEC - pd.Timedelta(hours=6), -55, "próg burzy −50 nT", color=SZARY, fontsize=8, va="top", ha="right")
    a1.set_ylabel("Dst [nT]")
    a1.set_title("Dst (OMNI2, godzinowe)", loc="left", fontsize=11)

    a2.plot(moc.index + pd.Timedelta(hours=12), moc["MeasuredPower"] / 1e11, color=NIEB, marker="o", markersize=4,
            linewidth=1.4, label="MeasuredPower (analiza główna)")
    a2.plot(moc.index + pd.Timedelta(hours=12), moc["GlobalPower"] / 1e11, color=POM, marker="o", markersize=3,
            linewidth=1.0, label="GlobalPower (D002, odporność)")
    a2.set_ylabel("moc NO [10¹¹ W]")
    a2.set_title("Dzienna moc chłodzenia NO (SABER v2.0; punkt w środku doby)", loc="left", fontsize=11)
    a2.legend(frameon=False, fontsize=9, loc="upper left")

    a3.plot(orb["srodek"], orb["rho"] * 1e12, color=NIEB, linewidth=1.2, label="ρ na wysokości satelity")
    a3.plot(orb["srodek"], orb["rho400"] * 1e12, color=POM, linewidth=1.0,
             label="ρ400 (sprowadzona do 400 km; CHAMP leci ok. 400 km, więc krzywe prawie się pokrywają)")
    a3.set_ylabel("ρ [10⁻¹² kg/m³]")
    a3.set_title("Gęstość CHAMP (Sutton v2.3), średnie orbitalne, orbity ważne (D019)", loc="left", fontsize=11)
    a3.legend(frameon=False, fontsize=9, loc="upper left")

    for a in ax:
        for _, b in kat.iterrows():
            gl = b["id"] in BURZE
            a.axvline(b["t0"], color=CIEMNY if gl else SZARY, linewidth=1.0 if gl else 0.7,
                      linestyle="-" if gl else ":")
            if gl:
                a.axvspan(b["t0"] - pd.Timedelta(hours=72), b["t0"], color=SZARY, alpha=0.08, linewidth=0)
        a.spines[["top", "right"]].set_visible(False)
        a.grid(alpha=0.25, linewidth=0.6)
    for _, b in kat.iterrows():
        a1.text(b["t0"] + pd.Timedelta(hours=3), a1.get_ylim()[0] * 0.97 if b["id"] in BURZE else -10,
                f"{b['id']}", fontsize=9, color=CIEMNY if b["id"] in BURZE else SZARY, va="bottom")
    a3.xaxis.set_major_locator(mdates.DayLocator(interval=2))
    a3.xaxis.set_major_formatter(mdates.DateFormatter("%d.%m"))
    a3.set_xlabel("data 2003 (UTC); linie ciągłe: t₀ burz 63 i 64, kropkowane: inne burze katalogu; "
                  "szare pole: okno tła −3…−1 dni")
    fig.suptitle("Studium przypadku: burze halloweenowe 2003 (D023) — opis, bez testów statystycznych",
                 fontsize=12, x=0.01, ha="left")
    fig.savefig(PLIK_WYKRES, dpi=150)

    # ------------------------------------------------------------------ raport liczbowy
    L = ["STUDIUM PRZYPADKU — BURZE HALLOWEENOWE 2003 (D023). Opis, bez testów statystycznych.",
         f"Okres wykresu: {START.date()} … {(KONIEC - pd.Timedelta(days=1)).date()} (UTC).",
         "Burze katalogu pilotażu (D004) w tym okresie:"]
    for _, b in kat.iterrows():
        L.append(f"  {b['id']:3d}  t₀ {b['t0']:%Y-%m-%d %H} UTC, koniec {b['koniec']:%Y-%m-%d %H}, "
                 f"Dst min {b['dst_min']:.0f} nT ({b['czas_dst_min']:%m-%d %H} UTC), "
                 f"burza po burzy (D005): {'tak' if b['po_poprz_od_konca'] else 'nie'}")
    L.append("")
    for i in BURZE:
        t = tab.loc[i]
        L += [f"Burza {i} (t₀ {t['t0']:%Y-%m-%d %H} UTC):",
              f"  A_NO (lnAp, D014) {ano.loc[i, 'A_NO_lnAp']:+.3f}; splAp {ano.loc[i, 'A_NO_splAp']:+.3f} "
              f"(odniesienie: SD A_NO 115 burz pilotażu {ano['A_NO_lnAp'].std():.3f})",
              f"  godziny OMNI z V, By, Bz w [t₀, t₀+72 h): {t['godz_newell']:.0f} z 72 (wymagane ≥ 66) → "
              f"brak całki Newella; godziny ap: {t['godz_ap']:.0f}, całka Ap {t['energia_ap']:.0f}",
              f"  y (tło −3…−1) = {t['y_m3']:.3f} → maks. orbita / tło = ×{np.exp(t['y_m3']):.2f}; "
              f"anom_tlo −3…−1 = {t['anom_tlo_m3']:+.3f}",
              f"  tło ρ400 (mediana orbit −3…−1) {t['tlo_m3'] * 1e12:.2f}·10⁻¹² kg/m³; "
              f"maks. średnia orbitalna ρ400 w [t₀, t₀+72 h) = tło·e^y = {t['tlo_m3'] * np.exp(t['y_m3']) * 1e12:.2f}·10⁻¹² kg/m³; "
              f"średnia wysokość {t['h_sr_km']:.1f} km",
              f"  F10.7(t₀) {t['F107_t0']:.1f}, F10.7_81 {t['F107_81']:.1f}"]
    ld = omni["Dst"].idxmin()
    L += ["",
          f"Dst: minimum {omni['Dst'].min():.0f} nT ({ld:%m-%d %H} UTC); drugie minimum po 2003-11-01: "
          f"{omni.loc['2003-11-01':'2003-11-07', 'Dst'].min():.0f} nT (burza 65 i kolejne).",
          f"Godziny OMNI z brakiem V w okresie wykresu: {int(omni['V'].isna().sum())} z {len(omni)}; "
          f"z brakiem Bz: {int(omni['Bz_GSM'].isna().sum())}.",
          "Moc NO (SABER, dzienna, 10¹¹ W):"]
    for d, w in moc.iterrows():
        if pd.Timestamp("2003-10-23") <= d <= pd.Timestamp("2003-11-04"):
            L.append(f"  {d:%Y-%m-%d}  MeasuredPower {w['MeasuredPower'] / 1e11:6.2f}   GlobalPower {w['GlobalPower'] / 1e11:6.2f}")
    m = moc["MeasuredPower"]
    przed = m.loc["2003-10-18":"2003-10-26"]
    L.append(f"  średnia MeasuredPower 18–26.10: {przed.mean() / 1e11:.2f}; maks. {m.max() / 1e11:.2f} ({m.idxmax():%Y-%m-%d}), "
             f"stosunek maks. / średnia 18–26.10 = ×{m.max() / przed.mean():.1f}")
    przed_r = orb.loc[(orb["srodek"] >= "2003-10-18") & (orb["srodek"] < "2003-10-27"), "rho400"]
    L += ["Gęstość CHAMP (średnie orbitalne, orbity ważne):",
          f"  orbit ważnych w okresie: {len(orb)}; średnia wysokość {orb['h_km'].mean():.0f} km",
          f"  ρ400: mediana 18–26.10 {przed_r.median() * 1e12:.2f}·10⁻¹²; maks. {orb['rho400'].max() * 1e12:.2f}·10⁻¹² "
          f"({orb.loc[orb['rho400'].idxmax(), 'srodek']:%m-%d %H:%M} UTC), ×{orb['rho400'].max() / przed_r.median():.1f}",
          f"  ρ/ρ_MSIS (średnia orbitalna): min. {orb['r'].min():.2f}, maks. {orb['r'].max():.2f} "
          f"({orb.loc[orb['r'].idxmax(), 'srodek']:%m-%d %H:%M} UTC)",
          "",
          "Uwaga interpretacyjna (opis, nie test): burza 64 zaczyna się 51 h po t₀ burzy 63. Okno burzy 63",
          "[t₀, t₀+72 h) obejmuje więc maksimum gęstości z burzy 64 (to samo maks. ρ400 w obu wierszach), a tło −3…−1",
          "burzy 64 obejmuje t₀ burzy 63. y i A_NO tych dwóch burz nie są od siebie niezależne i nie są porównywalne",
          "z burzami izolowanymi."]
    PLIK_RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    print(f"\nZapisano: {PLIK_WYKRES}, {PLIK_RAPORT}")


if __name__ == "__main__":
    main()
