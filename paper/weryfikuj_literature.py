"""
weryfikuj_literature.py — check every entry of paper/references.bib against its DOI.

For each entry:
  1. https://doi.org/<DOI> must resolve (HTTP redirect to the publisher / repository);
  2. metadata from DOI content negotiation (CSL JSON; works for Crossref and DataCite DOIs) must match the entry:
     title (normalised text, exact after removing case, punctuation, markup), year, family names of ALL authors
     listed in the entry in the same order ("others" allowed only at the end), and volume / pages when given.
Writes paper/weryfikacja_literatury.txt. Exit code 1 if any entry fails.

Usage (from the repository root):  python paper/weryfikuj_literature.py
"""

import datetime as dt
import json
import re
import sys
import time
import unicodedata
import urllib.error
import urllib.request
from pathlib import Path

BIB = Path("paper/references.bib")
RAPORT = Path("paper/weryfikacja_literatury.txt")
UA = {"User-Agent": "bibliography-check/1.0 (research reproducibility script)"}


def norm(s: str) -> str:
    s = unicodedata.normalize("NFKD", s)
    s = re.sub(r"\\[a-zA-Z]+|[{}$]", "", s)                     # LaTeX markup
    s = "".join(c for c in s if not unicodedata.combining(c))
    s = s.replace("ł", "l").replace("Ł", "L")
    s = re.sub(r"<[^>]+>", " ", s)                                 # HTML in metadata
    return re.sub(r"[^a-z0-9]+", "", s.lower())


def wpisy(tekst: str) -> list[dict]:
    out = []
    for m in re.finditer(r"@(\w+)\{([^,]+),(.*?)\n\}", tekst, re.S):
        pola = {k.lower(): v.strip() for k, v in re.findall(r"(\w+)\s*=\s*\{((?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*)\}",
                                                            m.group(3))}
        out.append({"typ": m.group(1), "klucz": m.group(2).strip(), **pola})
    return out


def pobierz(doi: str) -> tuple[int, str, dict]:
    url = "https://doi.org/" + doi
    for k in range(6):
        try:
            req = urllib.request.Request(url, headers={**UA, "Accept": "application/vnd.citationstyles.csl+json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.status, r.geturl(), json.load(r)
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 404, url, {}
            time.sleep(5 * (k + 1))
        except Exception:
            time.sleep(5 * (k + 1))
    return 0, url, {}


def rozwiazanie(doi: str) -> tuple[int, str]:
    """Plain resolution of the DOI (no content negotiation): status of the first response and its Location."""
    class Bez(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, *a, **k):
            return None
    op = urllib.request.build_opener(Bez)
    for k in range(4):
        try:
            op.open(urllib.request.Request("https://doi.org/" + doi, headers=UA, method="HEAD"), timeout=60)
            return 200, ""
        except urllib.error.HTTPError as e:
            if e.code in (301, 302, 303, 307, 308):
                return e.code, e.headers.get("Location", "")
            if e.code == 404:
                return 404, ""
            time.sleep(4 * (k + 1))
        except Exception:
            time.sleep(4 * (k + 1))
    return 0, ""


def rowne(b: str, c: str) -> bool:
    """Family names equal, allowing compound forms in metadata (e.g. 'Thomas Marshall', 'Russell III',
    'den IJssel' vs 'van den IJssel'): one normalised name contains the other."""
    b, c = norm(b), norm(c)
    return b == c or (min(len(b), len(c)) >= 4 and (b in c or c in b))


def nazwiska_bib(a: str) -> list[str]:
    out = []
    for os_ in re.split(r"\s+and\s+", a):
        os_ = os_.strip()
        if os_ == "others":
            out.append("others")
            continue
        out.append(os_.split(",")[0] if "," in os_ else os_.split()[-1])
    return out


def rok(meta: dict) -> int | None:
    for k in ("issued", "published-print", "published-online", "published"):
        dp = meta.get(k, {}).get("date-parts")
        if dp and dp[0] and dp[0][0]:
            return int(dp[0][0])
    return None


def sprawdz(w: dict) -> tuple[bool, list[str]]:
    L, ok = [f"[{w['klucz']}] doi:{w.get('doi', '—')}"], True
    if "doi" not in w:
        return False, L + ["  FAIL: no DOI"]
    kod, gdzie = rozwiazanie(w["doi"])
    L.append(f"  doi.org: HTTP {kod} -> {gdzie[:100]}")
    ok &= kod in (301, 302, 303, 307, 308)
    st, _, m = pobierz(w["doi"])
    if not m:
        return False, L + [f"  FAIL: no metadata (HTTP {st})"]
    tm = m.get("title", "")
    tm = tm[0] if isinstance(tm, list) else tm
    t_ok = norm(tm) == norm(w["title"])
    if not t_ok and len(norm(tm)) >= 10 and norm(w["title"]).startswith(norm(tm)):
        t_ok = True
        L.append("  note: metadata title is the beginning of the bib title (subtitle missing in metadata)")
    L.append(f"  title  {'OK  ' if t_ok else 'FAIL'} meta: {re.sub(r'<[^>]+>|\\s+', ' ', tm).strip()}")
    ok &= t_ok
    y = rok(m)
    y_ok = y == int(w["year"])
    L.append(f"  year   {'OK  ' if y_ok else 'FAIL'} meta: {y}, bib: {w['year']}")
    ok &= y_ok
    nm = [a.get("family") or a.get("literal", "") for a in m.get("author", [])]
    nb = nazwiska_bib(w["author"])
    porown = [b for b in nb if b != "others"]
    a_ok = (len(porown) <= len(nm) and all(rowne(b, c) for b, c in zip(porown, nm))
            and (nb[-1] == "others" or len(porown) == len(nm)))
    L.append(f"  authors {'OK  ' if a_ok else 'FAIL'} meta ({len(nm)}): {', '.join(nm[:12])}{' …' if len(nm) > 12 else ''}")
    ok &= a_ok
    for pole, klucz in (("volume", "volume"), ("pages", "page")):
        if pole in w and m.get(klucz):
            mv = str(m[klucz]).replace("–", "-")
            bv = w[pole].replace("--", "-")
            p_ok = norm(mv) == norm(bv) or (pole == "pages" and norm(bv).startswith(norm(mv)))
            L.append(f"  {pole:7s}{'OK  ' if p_ok else 'FAIL'} meta: {mv}, bib: {bv}")
            ok &= p_ok
    ct = m.get("container-title") or m.get("publisher") or ""
    L.append(f"  container (info): {ct if isinstance(ct, str) else (ct[0] if ct else '')}")
    return ok, L


def main() -> int:
    ws = wpisy(BIB.read_text(encoding="utf-8"))
    L = ["BIBLIOGRAPHY VERIFICATION (paper/weryfikuj_literature.py)",
         f"Run: {dt.datetime.now(dt.timezone.utc):%Y-%m-%d %H:%M} UTC; entries: {len(ws)}",
         "Check: DOI resolves at doi.org; title, year, all listed author family names (in order), volume and pages",
         "agree with the DOI metadata (CSL JSON by content negotiation). This verifies that each DOI exists and points",
         "to the cited work. It does NOT verify that the paper supports the sentence citing it: see the note at the end.", ""]
    n_ok = 0
    for w in ws:
        ok, l = sprawdz(w)
        n_ok += ok
        L += l + [f"  => {'PASS' if ok else 'FAIL'}", ""]
        time.sleep(1.0)
    L += [f"SUMMARY: {n_ok} / {len(ws)} PASS", "",
          "Content check (manual, by the assistant, from abstracts in Crossref metadata; full texts were NOT read):",
          "  Knipp2013, Knipp2017, Mlynczak2003, Mlynczak2010, Mlynczak2015, Lu2010, Zhang2026GRL, Zhang2026SW,",
          "  Pedersen2026, Oliveira2019 — the sentences citing them paraphrase their abstracts only.",
          "  Emmert2015, Newell2007, King2005, Picone2002, Sutton2011, SuttonZenodo, Siemes2023, March2021,",
          "  vandenIJssel2020, Russell1999, Matzka2021, Tapping2013 — cited as sources of data, models or indices.",
          "  FreedmanLane1983, Winkler2014, Lakens2017, Nosek2018 — cited for methods/terminology.",
          "  Harris2020, Virtanen2020, Hunter2007, Seabold2010, McKinney2010 — software.",
          "Not cited (could not be checked): McGranaghan et al. (2014, Space Weather, doi:10.1002/2014SW001045) is",
          "listed in notes/plan.md as showing that pre-storm NO acts as preconditioning; Crossref has no abstract and",
          "the claim was not verified, so the paper is not cited."]
    RAPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    return 0 if n_ok == len(ws) else 1


if __name__ == "__main__":
    sys.exit(main())
