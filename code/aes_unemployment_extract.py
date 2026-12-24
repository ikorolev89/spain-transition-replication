"""Rebuild calculated country changes from two OECD publications.

From the project root with pypdf 6.21.4, run
python3 code/aes_unemployment_extract.py lfs-1999-en-fr.pdf eco_outlook-v1994-2-en.pdf

Sources accessed 2026-12-16. Original tables © OECD. Only our transformations
of the source ratios are saved. https://www.oecd.org/en/about/terms-conditions.html

OECD (2000), Labour Force Statistics 1999, https://doi.org/10.1787/lfs-1999-en-fr
https://www.oecd.org/content/dam/oecd/en/publications/reports/2000/02/labour-force-statistics-1999_g1ghge44/lfs-1999-en-fr.pdf
Part I, printed pp. 2, 4, 10, 12, 14, 18 and 24. See also pp. vii–x, xv, 81,
145, 148, 193 and 241. The Secretariat adjusted the Spanish Part I figures
before 1976 to the new minimum labor force age of 16. Territorial coverage,
census bases and national definitions can still vary across series or years.
For example, Italy uses resident labor force figures and age counts based on
the population present. Japan includes Self-Defence Forces in civilian employment.

OECD (1994), OECD Economic Outlook, Vol. 1994 Issue 2, Annex Table 21, p. A24.
https://doi.org/10.1787/eco_outlook-v1994-2-en
https://www.oecd.org/content/dam/oecd/en/publications/reports/1994/12/oecd-economic-outlook-volume-1994-issue-2_g1g2e310/eco_outlook-v1994-2-en.pdf#page=168
"""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import re

from pypdf import PdfReader


COUNTRIES = {"ESP": "Spain", "FRA": "France", "ITA": "Italy", "JPN": "Japan"}
YEARS = range(1975, 1986)


def checked_pdf(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected PDF checksum for {path}. Check edition and page layout.")
    return PdfReader(path)


def counts(pdf, page):
    # Physical PDF pages. The upper panel lists counts in thousands, 1975–86.
    # Do not use the printed unemployment percentages (civilian denominator).
    text = pdf.pages[page - 1].extract_text()
    assert " ".join(map(str, range(1975, 1987))) in text
    out = {}
    for code, name in COUNTRIES.items():
        line = next(s for s in text.splitlines() if s.startswith(name + " "))
        raw = " ".join(line.split()[1:])
        pattern = r"\d \d{3}|\d{3}" if page == 40 else r"\d{2,3} \d{3}"
        groups = re.findall(pattern, raw)
        # Reject shifted columns or break markers in the selected rows.
        assert len(groups) == 12 and " ".join(groups) == raw, (page, code)
        out[code] = [int(s.replace(" ", "")) for s in groups[:len(YEARS)]]
    return out


def standardised_rates(pdf):
    # Annual averages, percent of total labor force including armed forces.
    text = pdf.pages[167].extract_text()
    assert "Annex Table 21." in text and " ".join(map(str, range(1974, 1994))) in text
    out = {}
    for code, name in COUNTRIES.items():
        row = next(s for s in text.splitlines() if s.startswith(name)).split()[1:]
        if code == "FRA":
            assert row[9] == "I"  # printed break after 1982
            del row[9]
        out[code] = [float(s) / 100 for s in row[1:12]]  # skip 1974
        assert len(out[code]) == len(YEARS) and all(0 < u < 1 for u in out[code])
    return out


def extract(lfs, outlook):
    p, w, lf, e, clf, ce, u = [counts(lfs, n) for n in (18, 20, 26, 28, 30, 34, 40)]
    rates = standardised_rates(outlook)
    # In 1984, the French labor force and employment rows imply different
    # armed forces counts. A separate discrepancy arises between civilian LF
    # less civilian E and Part I unemployment. Part II (p. 148) agrees with
    # the civilian difference that year. Do not splice the country tables in.
    j = YEARS.index(1984)
    armed_lf = lf["FRA"][j] - clf["FRA"][j]
    armed_e = e["FRA"][j] - ce["FRA"][j]
    assert armed_lf - armed_e == 222 and clf["FRA"][j] - ce["FRA"][j] - u["FRA"][j] == 34
    for c in COUNTRIES:
        for i, year in enumerate(YEARS):
            # W is the population aged 15–64. Neither E nor LF is age restricted
            # to that group. The civilian series exclude armed forces in principle.
            # Part I totals are not perfectly reconciled, especially for France.
            # Keep E/LF as published counts divided directly, separate from 1-U/LF.
            ratios = {
                "lfs_e_p": e[c][i] / p[c][i],
                "lfs_e_w": e[c][i] / w[c][i],
                "lfs_e_lf": e[c][i] / lf[c][i],
                "lfs_lf_w": lf[c][i] / w[c][i],
                "lfs_w_p": w[c][i] / p[c][i],
                "lfs_civil_e_w": ce[c][i] / w[c][i],
                "lfs_civil_e_lf": ce[c][i] / clf[c][i],
                "lfs_civil_lf_w": clf[c][i] / w[c][i],
                "lfs_one_minus_u_over_lf": 1 - u[c][i] / lf[c][i],
                "outlook_one_minus_rate": 1 - rates[c][i],
            }
            if year == 1975:
                base = ratios
            changes = {k: format(100 * math.log(x / base[k]), ".15g") for k, x in ratios.items()}
            yield {"countrycode": c, "year": year, **changes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lfs", type=Path)
    parser.add_argument("outlook", type=Path)
    parser.add_argument("--output", type=Path, default=Path("data/aes_unemployment_changes.csv"))
    args = parser.parse_args()
    lfs = checked_pdf(args.lfs, "cbe3064bdbd592ce900af19a1a8021289f111684b70c50528ae5e92474a46389")
    outlook = checked_pdf(args.outlook, "49da804067a6bc44e427c19dc3b79d62c251dd1da82f589f6617c5206593624d")
    rows = list(extract(lfs, outlook))
    with args.output.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
