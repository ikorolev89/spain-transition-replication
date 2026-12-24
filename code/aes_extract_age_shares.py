"""Extract the OECD sample from UN WPP 2024, table POP/F06-1, Estimates.

From the project root, run python3 code/aes_extract_age_shares.py WORKBOOK.xlsx.
Source: https://population.un.org/wpp/downloads (Standard, Population by Age).
"""
import argparse
import csv
from pathlib import Path
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def extract(workbook, countries):
    with ZipFile(workbook) as archive:
        book = ET.fromstring(archive.read("xl/workbook.xml"))
        sheet = next(s for s in book.findall(".//{*}sheet") if s.get("name") == "Estimates")
        rel_id = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
        rels = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        target = next(r.get("Target") for r in rels if r.get("Id") == rel_id)
        strings = ["".join(s.itertext()) for s in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        shares = {}
        with archive.open("xl/" + target) as sheet_xml:
            for _, row in ET.iterparse(sheet_xml, events=("end",)):
                if not row.tag.endswith("}row"):
                    continue
                values = {}
                for cell in row:
                    col = cell.get("r").rstrip("0123456789")
                    v = cell.find("{*}v")
                    if col in ("F", "K", "AV") and v is not None:
                        values[col] = strings[int(v.text)] if cell.get("t") == "s" else v.text
                if row.get("r") == "17":
                    assert values == {"F": "ISO3 Alpha-code", "K": "Year", "AV": "15-64"}
                code = values.get("F")
                if code in countries and 1955 <= int(values["K"]) <= 2000:
                    key = code, int(values["K"])
                    assert key not in shares
                    shares[key] = float(values["AV"]) / 100
                row.clear()
    assert set(shares) == {(c, y) for c in countries for y in range(1955, 2001)}
    assert all(0 < s < 1 for s in shares.values())
    return shares


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    args = parser.parse_args()
    # Use the fixed roster in Appendix A.1, even for countries with zero weight.
    countries = set("ESP AUS AUT BEL CAN CHE DEU DNK FIN FRA GBR IRL ISL ITA JPN "
                    "KOR LUX MEX NLD NOR NZL SWE TUR USA".split())
    shares = extract(args.workbook, countries)
    with open("data/wpp2024_working_age_share.csv", "w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["countrycode", "year", "share_15_64"])
        for (code, year), share in sorted(shares.items()):
            writer.writerow([code, year, format(share, ".15g")])
