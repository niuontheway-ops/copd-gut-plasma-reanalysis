"""Extract aggregate data from a published workbook and public metadata in memory."""
import argparse
import collections
import csv
import hashlib
import io
import json
import re
import urllib.request
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from zipfile import ZipFile

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC7999201.1/metabolites-11-00161-s001.zip"
MW = "https://www.metabolomicsworkbench.org/rest/study/study_id/{}/mwtab"
CANDIDATES = ["indolepropionate", "indoleacetate", "indolelactate", "p-cresol sulfate", "hippurate"]


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def fetch(url):
    with urllib.request.urlopen(url, timeout=120) as response:
        data = response.read(150_000_001)
    require(len(data) <= 150_000_000, "Response exceeded the size limit")
    return data


def save_csv(file, rows):
    with file.open("w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def cells(workbook, strings, number):
    sheet = ET.fromstring(workbook.read(f"xl/worksheets/sheet{number}.xml"))
    for row in sheet.iterfind(".//{*}row"):
        d = {}
        for cell in row.iterfind("{*}c"):
            val = cell.find("{*}v")
            if val is None:
                continue
            col = re.sub(r"\d+$", "", cell.attrib["r"])
            d[col] = strings[int(val.text)] if cell.get("t") == "s" else val.text
        yield int(row.attrib["r"]), d


def extract_published(folder):
    body = fetch(PMC)
    with ZipFile(io.BytesIO(body)) as z:
        names = [n for n in z.namelist() if n.endswith(".xlsx")]
        require(len(names) == 1, "Expected one supplementary workbook")
        book = z.read(names[0])
    records = []
    with ZipFile(io.BytesIO(book)) as x:
        strings = ["".join(t.text or "" for t in item.iterfind(".//{*}t"))
                   for item in ET.fromstring(x.read("xl/sharedStrings.xml")).iterfind(".//{*}si")]
        for number, cohort in [(2, "COPDGene"), (3, "SPIROMICS")]:
            found = []
            for row, d in cells(x, strings, number):
                if row == 1:
                    require(cohort in d["A"], "Unexpected cohort name")
                if row == 3:
                    require([d[k] for k in ("AU", "AV", "AW", "AX")] ==
                            ["COPD Beta", "COPD SE", "COPD P", "COPD FDR"], "Column labels differ")
                if d.get("A") in CANDIDATES:
                    found.append(d["A"])
                    records.append(dict(cohort=cohort, sheet=f"S{number}", row=row, metabolite=d["A"],
                                        beta=d["AU"], se=d["AV"], p=d["AW"], q_published=d["AX"]))
            require(sorted(found) == sorted(CANDIDATES), "Missing or ambiguous candidate annotation")
    save_csv(folder / "published_coefficients.csv", records)
    return [dict(resource="Supplementary archive", source=PMC, sha256=digest(body)),
            dict(resource=names[0], source=PMC, sha256=digest(book))]


def extract_metadata(folder, accession):
    url = MW.format(accession)
    body = fetch(url)
    data = json.loads(body)
    blocks = data if isinstance(data, list) else [data]
    entries = blocks[0]["SUBJECT_SAMPLE_FACTORS"]
    require(len(blocks) == 4, "Unexpected number of assay blocks")
    def keys(records):
        if accession == "ST001639":
            return {r["Sample ID"]: (r["Factors"]["COPD"], r["Additional sample data"]["Smoking Status"]) for r in records}
        return {r["Sample ID"]: (r["Factors"]["smokStatus"], r["Additional sample data"]["SMOKING_PACK_YEARS_V1"]) for r in records}
    aligned = [len(b["SUBJECT_SAMPLE_FACTORS"]) == len(entries) and
               keys(b["SUBJECT_SAMPLE_FACTORS"]) == keys(entries) for b in blocks]
    print(accession, "labels and smoking fields aligned to first assay by sample ID", aligned)
    require(len({r["Sample ID"] for r in entries}) == len(entries), "Repeated sample ID")
    # No metabolite matrix, identifier, or record is exported. Never link accessions.
    counts = collections.Counter()
    for r in entries:
        f, other = r["Factors"], r["Additional sample data"]
        if accession == "ST001639":
            counts[f["COPD"], other["Smoking Status"], "unavailable"] += 1
        else:
            recode = f["smokStatus"] == "Never Smoked" and other["SMOKING_PACK_YEARS_V1"] == "-"
            counts["no COPD field", f["smokStatus"], "zero for dash" if recode else "unchanged"] += 1
    rows = [dict(accession=accession, scope="complete public metadata", copd_label=label,
                 smoking_label=smoke, pack_year_action=action, n=n)
            for (label, smoke, action), n in sorted(counts.items())]
    save_csv(folder / (accession + "_metadata.csv"), rows)
    fields = {"Factors": sorted(entries[0]["Factors"]), "Additional sample data": sorted(entries[0]["Additional sample data"]),
              "agreement_with_first_block_for_audited_fields": aligned}
    (folder / (accession + "_fields.json")).write_text(
        json.dumps(fields, indent=2, sort_keys=True) + "\n", encoding="utf-8", newline="\n")
    return [dict(resource=accession + " mwTab response", source=url, sha256=digest(body))]


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path, help="New directory for aggregate outputs")
    out = ap.parse_args().directory
    out.mkdir(parents=True, exist_ok=False)
    with ThreadPoolExecutor(3) as ex:
        work = [ex.submit(extract_published, out)]
        work += [ex.submit(extract_metadata, out, a) for a in ("ST001639", "ST002088")]
        hashes = [r for w in work for r in w.result()]
    save_csv(out / "public_source_sha256.csv", hashes)
    print("Extracted published results and aggregate metadata from three public sources.")
