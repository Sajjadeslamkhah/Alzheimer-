"""Reproduce the literature search (PubMed + Europe PMC) and build the screening set.

Usage:
    python scripts/run_search.py --outdir data/search --maxdate 2026/12/13

The original search was run on 2026-12-13. Re-running it later will return
more records; keep the original exports for the thesis and report any update
search separately.
"""
import argparse
import csv
import time
import xml.etree.ElementTree as ET
from pathlib import Path

import requests

PUBMED_QUERY = (
    '("Presenilin-1"[MeSH] OR "Presenilin-2"[MeSH] OR PSEN1[tiab] OR PSEN2[tiab] '
    'OR "presenilin 1"[tiab] OR "presenilin 2"[tiab] OR "presenilin-1"[tiab] OR "presenilin-2"[tiab]) '
    'AND ("Alzheimer Disease"[MeSH] OR alzheimer*[tiab] OR dementia[tiab]) '
    'AND (mutation*[tiab] OR variant*[tiab] OR "Mutation"[MeSH]) '
    'AND (case*[tiab] OR famil*[tiab] OR pedigree*[tiab] OR kindred*[tiab] OR proband*[tiab] '
    'OR phenotyp*[tiab] OR "age at onset"[tiab] OR "age of onset"[tiab]) '
    'AND humans[MeSH]'
)

EPMC_QUERY = (
    '(TITLE_ABS:(PSEN1 OR PSEN2 OR "presenilin 1" OR "presenilin 2" OR "presenilin-1" OR "presenilin-2")) '
    'AND (TITLE_ABS:(alzheimer* OR dementia)) '
    'AND (TITLE_ABS:(mutation* OR variant*)) '
    'AND (TITLE_ABS:(case* OR famil* OR pedigree* OR kindred* OR proband* OR phenotyp* '
    'OR "age at onset" OR "age of onset")) '
    'AND (PUB_YEAR:[1995 TO {year}])'
)

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
NON_PEER_REVIEWED = {"PPR", "ETH", "PAT"}  # preprints, theses, patents
FIELDS = ["pmid", "first_author", "year", "journal", "title", "abstract", "doi", "pub_types", "language"]


def search_pubmed(mindate, maxdate):
    r = requests.get(EUTILS + "esearch.fcgi", params=dict(
        db="pubmed", term=PUBMED_QUERY, mindate=mindate, maxdate=maxdate,
        datetype="pdat", retmax=10000, retmode="json"), timeout=60)
    r.raise_for_status()
    ids = r.json()["esearchresult"]["idlist"]
    rows = []
    for i in range(0, len(ids), 200):
        x = requests.post(EUTILS + "efetch.fcgi", data=dict(
            db="pubmed", id=",".join(ids[i:i + 200]), retmode="xml"), timeout=120)
        x.raise_for_status()
        for art in ET.fromstring(x.text).findall(".//PubmedArticle"):
            t = art.find(".//ArticleTitle")
            authors = art.findall(".//AuthorList/Author")
            first = ""
            if authors:
                first = authors[0].findtext("LastName") or authors[0].findtext("CollectiveName") or ""
            rows.append(dict(
                pmid=art.findtext(".//MedlineCitation/PMID"),
                first_author=first,
                year=art.findtext(".//JournalIssue/PubDate/Year")
                or (art.findtext(".//JournalIssue/PubDate/MedlineDate") or "")[:4],
                journal=art.findtext(".//Journal/ISOAbbreviation") or "",
                title="".join(t.itertext()) if t is not None else "",
                abstract=" ".join("".join(a.itertext()) for a in art.findall(".//Abstract/AbstractText")),
                # the article's own IDs only (PubmedData/ArticleIdList), never those in ReferenceList
                doi=next((a.text for a in art.findall("./PubmedData/ArticleIdList/ArticleId")
                          if a.get("IdType") == "doi"), "") or "",
                pub_types="; ".join(p.text for p in art.findall(".//PublicationTypeList/PublicationType")),
                language="; ".join(l.text for l in art.findall(".//Language")),
            ))
        time.sleep(0.4)
    return rows


def search_epmc(year):
    q = EPMC_QUERY.format(year=year)
    cursor, rows = "*", []
    while True:
        resp = requests.get(EPMC, params=dict(query=q, format="json", pageSize=500,
                                              cursorMark=cursor, resultType="core"), timeout=120)
        if resp.status_code != 200 or not resp.text.strip().startswith("{"):
            time.sleep(3)  # transient server error: retry the same page
            continue
        data = resp.json()
        res = data["resultList"]["result"]
        rows += res
        nxt = data.get("nextCursorMark")
        if not res or nxt == cursor:
            break
        cursor = nxt
        time.sleep(0.3)
    return [dict(
        source=x.get("source"), id=x.get("id"), pmid=x.get("pmid", ""),
        doi=(x.get("doi") or "").lower(),
        first_author=(x.get("authorString") or "").split(",")[0],
        year=x.get("pubYear", ""),
        journal=(x.get("journalInfo") or {}).get("journal", {}).get("isoabbreviation", ""),
        title=x.get("title", ""), abstract=x.get("abstractText", ""),
        pub_types="; ".join((x.get("pubTypeList") or {}).get("pubType", [])),
        language=x.get("language", ""),
    ) for x in rows]


def write_csv(path, rows, fields):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def write_ris(path, rows):
    """RIS file for import into Rayyan (record_id is kept in the ID field)."""
    with open(path, "w", encoding="utf-8") as fh:
        for s in rows:
            fh.write("TY  - JOUR\n")
            fh.write(f"ID  - {s['record_id']}\n")
            for tag, key in (("TI", "title"), ("AU", "first_author"), ("PY", "year"),
                             ("JO", "journal"), ("DO", "doi"), ("AN", "pmid")):
                if s.get(key):
                    fh.write(f"{tag}  - {s[key]}\n")
            if s.get("abstract"):
                fh.write("AB  - " + " ".join(s["abstract"].split()) + "\n")
            fh.write("ER  - \n\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="data/search")
    ap.add_argument("--mindate", default="1995/01/01")
    ap.add_argument("--maxdate", default="2026/12/13")
    a = ap.parse_args()
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    tag = a.maxdate.replace("/", "-")

    pm = search_pubmed(a.mindate, a.maxdate)
    ep = search_epmc(a.maxdate[:4])
    write_csv(out / f"pubmed_records_{tag}.csv", pm, FIELDS)
    write_csv(out / f"europepmc_records_{tag}.csv", ep, ["source", "id"] + FIELDS)

    pm_ids = {r["pmid"] for r in pm}
    pm_dois = {r["doi"].lower() for r in pm if r["doi"]}
    seen, ep_only = set(), []
    for r in ep:
        if (r["pmid"] and r["pmid"] in pm_ids) or (r["doi"] and r["doi"] in pm_dois):
            continue
        key = r["pmid"] or r["doi"] or r["id"]
        if key in seen:
            continue
        seen.add(key)
        ep_only.append(r)

    excluded = [r for r in ep_only if r["source"] in NON_PEER_REVIEWED]
    screen = [dict(record_id="PM" + r["pmid"], database="PubMed", source_type="MED", **r) for r in pm]
    screen += [dict(record_id=f'EP{r["source"]}{r["id"]}', database="Europe PMC",
                    source_type=r["source"], **{k: r[k] for k in FIELDS})
               for r in ep_only if r["source"] not in NON_PEER_REVIEWED]

    decision_cols = ["reviewer1_decision", "reviewer1_reason", "reviewer2_decision",
                     "reviewer2_reason", "final_decision", "notes"]
    for row in screen:
        row.update({c: "" for c in decision_cols})
    write_csv(out / "screening_set.csv", screen, ["record_id", "database", "source_type"] + FIELDS + decision_cols)
    write_csv(out / "excluded_non_peer_reviewed.csv", excluded,
              ["source", "id", "pmid", "doi", "first_author", "year", "journal", "title"])
    write_ris(out / "screening_set.ris", screen)

    print(f"PubMed records:                {len(pm)}")
    print(f"Europe PMC records:            {len(ep)}")
    print(f"Duplicates removed:            {len(ep) - len(ep_only)}")
    print(f"Unique records:                {len(pm) + len(ep_only)}")
    print(f"Excluded (preprint/thesis/patent): {len(excluded)}")
    print(f"Records for title/abstract screening: {len(screen)}")


if __name__ == "__main__":
    main()
