"""Descriptive ClinVar summary for PSEN1, PSEN2 and APOE (thesis section 2.3.4).

Steps
1. Query ClinVar through NCBI E-utilities (esearch + esummary) for PSEN1[gene],
   PSEN2[gene] and APOE[gene]; save the raw summaries with the query date.
2. Keep single-gene records (drops large deletions/duplications that span
   several genes) and group the germline classification into five classes.
3. For PSEN1/PSEN2, parse missense changes on the reference transcripts
   (NM_000021, NM_000447) and place each residue in UniProt topology
   (data/reference/psen_topology_uniprot.csv).
4. Test whether P/LP and VUS missense variants fall in membrane helices more
   often than expected from the share of residues in membrane helices
   (two-sided exact binomial test, Clopper-Pearson 95% CI).
5. Write tables to data/clinvar/ and two figures to figures/.

Usage:  python scripts/clinvar_summary.py [--raw path/to/clinvar_raw.json]
With --raw, the saved raw file is re-used instead of querying NCBI, so the
numbers of a given query date can be reproduced exactly.
"""
import argparse
import datetime
import json
import re
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import requests
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parents[1]
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
GENES = ["PSEN1", "PSEN2", "APOE"]
TRANSCRIPT = {"PSEN1": "NM_000021", "PSEN2": "NM_000447", "APOE": "NM_000041"}
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
       "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
       "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
CLASSES = ["P/LP", "Conflicting", "VUS", "B/LB", "Other/none"]


def get(url, params, tries=5):
    for i in range(tries):
        r = requests.get(url, params=params, timeout=120)
        if r.status_code == 200:
            return r
        time.sleep(1.5 * (i + 1))
    r.raise_for_status()


def fetch_raw():
    raw = {}
    for g in GENES:
        ids = get(EUTILS + "esearch.fcgi", dict(db="clinvar", term=f"{g}[gene]", retmax=10000,
                                                retmode="json")).json()["esearchresult"]["idlist"]
        recs = []
        for i in range(0, len(ids), 200):
            d = get(EUTILS + "esummary.fcgi", dict(db="clinvar", id=",".join(ids[i:i + 200]),
                                                   retmode="json")).json()["result"]
            recs += [d[u] for u in d["uids"]]
            time.sleep(0.4)
        raw[g] = recs
    return dict(query_date=datetime.date.today().isoformat(), records=raw)


def class_group(s):
    s = s or ""
    if s in ("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"):
        return "P/LP"
    if s == "Uncertain significance":
        return "VUS"
    if s in ("Benign", "Likely benign", "Benign/Likely benign"):
        return "B/LB"
    if s.startswith("Conflicting"):
        return "Conflicting"
    return "Other/none"


def tidy(raw):
    rows = []
    for g, recs in raw["records"].items():
        pat = re.compile(r"%s\.\d+\(%s\):c\.\S+ \(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)" % (TRANSCRIPT[g], g))
        for r in recs:
            genes = [x["symbol"] for x in r.get("genes", [])]
            m = pat.search(r.get("title", ""))
            rows.append(dict(gene=g, uid=r["uid"], accession=r["accession"], title=r.get("title", ""),
                             single_gene=(genes == [g]),
                             classification=r["germline_classification"]["description"],
                             review_status=r["germline_classification"]["review_status"],
                             ref_aa=AA3.get(m.group(1)) if m else None,
                             pos=int(m.group(2)) if m else None,
                             alt_aa=AA3.get(m.group(3)) if m else None))
    cv = pd.DataFrame(rows)
    cv["group"] = cv.classification.map(class_group)
    cv["missense"] = cv.ref_aa.notna() & cv.alt_aa.notna() & (cv.ref_aa != cv.alt_aa)
    return cv


def is_membrane(label):
    return label.startswith("TM") or label == "Helical"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", help="re-use a saved clinvar_raw.json instead of querying NCBI")
    args = ap.parse_args()
    out = ROOT / "data" / "clinvar"
    out.mkdir(parents=True, exist_ok=True)
    if args.raw:
        raw = json.loads(Path(args.raw).read_text())
    else:
        raw = fetch_raw()
        (out / f"clinvar_raw_{raw['query_date']}.json").write_text(json.dumps(raw))
    topo = pd.read_csv(ROOT / "data" / "reference" / "psen_topology_uniprot.csv")
    cv = tidy(raw)
    sg = cv[cv.single_gene]
    tab = sg.groupby(["gene", "group"]).size().unstack(fill_value=0).reindex(index=GENES, columns=CLASSES, fill_value=0)
    tab.to_csv(out / "clinvar_classification_counts.csv")
    print("query date", raw["query_date"])
    print(tab)

    ms = sg[sg.missense & sg.gene.isin(["PSEN1", "PSEN2"])].copy()
    ms["region_label"] = [topo[(topo.gene == g) & (topo.start <= p) & (topo.end >= p)].region_label.iloc[0]
                          for g, p in zip(ms.gene, ms.pos)]
    ms["membrane"] = ms.region_label.map(is_membrane)
    ms.to_csv(out / "clinvar_psen_missense_topology.csv", index=False)

    res = []
    for g in ["PSEN1", "PSEN2"]:
        t = topo[topo.gene == g]
        length = t.protein_length.iloc[0]
        mem = ((t.end - t.start + 1)[t.region_label.map(is_membrane)]).sum()
        for c in ["P/LP", "VUS"]:
            s = ms[(ms.gene == g) & (ms.group == c)]
            k, n = int(s.membrane.sum()), len(s)
            bt = binomtest(k, n, mem / length)
            ci = bt.proportion_ci(method="exact")
            res.append(dict(gene=g, cls=c, n=n, membrane=k, obs_frac=k / n, exp_frac=mem / length,
                            ci_low=ci.low, ci_high=ci.high, p=bt.pvalue))
    enr = pd.DataFrame(res)
    enr.to_csv(out / "clinvar_membrane_enrichment.csv", index=False)
    print(enr)

    figs = ROOT / "figures"
    figs.mkdir(exist_ok=True)
    colors = {"P/LP": "#7B1F3A", "Conflicting": "#C98A9C", "VUS": "#BDBDBD", "B/LB": "#2C6E9E", "Other/none": "#EDEDED"}
    pct = tab.div(tab.sum(axis=1), axis=0) * 100
    fig, ax = plt.subplots(figsize=(5.7, 2.1))
    y = np.arange(len(GENES))[::-1]
    for gi, g in enumerate(GENES):
        left = 0
        for c in CLASSES:
            ax.barh(y[gi], pct.loc[g, c], left=left, color=colors[c], edgecolor="white", height=0.62, label=c if gi == 0 else None)
            left += pct.loc[g, c]
        ax.text(101.5, y[gi], f"n = {tab.loc[g].sum()}", va="center", fontsize=7)
    ax.set_yticks(y)
    ax.set_yticklabels(GENES, style="italic")
    ax.set_xlim(0, 100)
    ax.set_xlabel("Share of ClinVar records (%)")
    ax.legend(ncol=3, loc="lower left", bbox_to_anchor=(0, 1.02), fontsize=7, frameon=False)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.savefig(figs / "clinvar_classification.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(5.7, 3.6))
    for ax, g in zip(axes, ["PSEN1", "PSEN2"]):
        t = topo[topo.gene == g]
        length = t.protein_length.iloc[0]
        for _, r in t[t.region_label.map(is_membrane)].iterrows():
            ax.axvspan(r.start - 0.5, r.end + 0.5, color="#2C6E9E", alpha=0.15, lw=0)
        ax.add_patch(plt.Rectangle((1, -0.45), length - 1, 0.9, fc="none", ec="#555555", lw=0.8))
        for c, sign, col in (("P/LP", 1, "#7B1F3A"), ("VUS", -1, "#9E9E9E")):
            s = ms[(ms.gene == g) & (ms.group == c)]
            for p, k in s.pos.value_counts().items():
                ax.plot([p] * k, [sign * (0.95 + 0.42 * j) for j in range(k)], "o", ms=2.6, color=col, mec="none")
        ax.set_xlim(-5, length + 8)
        ax.set_yticks([])
        ax.set_title(f"{g}: P/LP above, VUS below; shaded = membrane helices", loc="left", fontsize=8)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
    axes[-1].set_xlabel("Residue")
    fig.tight_layout()
    fig.savefig(figs / "psen_topology_variants.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
