"""Helper functions for PSEN1/PSEN2 variant processing.

All functions are deterministic except the ones that call web services
(VariantValidator, ClinVar via NCBI E-utilities, gnomAD, UniProt). Every web
result is returned together with the query that produced it so that the
notebook can store it for the thesis appendix.
"""
from __future__ import annotations

import csv
import re
import time
from functools import lru_cache
from pathlib import Path

import requests

UNIPROT = {"PSEN1": "P49768", "PSEN2": "P49810"}

AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*",
}

# p.Glu280Ala / p.E280A / E280A / Glu280Ala ; also in-frame deletions such as p.Ser169del
_P_3 = re.compile(r"^(?:p\.)?\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|del|dup|fs.*|\*|=)?\)?$")
_P_1 = re.compile(r"^(?:p\.)?\(?([A-Z])(\d+)([A-Z*=]|del|dup|fs.*)?\)?$")


def parse_protein_change(text: str) -> dict:
    """Parse a reported protein change into reference residue, position and alternative.

    Returns a dict with keys ref, pos, alt, ok, message. Complex changes
    (delins over several residues, exon deletions such as 'deltaE9') return ok=False
    so that they are reviewed by hand instead of being guessed.
    """
    s = (text or "").strip().replace(" ", "")
    m = _P_3.match(s)
    if m:
        ref3, pos, alt = m.groups()
        if ref3 not in AA3:
            return dict(ref=None, pos=None, alt=None, ok=False, message=f"unknown residue {ref3}")
        alt1 = AA3.get(alt, alt) if alt else None
        return dict(ref=AA3[ref3], pos=int(pos), alt=alt1, ok=True, message="parsed 3-letter")
    m = _P_1.match(s)
    if m:
        ref, pos, alt = m.groups()
        return dict(ref=ref, pos=int(pos), alt=alt, ok=True, message="parsed 1-letter")
    return dict(ref=None, pos=None, alt=None, ok=False, message="not a single-residue change; review by hand")


@lru_cache(maxsize=None)
def uniprot_sequence(gene: str) -> str:
    acc = UNIPROT[gene]
    r = requests.get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta", timeout=60)
    r.raise_for_status()
    return "".join(r.text.splitlines()[1:])


def check_reference_residue(gene: str, ref: str, pos: int) -> dict:
    """Compare the reported reference residue with the UniProt canonical sequence."""
    seq = uniprot_sequence(gene)
    if pos < 1 or pos > len(seq):
        return dict(match=False, uniprot_residue=None, message=f"position {pos} outside 1-{len(seq)}")
    aa = seq[pos - 1]
    return dict(match=(aa == ref), uniprot_residue=aa,
                message="ok" if aa == ref else f"reported {ref}{pos} but UniProt has {aa}{pos}")


def load_topology(path: str | Path) -> dict:
    """Read data/reference/psen_topology_uniprot.csv into {gene: [segments]}."""
    topo: dict[str, list] = {}
    with open(path, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            r["start"], r["end"] = int(r["start"]), int(r["end"])
            topo.setdefault(r["gene"], []).append(r)
    for g in topo:
        topo[g].sort(key=lambda r: r["start"])
    return topo


def assign_region(topo: dict, gene: str, pos: int) -> str:
    """Name the structural region of a residue.

    Transmembrane helices are labelled TM1..TMn. Soluble segments are labelled
    by the helices they connect (e.g. 'loop TM1-TM2 (Lumenal)'); the segment
    before the first helix is 'N-terminus' and after the last helix 'C-terminus'.
    PSEN2's intramembrane helix is labelled 'intramembrane helix'.
    """
    segs = topo[gene]
    helices = [s for s in segs if s["feature_type"] in ("Transmembrane", "Intramembrane")]
    for s in segs:
        if s["start"] <= pos <= s["end"]:
            if s["feature_type"] == "Transmembrane":
                return s["region_label"]
            if s["feature_type"] == "Intramembrane":
                return "intramembrane helix"
            before = [h for h in helices if h["end"] < pos]
            after = [h for h in helices if h["start"] > pos]
            side = s["description"]
            if not before:
                return "N-terminus"
            if not after:
                return "C-terminus"
            a = before[-1]["region_label"] if before[-1]["feature_type"] == "Transmembrane" else "IM"
            b = after[0]["region_label"] if after[0]["feature_type"] == "Transmembrane" else "IM"
            return f"loop {a}-{b} ({side})"
    return "outside annotated segments"


def codon_group(gene: str, pos: int) -> str | None:
    """PSEN1 split used by Shea et al. (2016): codon < 200 vs codon >= 200."""
    if gene != "PSEN1" or pos is None:
        return None
    return "before_200" if pos < 200 else "from_200"


# ---------------- web services (not callable from every network) ----------------

def variantvalidator(hgvs: str, genome_build: str = "GRCh38", transcripts: str = "mane_select") -> dict:
    """Validate and normalise one HGVS description with the VariantValidator REST API."""
    url = (f"https://rest.variantvalidator.org/VariantValidator/variantvalidator/"
           f"{genome_build}/{requests.utils.quote(hgvs, safe='')}/{transcripts}")
    r = requests.get(url, params={"content-type": "application/json"}, timeout=60)
    r.raise_for_status()
    time.sleep(1)  # be polite to the public API
    return dict(query=url, response=r.json())


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def _ncbi_get(endpoint: str, params: dict, tries: int = 5) -> requests.Response:
    """GET from NCBI E-utilities, waiting and retrying when the rate limit (HTTP 429) is hit."""
    wait = 1.0
    for _ in range(tries):
        r = requests.get(EUTILS + endpoint, params=params, timeout=60)
        if r.status_code != 429:
            r.raise_for_status()
            time.sleep(0.4)  # stay under 3 requests per second without an API key
            return r
        time.sleep(wait)
        wait *= 2
    r.raise_for_status()
    return r


def clinvar_lookup(gene: str, protein_change_1letter: str) -> dict:
    """Search ClinVar for a gene + protein change and return the germline classifications found."""
    term = f'{gene}[gene] AND "{protein_change_1letter}"[variant name]'
    s = _ncbi_get("esearch.fcgi", dict(db="clinvar", term=term, retmode="json"))
    ids = s.json()["esearchresult"]["idlist"]
    out = []
    if ids:
        e = _ncbi_get("esummary.fcgi", dict(db="clinvar", id=",".join(ids), retmode="json"))
        res = e.json()["result"]
        for i in res.get("uids", []):
            d = res[i]
            out.append(dict(clinvar_id=i, title=d.get("title"),
                            classification=(d.get("germline_classification") or {}).get("description"),
                            review_status=(d.get("germline_classification") or {}).get("review_status")))
    return dict(query=term, hits=out)


GNOMAD_API = "https://gnomad.broadinstitute.org/api"
GNOMAD_QUERY = """
query($variantId: String!, $dataset: DatasetId!) {
  variant(variantId: $variantId, dataset: $dataset) {
    variant_id
    exome { ac an }
    genome { ac an }
  }
}"""


def gnomad_frequency(variant_id: str, dataset: str = "gnomad_r4") -> dict:
    """Allele count/number for a variant given as CHROM-POS-REF-ALT (GRCh38 for gnomad_r4)."""
    r = requests.post(GNOMAD_API, json=dict(query=GNOMAD_QUERY,
                                            variables=dict(variantId=variant_id, dataset=dataset)), timeout=60)
    r.raise_for_status()
    data = r.json()
    v = (data.get("data") or {}).get("variant")
    if v is None:
        return dict(query=variant_id, found=False, ac=0, an=None, af=None, errors=data.get("errors"))
    ac = sum((v.get(k) or {}).get("ac", 0) or 0 for k in ("exome", "genome"))
    an = sum((v.get(k) or {}).get("an", 0) or 0 for k in ("exome", "genome"))
    return dict(query=variant_id, found=True, ac=ac, an=an, af=(ac / an if an else None))
