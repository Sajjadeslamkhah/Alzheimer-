import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import variant_tools as vt

TOPO = vt.load_topology(Path(__file__).resolve().parents[1] / "data/reference/psen_topology_uniprot.csv")


def test_parse_one_and_three_letter():
    assert vt.parse_protein_change("E280A")[ "pos"] == 280
    p = vt.parse_protein_change("p.Glu280Ala")
    assert (p["ref"], p["pos"], p["alt"]) == ("E", 280, "A")
    assert vt.parse_protein_change("deltaE9")["ok"] is False


def test_reference_residue_known_variants():
    # PSEN1 E280A, M146L, PSEN2 N141I are the classic variants named in the thesis
    assert vt.check_reference_residue("PSEN1", "E", 280)["match"]
    assert vt.check_reference_residue("PSEN1", "M", 146)["match"]
    assert vt.check_reference_residue("PSEN2", "N", 141)["match"]


def test_reference_residue_failure_control():
    # a wrong reference residue must be flagged
    r = vt.check_reference_residue("PSEN1", "A", 280)
    assert r["match"] is False and r["uniprot_residue"] == "E"
    assert vt.check_reference_residue("PSEN1", "E", 999)["match"] is False


def test_regions():
    assert vt.assign_region(TOPO, "PSEN1", 50) == "N-terminus"
    assert vt.assign_region(TOPO, "PSEN1", 90) == "TM1"
    assert vt.assign_region(TOPO, "PSEN1", 115) == "loop TM1-TM2 (Lumenal)"
    assert vt.assign_region(TOPO, "PSEN1", 280) == "loop TM6-TM7 (Cytoplasmic)"
    assert vt.assign_region(TOPO, "PSEN1", 460) == "C-terminus"
    assert vt.assign_region(TOPO, "PSEN2", 141) == "TM2"
    assert vt.assign_region(TOPO, "PSEN2", 420) == "intramembrane helix"


def test_codon_group():
    assert vt.codon_group("PSEN1", 199) == "before_200"
    assert vt.codon_group("PSEN1", 200) == "from_200"
    assert vt.codon_group("PSEN2", 141) is None
