import json
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "inputs"
OUTPUTS = ROOT / "outputs"
AF3 = INPUTS / "af3"
FASTA = INPUTS / "IS3_tpases.fasta"
OUTGROUP_FASTA = INPUTS / "IS30_outgroup.fasta"
ALIGNMENT = OUTPUTS / "alignment" / "IS3_aligned.fasta"
TREE_ALIGNMENT = OUTPUTS / "alignment" / "IS3_IS30_aligned.fasta"


def read_fasta(path):
    """Return [(name, label, sequence)] from headers like '>IS1351 NPT'."""
    records = []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name, label = (line[1:].split() + [""])[:2]
            records.append([name, label, ""])
        elif line:
            records[-1][2] += line
    return [tuple(r) for r in records]


def groups():
    return {name: label for name, label, _ in read_fasta(FASTA)}


def residue_plddt(name):
    """C-alpha pLDDT per residue of an element's AF3 model_0 (JSON values, atoms named from the CIF)."""
    atoms = MMCIF2Dict(str(AF3 / name / "model_0.cif"))["_atom_site.label_atom_id"]
    plddt = json.load(open(AF3 / name / "full_data_0.json"))["atom_plddts"]
    assert len(atoms) == len(plddt)
    return [p for atom, p in zip(atoms, plddt) if atom == "CA"]
