"""Align the 19 IS3 transposases, and the same set plus the IS30 outgroup, with MAFFT --auto."""
import subprocess
import tempfile

from common import ALIGNMENT, FASTA, OUTGROUP_FASTA, TREE_ALIGNMENT


def mafft(fastas, out):
    with tempfile.NamedTemporaryFile("w", suffix=".fasta") as tmp:
        tmp.write("".join(open(f).read() for f in fastas))
        tmp.flush()
        aligned = subprocess.run(["mafft", "--auto", tmp.name], capture_output=True,
                                 text=True, check=True).stdout
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(aligned)
    print(f"wrote {out}")


mafft([FASTA], ALIGNMENT)
mafft([FASTA, OUTGROUP_FASTA], TREE_ALIGNMENT)
