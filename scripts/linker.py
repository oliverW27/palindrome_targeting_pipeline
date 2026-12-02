"""Cut the linker out of each PT transposase, align with MAFFT L-INS-i and compute pairwise % identity."""
import csv
import statistics as st
import subprocess
import tempfile
from itertools import combinations

from common import FASTA, INPUTS, OUTPUTS, read_fasta

OUT_DIR = OUTPUTS / "linker"


def identity(a, b):
    """Identical columns / columns not gapped in both (residue vs gap counts as a mismatch)."""
    cols = [(x, y) for x, y in zip(a, b) if not (x == "-" and y == "-")]
    return 100 * sum(x == y for x, y in cols) / len(cols)


seqs = {name: seq for name, _, seq in read_fasta(FASTA)}
coords = [(r["element"], int(r["start"]), int(r["end"]))
          for r in csv.DictReader(open(INPUTS / "linker_coordinates.tsv"), delimiter="\t")]
names = [n for n, _, _ in coords]
segments = {n: seqs[n][s - 1:e] for n, s, e in coords}

with tempfile.NamedTemporaryFile("w", suffix=".fasta") as tmp:
    tmp.write("".join(f">{n}\n{segments[n]}\n" for n in names))
    tmp.flush()
    out = subprocess.run(["mafft", "--localpair", "--maxiterate", "1000", "--quiet", tmp.name],
                         capture_output=True, text=True, check=True).stdout
aln = {}
for block in out.split(">")[1:]:
    head, *body = block.splitlines()
    aln[head.strip()] = "".join(body).upper()

pairs = {(a, b): identity(aln[a], aln[b]) for a, b in combinations(names, 2)}
pid = lambda a, b: pairs.get((a, b), pairs.get((b, a)))

OUT_DIR.mkdir(parents=True, exist_ok=True)
with open(OUT_DIR / "linker_msa.tsv", "w") as f:
    f.write("element\tstart\tend\tsegment\taligned\n")
    f.writelines(f"{n}\t{s}\t{e}\t{segments[n]}\t{aln[n]}\n" for n, s, e in coords)
with open(OUT_DIR / "linker_identity.tsv", "w") as f:
    f.write("\t".join(["element"] + names) + "\n")
    f.writelines("\t".join([a] + ["" if a == b else f"{pid(a, b):.1f}" for b in names]) + "\n" for a in names)

vals = list(pairs.values())
lo, hi = min(pairs, key=pairs.get), max(pairs, key=pairs.get)
w = max(map(len, names))
print("\n".join(f"{n:<{w}}  {aln[n]}" for n in names))
print(f"\n{len(vals)} pairs: {min(vals):.1f}% ({lo[0]} vs {lo[1]}) to {max(vals):.1f}% ({hi[0]} vs {hi[1]}), "
      f"mean {st.mean(vals):.1f}%, median {st.median(vals):.1f}%")
