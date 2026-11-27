#!/usr/bin/env python3
"""Build an AlphaFold SERVER batch JSON (top-level array) of homodimers from a multi-FASTA.

Server schema differs from standalone AF3:
  - top-level is a LIST of jobs (one upload, many jobs)
  - homodimer = one "proteinChain" with "count": 2  (NOT protein/id list)
  - no "dialect" / "version" / "id" fields
Writes af3_server_jobs.json (and splits into _001, _002 ... if over jobs_per_file).
"""
import json
import os
import re

JOBS_PER_FILE = 100   # Server caps jobs per upload; also watch the daily submission limit


def parse_fasta(path):
    entries, header, seq = [], None, []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if header and seq:
                    entries.append((header, "".join(seq).upper()))
                seq = []
                header = re.sub(r"[^\w\-]", "_", line[1:].strip().split()[0])
            elif line:
                seq.append(line)
    if header and seq:
        entries.append((header, "".join(seq).upper()))
    return entries


def make_jobs(fasta_path, out_prefix="af3_server_jobs"):
    if not os.path.exists(fasta_path):
        print(f"Error: {fasta_path} not found.")
        return
    entries = parse_fasta(fasta_path)
    print(f"Found {len(entries)} sequences.")

    jobs = [
        {
            "name": f"{sid}_homodimer",
            "modelSeeds": [1],
            "sequences": [
                {"proteinChain": {"sequence": seq, "count": 2}}   # count 2 = homodimer
            ],
        }
        for sid, seq in entries
    ]

    # split into Server-sized batches (each file is its own top-level array)
    batches = [jobs[i:i + JOBS_PER_FILE] for i in range(0, len(jobs), JOBS_PER_FILE)]
    for n, batch in enumerate(batches, 1):
        suffix = "" if len(batches) == 1 else f"_{n:03d}"
        path = f"{out_prefix}{suffix}.json"
        with open(path, "w") as f:
            json.dump(batch, f, indent=2)   # top-level LIST
        print(f"wrote {path}  ({len(batch)} jobs)")


if __name__ == "__main__":
    make_jobs("inputs/alignments/selected_IS3_tpases.fasta")