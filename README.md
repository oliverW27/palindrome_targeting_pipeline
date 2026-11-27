# palindrome_disorder_pipeline

Per-residue pLDDT (AlphaFold confidence) comparison across an aligned transposase
family, mapped onto a reference sequence's numbering. Used to find windows of
the loop region where disorder/order correlates with target-site preference

Self-contained: everything the script needs except the AlphaFold model outputs
lives under this folder.

## Layout

```
palindrome_disorder_pipeline/
├── plddt_disorder.py          # the script (see --help / module docstring for full I/O spec)
├── inputs/
│   ├── alignments/             # aligned FASTA per family
│   └── enrichment/              # optional tab-separated enrichment values per family
├── outputs/
│   └── plddt_graphs/            # generated PNGs: plddt_{family}_region_{start}_{end}.png,
│                                  dendrogram_{family}_region_{start}_{end}.png
├── linker_composition/        # linker-window identity + aa composition — see its own README
└── tpase_tmscore_clustering/   # separate analysis, same paper — see its own README
```

`tpase_tmscore_clustering/` is a distinct, self-contained sub-analysis (whole-family
structural similarity clustering from Foldseek TM-scores) kept in this project
because it belongs to the same paper, not because it shares code or inputs with
the pLDDT-disorder analysis above. See `tpase_tmscore_clustering/README.md`.

## External dependency

AlphaFold3 model folders are NOT copied into this project (too large). The
script reads them from `--af-dir` (default `~/Downloads`), expecting one
subfolder per element named `fold_{element_id_lowercase}_monomer` containing
`*_model_N.cif` and `*_summary_confidences_N.json` files. This is the only
thing outside this folder the pipeline needs.

## Input formats

- **Alignment FASTA**: standard aligned FASTA, headers like
  `>{ELEMENT_ID}_transposase length={N}aa`. One header must match `--reference`
  exactly.
- **Enrichment file** (optional): plain text, tab-separated
  `{element_id}<TAB>{value}` per line, `#` comments allowed. Matched
  case-insensitively against alignment IDs.

## Running for a family

```
python plddt_disorder.py \
    --family IS481 \
    --alignment inputs/alignments/selected_IS481_tpases_aligned.fasta \
    --reference IS481_transposase \
    --enrichment inputs/enrichment/IS481_enrichment.txt \
    --region 125 175
```

To run a different family, add its alignment FASTA under `inputs/alignments/`
(and enrichment file under `inputs/enrichment/` if you have one) and repeat
with `--family`, `--alignment`, `--reference` changed accordingly.
`--region` can be passed multiple times to plot several windows in one run.
`--enrichment` may be omitted entirely.

Full flag reference: `python plddt_disorder.py --help`.
