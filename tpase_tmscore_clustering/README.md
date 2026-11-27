# tpase_tmscore_clustering

Whole-family structural similarity survey: builds a symmetric all-vs-all
TM-score matrix from Foldseek output and renders it as a clustered heatmap
(dendrograms + heatmap). Not part of the TA/palindrome disorder analysis
itself, but kept alongside it because it's used in the same paper.

Self-contained: no dependency on anything outside this folder.

## Layout

```
tpase_tmscore_clustering/
├── tpase_tmscore_clustermap.py
├── inputs/
│   └── all_vs_all.m8            # Foldseek all-vs-all TM-align output
└── outputs/
    └── tpase_tmscore_clustermap.png
```

## Input

`inputs/all_vs_all.m8` — tab-separated, no header:

```
query  target  alntmscore  lddt  alnlen  qlen  tlen  pident  evalue
```

This is Foldseek's all-vs-all/easy-search TM-align output format. Element
names are expected as `fold_{element}_tpase_monomer_model_{n}` and are
cleaned to a bare element name (e.g. `fold_is26_tpase_monomer_model_0` ->
`IS26`) for the plot axes.

To regenerate the `.m8` from a folder of AlphaFold monomer CIF models:

```
foldseek createdb  models/  models_db
foldseek search    models_db models_db aln_db tmp --alignment-type 1
foldseek convertalis models_db models_db aln_db all_vs_all.m8 \
    --format-output "query,target,alntmscore,lddt,alnlen,qlen,tlen,pident,evalue"
```

## Output

`outputs/tpase_tmscore_clustermap.png` — symmetric TM-score clustermap
(max score per pair, diagonal = 1.0), average-linkage/euclidean clustering
on both axes.

## Running

```
python tpase_tmscore_clustermap.py \
    --input inputs/all_vs_all.m8 \
    --output outputs/tpase_tmscore_clustermap.png
```

`--title` overrides the plot title. Full flag reference:
`python tpase_tmscore_clustermap.py --help`.
