# palindrome_disorder_pipeline

Compares palindrome-targeting (PT) and non-palindrome-targeting (NPT) IS3 transposases using their AlphaFold3 models.

## Run

```bash
conda env create -f environment.yml
conda activate palindrome_disorder
./run_analysis.sh
```

Every step is deterministic. The AF-domain-annotation step clones github.com/oliverW27/AF-domain-annotation (commit 6d9944e), so it needs internet access.

## Inputs

| Path | Contents |
|---|---|
| `inputs/IS3_tpases.fasta` | 19 IS3 transposases; headers `>NAME PT` or `>NAME NPT` |
| `inputs/IS30_outgroup.fasta` | IS30 transposase, used to root the tree |
| `inputs/interproscan.tsv` | InterProScan annotations of the 19 transposases |
| `inputs/linker_coordinates.tsv` | Linker start/end (residue numbers) of the 11 PT transposases |
| `inputs/af3/NAME/` | AF3 top-ranked model: `model_0.cif`, `summary_confidences_0.json`, `full_data_0.json` (PAE), `unpaired_msa.a3m` |

## Scripts and outputs

| Script | What it does | Output |
|---|---|---|
| `scripts/align.py` | MAFFT `--auto` alignment of the 19 transposases, and of the 19 + IS30 | `outputs/alignment/` |
| `scripts/tree.py` | IQ-TREE ML tree (ModelFinder, 1000 UFBoot, seed 12345), rooted on IS30 | `outputs/tree/` (IQ-TREE files, `IS3_IS30_tree.png`) |
| `scripts/neff_ptm.py` | pTM, and MSA depth as NEFFy Neff (80% identity) / sqrt(length); PT vs NPT Mann–Whitney U | `outputs/neff_ptm.tsv` |
| `scripts/plddt.py` | pLDDT along the alignment, PT vs NPT; columns with Mann–Whitney U BH-FDR < 0.05 shaded | `outputs/plddt/plddt_whole.png`, `plddt_cols_89_150.png` |
| `scripts/afragmenter_sweep.py` | AFragmenter domain count at PAE thresholds 0–30; mean count and collapse threshold per element; PT vs NPT medians and Mann–Whitney U | `outputs/afragmenter.tsv` |
| `scripts/linker.py` | Cuts the PT linkers, aligns them with MAFFT L-INS-i, pairwise % identity | `outputs/linker/linker_msa.tsv`, `linker_identity.tsv` |
| `scripts/af3_domains.sh` | AF-domain-annotation PAE and pLDDT graphs with InterProScan domains, then `domain_plddt.py`: mean pLDDT inside domains vs whole protein (paired Wilcoxon; PT vs NPT Mann–Whitney U) | `outputs/af3_domains/`, `outputs/domain_plddt.tsv` |

`scripts/common.py` holds shared paths and readers. `run_analysis.sh` runs everything in the order above.

## Notes

- pLDDT gap columns take the mean of the flanking residues (not within 10 residues of either end), so those values are gap-filled, not real residues.
- Alignment columns 89–150 are IS1351 residues 30–70.
- A collapse threshold of 30 means the element never collapsed to one domain within the sweep.

## AlphaFold 3 models

The element structures in `input/af3/` were predicted with AlphaFold 3 on
the AlphaFold Server and are used under the AlphaFold Server Output Terms
of Use (`input/cif/AF3_terms_of_use.md`). Please cite:

> Abramson J, Adler J, Dunger J, et al. (2024) Accurate structure
> prediction of biomolecular interactions with AlphaFold 3. *Nature*
> 630:493–500. https://doi.org/10.1038/s41586-024-07487-w