# Retention_evo_model

Reproducibility repository for the manuscript:

> **Archaeal actins reveal transitional retention and coexistence persistence in prokaryotic multicopy gene-family evolution**  
> Kai Mi, Yuyu Xu, Xingyin Liu\*, and Xuetong Shen\*

*(Terminology note: throughout file names, scripts, and model labels in this repository, the shorthand `Retention` refers to **transitional retention** as defined in the manuscript.)*

## Repository contents

This repository provides the analysis-ready implementations, frozen case assets, and figure source-data packages for the two modeling frameworks and manuscript figures:

- `five_model/`: composition-corrected three-state five-model comparison and unrestricted ARD transition-contribution decomposition for **transitional retention**.
- `coexist_gl/`: host-level **coexistence-persistence** gain–loss model (`coexist_gl_family_v2` schema) and finalized case assets.
- `6769_seq_meta_actin_sequences.fasta`: the 6,769 archaeal actin-superfamily protein sequences analyzed in this study.
- `figure_source_data/`: per-panel / per-analysis source-data packages for manuscript figures (134 panel-level ZIP archives plus 7 bacterial Fig. 6 panel directories), each containing source data, plotting scripts, and rendered figure assets.
- `tools/verify_package.py`: validation script verifying bundled case counts, input/tree closure, and required output files.

The two models address distinct questions and their absolute log likelihoods must not be compared directly. The `five_model` framework models differentiated host states (`A-only / A+B coexist / B-only` or corresponding actin profile states), whereas `coexist_gl` models host-level copy multiplicity (`S = 1`, `C = 2+`) to quantify excess coexistence persistence (*r* ≥ 1).

## Included case sets

| Module / Directory | Case set |
|---|---|
| `five_model/` | Archaeal actin dALP/cALP, within-cALP A/B, MreB/Mbl–ALP aggregate, and 33 final Archaea1338 orthogroups |
| `coexist_gl/` | Archaeal actin dALP/cALP (`current584`) and the same 33 final Archaea1338 orthogroups |
| `figure_source_data/` | Source data and plotting code for Figs. 1–6 and Supplementary Figs. 1–13, including the independent bacterial GTDB r226 panel (29 transitional-retention families; 13 persistence-supported families) |

Historical exploratory runs, deprecated model variants, intermediate logs, caches, and raw AU intermediates are intentionally excluded.

## Package validation

Run the following command from the repository root to validate bundled case counts, input/tree closure, and required result files (requires `biopython`):

```bash
python tools/verify_package.py
```

## License

Released under the [MIT License](LICENSE).
