# Relatedness / kinship analysis

Pairwise relatedness estimation (KING-robust kinship coefficient φ) to test for
clonality and local kin structure in *Phymactis papillosa*, using
[VCFtools](https://vcftools.github.io/) `--relatedness2` (Danecek et al. 2011),
part of the manuscript on the demographic history of *P. papillosa* across the
eastern Pacific.

## Contents

| File | Description |
|------|-------------|
| `relatedness_workflow.md` | Full workflow, φ interpretation, and notes |
| `run_relatedness2.sh` | Pipeline: keep-lists → vcftools relatedness2 → φ bins → annotation |
| `inspect_relatedness_by_meta.py` | Annotates pairs with population, colour morph, and locality |

## Quick start

```bash
# edit WORKDIR at the top of run_relatedness2.sh to point at the folder
# containing the VCF, popfile, and the Python script, then:
bash run_relatedness2.sh
```

Runs relatedness2 separately for all individuals, Blue only, and non-Blue
(red/green) only, bins pairs by φ (> 0, > 0.125, > 0.25, > 0.45), and writes
annotated tables with morph and locality columns.

## Key results

No pairs reached the clonal/duplicate threshold (φ ≥ 0.5). No close relatives
were detected among the 47 Blue individuals despite broad geographic sampling
(consistent with a large, outbred, well-dispersed lineage). Among non-Blue
individuals, high-relatedness pairs were predominantly within-site and
within-morph; three Chiclayo/Samanco pairs at φ ≈ 0.45–0.46 fall in the
near-clonal / duplicate-range and are interpreted with caution.

See `relatedness_workflow.md` for φ interpretation, filtering, and the
colour-morph coding note (the script uses the dichotomous RG = Red scheme).

