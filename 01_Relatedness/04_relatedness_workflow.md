# Relatedness / kinship workflow — *Phymactis papillosa*

Pairwise relatedness estimation to test for clonality and local kin structure,
using the KING-robust kinship coefficient (φ) implemented in
[VCFtools](https://vcftools.github.io/) `--relatedness2` (Danecek et al. 2011),
part of the manuscript on the demographic history of *P. papillosa* across the
eastern Pacific.

## Software
- VCFtools (`--relatedness2`)
- Python 3 (standard library only; no external packages required)

## Input data

| File | Description |
|------|-------------|
| `phymactis_all_redgreenblue_renamed_rm5.vcf` | Filtered VCF (all individuals) |
| `phymactis_all_redgreenblue_renamed_rm5_popfile.txt` | Individual → population map |

## Workflow

`run_relatedness2.sh` runs the full pipeline. It:

1. Auto-generates "keep" lists from the popfile for three sample sets: all
   individuals, Blue only, and non-Blue (red/green) only.
2. Runs `vcftools --relatedness2` on each set.
3. Bins pairs by φ threshold (> 0, > 0.125, > 0.25, > 0.45) with awk.
4. Calls `inspect_relatedness_by_meta.py` to annotate every pair with
   population, colour morph, and sampling locality, and to tabulate how many
   high-relatedness pairs fall within versus across sites and morphs.

```bash
# edit WORKDIR at the top of the script if needed, then:
bash run_relatedness2.sh
```

## φ interpretation (KING-robust scale)

| φ | Interpretation |
|---|----------------|
| ≈ 0.5 | Genetically identical (duplicate / clone) |
| ≈ 0.25 | First-degree (parent–offspring, full sibs) |
| ≈ 0.125 | Second-degree |
| ≈ 0.0625 | Third-degree |
| ≈ 0 | Unrelated |

The 0.45 < φ < 0.5 bin captures **near-clonal / duplicate-range** pairs — values
that approach the genetically-identical threshold (0.5) without reaching it. The
manuscript treats φ ≥ 0.5 as the clonal/duplicate threshold; the three
Chiclayo/Samanco pairs at φ ≈ 0.45–0.46 fall in this near-clonal range and are
interpreted with caution (they may be clonal/near-clonal or close relatives in a
locally inbred setting, since the KING estimator can be inflated by inbreeding).

## Filtering note

Relatedness was estimated **separately** for the Blue and non-Blue subsets,
because pooling them would conflate within-lineage kinship with between-lineage
divergence. Each subset was filtered independently (MAF > 0.01; max per-site
missingness 30%, `--max-missing 0.7`), yielding 26,083 SNPs across 47 Blue
individuals and 15,185 SNPs across 293 non-Blue individuals. (These per-subset
filters are applied upstream of this script; the VCF supplied here is the
rm5 dataset.)

## Colour-morph coding note

`inspect_relatedness_by_meta.py` infers colour morph from the sample name and, in
the deposited version, classifies **RG as Red** (i.e. the dichotomous red/green
scheme). The manuscript additionally considers an alternative three-category
scheme in which RG is treated as a distinct intermediate morph; under either
scheme no close relatives are detected between pure red and pure green
individuals. The script implements the dichotomous (RG = Red) classification.

Colour codes: R, RG → Red; G, V, Gl, Gd → Green; A, B → Blue. Locality is the
alphabetic site prefix in the sample name (e.g. Ar = Arica, Mo, Fr, Iq, Ta, Sa,
Ch, Un).
