# CASTER — species tree inference

Species tree estimation under the multi-species coalescent for
*Phymactis papillosa* using [CASTER](https://github.com/chaoszhang/ASTER)
(Zhang et al. 2025), part of the manuscript on the demographic history of
*P. papillosa* across the eastern Pacific.

## Contents

| File | Description |
|------|-------------|
| `caster_workflow.md` | Full step-by-step workflow and results |
| `run_caster.sh` | Shell script running vcf2phylip + CASTER-site + CASTER-pair |
| `phymactis_all_alloutgroups_renamed_rm8_popfile.txt` | Individual → population map (hybrids removed) |

## Quick start

```bash
bash run_caster.sh
```

This converts the VCF to a FASTA alignment (vcf2phylip) and runs both CASTER-site
(MSC + F84) and CASTER-pair (MSC + LM), each rooted on the outgroup
*Phymactis sanctaehelenae*. Edit the configuration block at the top of the script
to point at your input files / CASTER installation.

## Input note

CASTER is run with the three admixed El Salvador individuals **removed**
(`phymactis_rm8_noHybrids.vcf.gz`), since admixed individuals violate the
multi-species coalescent assumptions. (Those individuals are *retained* for the
Dsuite analyses — see `../dsuite/`.)

## Result

CASTER-pair recovered the reference topology used downstream:

```
(Outgroup,(Blue,(Mex_Sal,(Chile,Peru))))
```

Blue is the most basal ingroup lineage; Chile and Peru are sisters. See
`caster_workflow.md` for support values and the CASTER-site comparison.

