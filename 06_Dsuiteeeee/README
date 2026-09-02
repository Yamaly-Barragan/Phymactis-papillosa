# Dsuite — introgression analyses

Tests for introgression among *Phymactis papillosa* populations using the
ABBA-BABA (D-statistic / f-statistic) framework in
[Dsuite v0.5](https://github.com/millanek/Dsuite) (Malinsky et al. 2021), part of
the manuscript on the demographic history of *P. papillosa* across the eastern
Pacific.

## Contents

| File | Description |
|------|-------------|
| `dsuite_workflow.md` | Full step-by-step workflow and results |
| `run_dsuite.sh` | Shell script running Dtrios + Dinvestigate + Fbranch + plotting |
| `dtools_modified.py` | Fbranch plotting script (Dsuite's `dtools.py` with plotting-only edits) |
| `phymactis_rm5_popfile_tab.txt` | SETS file: individual → population (outgroup = `Outgroup`) |
| `trios_Blue_Chile_Peru.txt` | Dinvestigate trio: Chile, Peru, Blue |
| `trios_Blue_MexSal_Chile.txt` | Dinvestigate trio: Mex_Sal, Chile, Blue |
| `test_trios_Blue_vs_MexSal_or_Peru.txt` | Dinvestigate trio: Mex_Sal, Peru, Blue |
| `trios_MexSal_Chile_Peru.txt` | Dinvestigate trio: Chile, Peru, Mex_Sal |

## Quick start

```bash
bash run_dsuite.sh
```

Runs Dtrios, four Dinvestigate trios (window 50 SNPs / step 25), and Fbranch,
then plots the Fbranch matrix. Edit the configuration block at the top of the
script for your Dsuite installation and input paths.

## Input note

Unlike the CASTER analysis, the three admixed El Salvador individuals are
**retained** here to maximise the introgression signal. The reference topology is
the CASTER-pair tree (from `../caster/`), re-rooted on the outgroup.

## `dtools_modified.py`

This is Dsuite's stock `dtools.py` with **plotting-only** edits — the
f<sub>b</sub> calculation is unchanged. It restricts heatmap rows to leaf tips,
corrects tree/heatmap alignment, hides internal-node labels, and enlarges the
figure with a cleaner colorbar.

## Result

Strongest introgression signal is between Mex_Sal and Blue
(*f*<sub>b</sub> = 0.1511), with secondary Chile–Blue and Peru–Mex_Sal signals.
See `dsuite_workflow.md` for the full D-statistic and Fbranch results.

