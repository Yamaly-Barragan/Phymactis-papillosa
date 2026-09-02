# Dsuite introgression analyses — *Phymactis papillosa*

Tests for historical introgression among *Phymactis* populations using the
ABBA-BABA (D-statistic / f-statistic) framework implemented in
[Dsuite v0.5](https://github.com/millanek/Dsuite) (Malinsky et al. 2021).

Run script: `run_dsuite.sh`

## Input data

| File | Description |
|------|-------------|
| `phymactis_all_alloutgroups_renamed_rm5.vcf.gz` | Filtered biallelic SNP VCF, **all** individuals retained |
| `phymactis_rm5_popfile_tab.txt` | Tab-delimited SETS file (individual → population; outgroup labelled `Outgroup`) |
| `rm8_noHybrids_caster.nwk` | Reference topology from CASTER-pair (see `../caster/`) |
| `trios_*.txt` | One focal trio (P1 P2 P3) per file, for Dinvestigate |

Unlike the CASTER analysis, the three admixed El Salvador individuals
(S-BaG1, S-BaRG1, S-BaRG2) are **retained** here, since keeping them maximises
the introgression signal available for detection. Including a true outgroup
(*P. sanctaehelenae*) is essential: it allows Blue to be treated as an ingroup
taxon, enabling direct tests of gene flow between Blue and the other
*P. papillosa* populations.

## Reference topology

```bash
echo "((Blue,((Chile,Peru),Mex_Sal)),Outgroup);" > rm8_noHybrids_caster.nwk
```

This is the CASTER-pair topology re-rooted on *P. sanctaehelenae*.

## Step 1 — Dtrios

```bash
Dsuite Dtrios -t rm8_noHybrids_caster.nwk -o rm5_withHybrids_fbranch VCF SETS
```

Computes Patterson's D, Z-scores, p-values and f4-ratios across all population
trios consistent with the reference topology, retaining trios of the form
`((Outgroup,(P3,(P2,P1))))`. Standard errors and Z-scores are estimated by block
jackknife. Dtrios output is used to generate input for Fbranch and is not
interpreted directly for biological inference.

## Step 2 — Dinvestigate

```bash
Dsuite Dinvestigate -w 50,25 -n rm5_withHybrids VCF SETS TRIO_FILE
```

Sliding-window D and *f*<sub>dM</sub> (window 50 SNPs, step 25 — Dsuite
recommended defaults) for four focal trios:

| Trio file | P1 | P2 | P3 |
|-----------|----|----|----|
| `trios_Blue_Chile_Peru.txt` | Chile | Peru | Blue |
| `trios_Blue_MexSal_Chile.txt` | Mex_Sal | Chile | Blue |
| `test_trios_Blue_vs_MexSal_or_Peru.txt` | Mex_Sal | Peru | Blue |
| `trios_MexSal_Chile_Peru.txt` | Chile | Peru | Mex_Sal |

The first three constrain Blue as P3 across all valid ingroup combinations; the
fourth places Mex_Sal as P3 (with Chile and Peru as P1/P2) to test for gene flow
between northern and southern populations independently of Blue.

## Step 3 — Fbranch

```bash
Dsuite Fbranch rm8_noHybrids_caster.nwk rm5_withHybrids_fbranch_tree.txt \
  > rm5_withHybrids_fbranch_output.txt
```

Aggregates the f4-ratio statistics from Dtrios and distributes them across
branches of the reference topology, producing branch-specific *f*<sub>b</sub>
values.

## Step 4 — Plotting

First strip the bootstrap support values from the CASTER-pair tree, since
Dsuite's plotting does not parse support annotations in the Newick string:

```bash
sed 's/)100/)/g; s/)87.9/)/g' rm8_noHybrids_pair.tre > rm8_noHybrids_pair_clean.tre
```

Then plot:

```bash
python dtools_modified.py rm5_withHybrids_fbranch_output.txt \
  rm8_noHybrids_pair_clean.tre --outgroup Outgroup --dpi 200 -n rm5_withHybrids_fbranch
```

**Note:** `dtools_modified.py` (included in this folder) is Dsuite's stock
`dtools.py` with **plotting-only** edits — the f<sub>b</sub> calculation is
unchanged. The modifications restrict the heatmap rows to leaf tips (the stock
script could include internal tree nodes), correct the tree/heatmap alignment,
hide internal-node labels, and enlarge the figure with a cleaner colorbar for
readability.

## Results summary

All three Blue-as-P3 trios yielded negative D values (excess BABA), indicating
that Blue shares more derived alleles with P1 than with P2 in each comparison:

| Trio (P1, P2, P3) | D |
|-------------------|---|
| Mex_Sal, Peru, Blue | −0.2633 |
| Mex_Sal, Chile, Blue | −0.2238 |
| Chile, Peru, Blue | −0.049 |

With Mex_Sal as P3 (Chile P1, Peru P2), D = +0.1269, indicating excess derived
allele sharing between Mex_Sal and Peru relative to Chile.

Fbranch localised the strongest introgression signal to the branch between
Mex_Sal and Blue (*f*<sub>b</sub> = 0.1511), with secondary signals for
Chile–Blue (0.0172) and Peru–Mex_Sal (0.0349).
