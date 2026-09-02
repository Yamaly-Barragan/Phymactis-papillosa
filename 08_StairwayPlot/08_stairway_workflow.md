# Stairway Plot v2 workflow — *Phymactis papillosa* demographic history

This document describes the workflow used to reconstruct historical effective
population size (Ne) through time for each of the four *Phymactis papillosa*
populations (Blue, Chile, MexSal, Peru) using the folded site frequency
spectrum (SFS). The accompanying R script `plot_stairway_overlay.R` produces the
final four-population overlay figure.

## Software
- [easySFS](https://github.com/isaacovercast/easySFS) — SFS generation and projection
- [Stairway Plot v2 (v2.1.3)](https://github.com/xiaoming-liu/stairway-plot-v2)
- R with `ggplot2` (for plotting)

## Input data
A biallelic-SNP VCF filtered for missingness only (**no minor-allele-frequency
filter** — MAF filtering distorts the SFS by removing the rare variants that
carry most of the information about recent demography), together with a
population map file assigning each individual to one of the four populations.

## Step 1 — Generate and project the SFS with easySFS

First run easySFS in preview mode to inspect the trade-off between projection
value and number of segregating sites retained:

```bash
easySFS.py -i input.vcf.gz -p popmap.txt --preview -a
```

Then generate the folded SFS at the chosen projections. In this study the
projections (haploid sample size, `nseq`) were selected to maximise retained
SNPs for each population:

| Population | Projection (nseq) | SNPs retained |
|------------|-------------------|---------------|
| Blue       | 22                | 15,759        |
| Chile      | 72                | 47,268        |
| MexSal     | 96                | 10,544        |
| Peru       | 114               | 44,708        |

```bash
easySFS.py -i input.vcf.gz -p popmap.txt -a -f \
  --proj 22,72,96,114 -o easySFS_output
```

(Order of `--proj` values follows the population order in the popmap.)

## Step 2 — Write a Stairway blueprint per population

Create one blueprint file per population. For each blueprint, set:

- `popid:` — population name (e.g. `Chile`)
- `nseq:` — the projection chosen above
- `L:` — total sequence length surveyed = **44,757,489 bp**, taken from the
  ipyrad assembly statistics (257,568 loci; total aligned length). `L` is a
  scaling parameter that converts theta to Ne; it sets the absolute Ne values
  but does not affect the shape of the trajectory.
- `mu:` — per-site mutation rate = **4.38e-8** per generation (following the
  scleractinian rate of Prada et al. 2016)
- `year_per_generation:` — **1** (generation time assumed for *Phymactis*)
- `SFS:` — the folded SFS bins from the easySFS dadi output. For a projection of
  `nseq`, the dadi file has `nseq + 1` numbers on line 2; for the folded
  Stairway input, skip the first number (the monomorphic bin) and paste the
  next `floor(nseq/2)` numbers. Examples: nseq = 22 → 11 bins; nseq = 114 → 57 bins.
- `nrand` breakpoints and `ninput:` — `ninput: 200` was used here (200 input
  files / random breakpoint sets per run).

The remaining blueprint fields (output paths, plot ranges) follow the Stairway
Plot v2 defaults / template.

## Step 3 — Run Stairway Plot per population

From the Stairway Plot directory (containing `stairway_plot_es`):

```bash
java -cp stairway_plot_es Stairbuilder Chile.blueprint   # builds Chile.blueprint.sh
bash Chile.blueprint.sh                                    # runs the analysis
```

Repeat for each of the four populations. Each run writes a
`*.final.summary` file (tab-delimited: year, Ne_median, and 2.5% / 97.5%
confidence bounds) into that population's output subfolder.

## Step 4 — Plot the four-population overlay

Run the R script, editing the file paths at the top to point at the four
`*.final.summary` files:

```bash
Rscript plot_stairway_overlay.R
```

This writes `Phymactis_stairway_overlay.pdf` (vector) and
`Phymactis_stairway_overlay.png` (600 dpi). Ne is plotted on a log10 y-axis,
the standard for this method.

## Notes / caveats
- MexSal was run with substantially fewer SNPs (10,544) than Chile and Peru
  (~44,000–47,000); its trajectory (a dip followed by partial recovery) should
  be interpreted with corresponding caution.
- The folded SFS was used because no reference genome is available for
  *P. papillosa*.
