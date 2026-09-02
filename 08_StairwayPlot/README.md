# Stairway Plot — historical effective population size

Reconstruction of historical effective population size (*N*<sub>e</sub>) through
time for the four *Phymactis papillosa* populations (Blue, Chile, MexSal, Peru)
using [Stairway Plot v2](https://github.com/xiaoming-liu/stairway-plot-v2) on the
folded site frequency spectrum, part of the manuscript on the demographic history
of *P. papillosa* across the eastern Pacific.

## Contents

| File | Description |
|------|-------------|
| `stairway_workflow.md` | Full step-by-step workflow (easySFS → blueprint → run → plot) |
| `plot_stairway_overlay.R` | R script producing the four-population overlay figure |
| `*_4plate.blueprint` | Stairway blueprint (run parameters) for each population |
| `*__proj_*__final.summary` | Stairway output (Ne through time) for each population |
| `*.blueprint.plot.sh` | Auto-generated run scripts (produced by Stairbuilder) |

## Quick start

1. Follow `stairway_workflow.md` to generate the SFS and run Stairway Plot, or
   inspect the deposited `.blueprint` and `.final.summary` files directly.
2. Reproduce the overlay figure:

   ```bash
   Rscript plot_stairway_overlay.R
   ```

   (writes `Phymactis_stairway_overlay.pdf` and a 600-dpi `.png`)

## Key parameters

Projections (haploid *nseq*): Blue = 22, Chile = 72, MexSal = 96, Peru = 114.
Sequence length *L* = 44,757,489 bp; mutation rate = 4.38 × 10⁻⁸ per site per
generation (Prada et al. 2016); generation time = 1 year; folded SFS; 200
replicates; 67% training / 33% validation.

See `stairway_workflow.md` for full details and caveats.

