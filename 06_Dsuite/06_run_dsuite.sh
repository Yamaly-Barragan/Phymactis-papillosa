#!/usr/bin/env bash
################################################################################
# run_dsuite.sh
#
# Tests for introgression among Phymactis populations using the ABBA-BABA
# (D-statistic / f-statistic) framework implemented in Dsuite v0.5
# (Malinsky et al. 2021). Three modules are run: Dtrios, Dinvestigate, Fbranch.
#
# INPUT:
#   phymactis_all_alloutgroups_renamed_rm5.vcf.gz   VCF retaining ALL individuals,
#                                                   including the three admixed
#                                                   El Salvador individuals
#   phymactis_rm5_popfile_tab.txt                   tab-delimited SETS file
#                                                   (individual -> population;
#                                                    outgroup labelled "Outgroup")
#   rm8_noHybrids_caster.nwk                        CASTER-pair reference topology
#   trios_*.txt                                     one trio (P1 P2 P3) per file
#                                                   for Dinvestigate
#
# NOTE: unlike the CASTER analysis, the three admixed El Salvador individuals are
# RETAINED here, to maximise the introgression signal available for detection.
#
# USAGE: bash run_dsuite.sh
#        (assumes Dsuite is on your PATH; edit DSUITE below if installed elsewhere)
################################################################################

set -euo pipefail

# ── Configuration ─────────────────────────────────────────────────────────────
DSUITE="Dsuite"                                              # or full path to the Dsuite binary
VCF="phymactis_all_alloutgroups_renamed_rm5.vcf.gz"
SETS="phymactis_rm5_popfile_tab.txt"
TREE="rm8_noHybrids_caster.nwk"
PREFIX="rm5_withHybrids"

# ── Step 0: write the reference topology (CASTER-pair, rooted on the outgroup) ─
echo "((Blue,((Chile,Peru),Mex_Sal)),Outgroup);" > "${TREE}"

# ── Step 1: Dtrios ────────────────────────────────────────────────────────────
# Computes Patterson's D, Z-scores, p-values and f4-ratios across all population
# trios consistent with the reference topology. Standard errors use a block
# jackknife. Output is used as input to Fbranch (not interpreted directly).
${DSUITE} Dtrios \
  -t "${TREE}" \
  -o "${PREFIX}_fbranch" \
  "${VCF}" \
  "${SETS}"

# ── Step 2: Dinvestigate ──────────────────────────────────────────────────────
# Sliding-window D and f_dM for specific focal trios (P1 P2 P3, one per file).
# Window size 50 SNPs, step 25 (Dsuite recommended defaults).
#
#   trios_Blue_Chile_Peru.txt              : Chile    Peru    Blue
#   trios_Blue_MexSal_Chile.txt            : Mex_Sal  Chile   Blue
#   test_trios_Blue_vs_MexSal_or_Peru.txt  : Mex_Sal  Peru    Blue
#   trios_MexSal_Chile_Peru.txt            : Chile    Peru    Mex_Sal
#
# The first three place Blue as P3; the fourth places Mex_Sal as P3 to test for
# gene flow between northern and southern populations independently of Blue.

for TRIO in trios_Blue_Chile_Peru.txt \
            trios_Blue_MexSal_Chile.txt \
            test_trios_Blue_vs_MexSal_or_Peru.txt \
            trios_MexSal_Chile_Peru.txt
do
  ${DSUITE} Dinvestigate \
    -w 50,25 \
    -n "${PREFIX}" \
    "${VCF}" \
    "${SETS}" \
    "${TRIO}"
done

# ── Step 3: Fbranch ───────────────────────────────────────────────────────────
# Distributes the f4-ratio statistics from Dtrios across branches of the
# reference topology, giving branch-specific f_b values.
${DSUITE} Fbranch \
  "${TREE}" \
  "${PREFIX}_fbranch_tree.txt" \
  > "${PREFIX}_fbranch_output.txt"

# ── Step 4: clean the CASTER-pair tree for plotting ───────────────────────────
# Dsuite's Fbranch/dtools plotting does not parse bootstrap support annotations
# in the Newick string, so strip the two support values (100 and 87.9) from the
# CASTER-pair tree before plotting.
sed 's/)100/)/g; s/)87.9/)/g' ../caster/rm8_noHybrids_pair.tre > rm8_noHybrids_pair_clean.tre

# ── Step 5: plot the Fbranch matrix ───────────────────────────────────────────
# NOTE: this uses dtools_modified.py (included in this folder), a version of
# Dsuite's stock dtools.py with PLOTTING-ONLY edits (the f_b calculation is
# unchanged): heatmap rows restricted to leaf tips, corrected tree/heatmap
# alignment, hidden internal-node labels, and larger figure size / cleaner
# colorbar for readability.
python dtools_modified.py \
  "${PREFIX}_fbranch_output.txt" \
  rm8_noHybrids_pair_clean.tre \
  --outgroup Outgroup \
  --dpi 200 \
  -n "${PREFIX}_fbranch"

echo "Done."
