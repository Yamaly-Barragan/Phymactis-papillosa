#!/usr/bin/env bash
################################################################################
# run_caster.sh
#
# Species tree inference for Phymactis papillosa using CASTER (Zhang et al. 2025).
# Both CASTER-site (MSC + F84) and CASTER-pair (MSC + LM) are run independently
# so the two site-pattern models can be compared.
#
# INPUT:
#   phymactis_rm8_noHybrids.vcf.gz            filtered VCF, three admixed
#                                             El Salvador individuals removed
#                                             (S-BaG1, S-BaRG1, S-BaRG2)
#   phymactis_..._rm8_popfile.txt             tab-delimited individual -> population map
#                                             (Blue, Mex_Sal, Peru, Chile, Outgroup)
#
# OUTPUT:
#   rm8_noHybrids.tre        CASTER-site species tree
#   rm8_noHybrids_pair.tre   CASTER-pair species tree
#   *.log                    run logs (stderr)
#
# The tree is rooted on the outgroup Phymactis sanctaehelenae, labelled
# "Outgroup" in the population map.
#
# USAGE: bash run_caster.sh
#        (assumes caster-site and caster-pair are on your PATH; edit CASTER_BIN
#         below if they are installed elsewhere)
################################################################################

set -euo pipefail

# ── Configuration ─────────────────────────────────────────────────────────────
CASTER_BIN=""                       # e.g. "$HOME/miniconda3/bin/"  (leave empty if on PATH)
VCF="phymactis_rm8_noHybrids.vcf.gz"
POPMAP="phymactis_all_alloutgroups_renamed_rm8_popfile.txt"
FASTA="phymactis_rm8_noHybrids.min4.fasta"
PREFIX="rm8_noHybrids"
THREADS=4

# ── Step 1: convert VCF to FASTA alignment ────────────────────────────────────
# vcf2phylip writes one IUPAC-coded sequence per individual (heterozygous sites
# are represented with ambiguity codes rather than being arbitrarily phased).
# --min-samples-locus 4 requires each locus to be present in >= 4 individuals.
python vcf2phylip.py \
  -i "${VCF}" \
  --fasta \
  --min-samples-locus 4 \
  -o "${PREFIX}_caster"

# ── Step 2: CASTER-site (MSC + F84 substitution model) ────────────────────────
${CASTER_BIN}caster-site \
  -a "${POPMAP}" \
  --root Outgroup \
  -t ${THREADS} \
  -o "${PREFIX}.tre" \
  "${FASTA}" \
  2> "${PREFIX}.log"

# ── Step 3: CASTER-pair (MSC + LM model, uses pairs of sites) ─────────────────
${CASTER_BIN}caster-pair \
  -a "${POPMAP}" \
  --root Outgroup \
  -t ${THREADS} \
  -o "${PREFIX}_pair.tre" \
  "${FASTA}" \
  2> "${PREFIX}_pair.log"

echo "Done. CASTER-site tree: ${PREFIX}.tre ; CASTER-pair tree: ${PREFIX}_pair.tre"
