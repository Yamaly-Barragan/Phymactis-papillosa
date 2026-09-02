#!/bin/bash
# ============================================================
# RELATEDNESS2 ANALYSIS PIPELINE
# Runs relatedness2 on:
#   (1) All individuals
#   (2) Blue individuals only          (Species 1)
#   (3) Non-Blue individuals only      (Species 2: Chile, Mex_Sal, Peru)
#       → results annotated with Red / Green / Mixed morph info
#          and locality prefix, so same-site pairs are flagged
#
# VCF:     phymactis_all_redgreenblue_renamed_rm5.vcf
# POPFILE: phymactis_all_redgreenblue_renamed_rm5_popfile.txt
# ============================================================

# --- UPDATE PATH IF NEEDED ---
# Set this to the directory containing the VCF, popfile, and
# inspect_relatedness_by_meta.py
WORKDIR="."

# --- FIXED VARIABLES ---
VCF="phymactis_all_redgreenblue_renamed_rm5.vcf"
POPFILE="phymactis_all_redgreenblue_renamed_rm5_popfile.txt"

cd $WORKDIR || { echo "ERROR: Cannot cd to $WORKDIR"; exit 1; }

# Make sure the Python inspection script is present
if [ ! -f "inspect_relatedness_by_meta.py" ]; then
    echo "ERROR: inspect_relatedness_by_meta.py not found in $WORKDIR"
    echo "       Please copy inspect_relatedness_by_meta.py here first."
    exit 1
fi

# ============================================================
# STEP 1: Auto-generate keep lists from popfile
# ============================================================
echo "Generating keep lists from popfile..."

# All individuals
awk '{print $1}' $POPFILE > keep_all.txt

# Blue only (Species 1)
awk '$2 == "Blue" {print $1}' $POPFILE > keep_blue.txt

# Non-Blue only (Species 2: Chile + Mex_Sal + Peru = Red & Green morphs)
awk '$2 != "Blue" {print $1}' $POPFILE > keep_nonblue.txt

echo "  All individuals:     $(wc -l < keep_all.txt)"
echo "  Blue only:           $(wc -l < keep_blue.txt)"
echo "  Non-Blue only:       $(wc -l < keep_nonblue.txt)"
echo ""

# ============================================================
# STEP 2: Helper function
# ============================================================

run_relatedness () {
    local LABEL=$1        # e.g. "all", "blue", "nonblue"
    local KEEPFILE=$2     # e.g. keep_all.txt
    local OUTPREFIX="relatedness2_${LABEL}"

    echo "=============================================="
    echo " Running relatedness2: ${LABEL}"
    echo "=============================================="

    vcftools --vcf $VCF \
        --keep $KEEPFILE \
        --relatedness2 \
        --out $OUTPREFIX

    echo ""

    # ── Strict: any positive phi (0 < phi < 0.5) ──
    echo "=== [${LABEL}] Strict relatives (0 < phi < 0.5) ==="
    awk 'NR>1 && $1 != $2 && $7 > 0 && $7 < 0.5 {count++} \
         END {print count+0 " pairs"}' \
        ${OUTPREFIX}.relatedness2

    awk 'NR>1 && $1 != $2 && $7 > 0 && $7 < 0.5' \
        ${OUTPREFIX}.relatedness2 > ${OUTPREFIX}_positive_pairs.tsv

    # ── Less strict: phi > 0.125 ──
    echo ""
    echo "=== [${LABEL}] 2nd-degree+ relatives (0.125 < phi < 0.5) ==="
    awk 'NR>1 && $1 != $2 && $7 > 0.125 && $7 < 0.5 {count++} \
         END {print count+0 " pairs"}' \
        ${OUTPREFIX}.relatedness2

    awk 'NR>1 && $1 != $2 && $7 > 0.125 && $7 < 0.5' \
        ${OUTPREFIX}.relatedness2 > ${OUTPREFIX}_positive_pairs0.125.tsv

    # ── 1st-degree: phi > 0.25 ──
    echo ""
    echo "=== [${LABEL}] 1st-degree relatives (0.25 < phi < 0.5) ==="
    awk 'NR>1 && $1 != $2 && $7 > 0.25 && $7 < 0.5 {count++} \
         END {print count+0 " pairs"}' \
        ${OUTPREFIX}.relatedness2

    awk 'NR>1 && $1 != $2 && $7 > 0.25 && $7 < 0.5' \
        ${OUTPREFIX}.relatedness2 > ${OUTPREFIX}_positive_pairs0.25.tsv

    # ── Near-clonal / duplicate-range: 0.45 < phi < 0.5 ──
    # NOTE: on the KING-robust scale, phi ~ 0.5 indicates genetically
    # identical individuals (duplicates/clones). Values in 0.45-0.5
    # approach that threshold without reaching it (see manuscript).
    echo ""
    echo "=== [${LABEL}] Near-clonal / duplicate-range (0.45 < phi < 0.5) ==="
    awk 'NR>1 && $1 != $2 && $7 > 0.45 && $7 < 0.5 {count++} \
         END {print count+0 " pairs"}' \
        ${OUTPREFIX}.relatedness2

    awk 'NR>1 && $1 != $2 && $7 > 0.45 && $7 < 0.5' \
        ${OUTPREFIX}.relatedness2 > ${OUTPREFIX}_positive_pairs0.45.tsv

    # ── Cross-reference with population metadata + morph + location ──
    echo ""
    echo "Running population/morph/location inspection for: ${LABEL}..."
    python3 inspect_relatedness_by_meta.py \
        --relatedness ${OUTPREFIX}.relatedness2 \
        --popfile $POPFILE \
        --label $LABEL \
        --phi_min 0.0 \
        --phi_max 0.5

    echo ""
    echo "Output files for [${LABEL}]:"
    echo "  ${OUTPREFIX}.relatedness2                        (raw vcftools output)"
    echo "  ${OUTPREFIX}_positive_pairs.tsv                 (phi > 0)"
    echo "  ${OUTPREFIX}_positive_pairs0.125.tsv            (phi > 0.125)"
    echo "  ${OUTPREFIX}_positive_pairs0.25.tsv             (phi > 0.25)"
    echo "  ${OUTPREFIX}_positive_pairs0.45.tsv             (phi > 0.45, near-clonal/duplicate-range)"
    echo "  relatedness2_${LABEL}_annotated.tsv             (all pairs, with morph + loc columns)"
    echo "  relatedness2_${LABEL}_morph_Red_x_Red.tsv       (Red × Red pairs, if any)"
    echo "  relatedness2_${LABEL}_morph_Green_x_Green.tsv   (Green × Green pairs, if any)"
    echo "  relatedness2_${LABEL}_morph_Red_x_Green.tsv     (Red × Green pairs, if any)"
    echo "  relatedness2_${LABEL}_same_location.tsv         (same-site pairs)"
    echo ""
}

# ============================================================
# STEP 3: Execute the three runs
# ============================================================

run_relatedness "all"     keep_all.txt
run_relatedness "blue"    keep_blue.txt
run_relatedness "nonblue" keep_nonblue.txt

echo "=============================================="
echo " ALL RUNS COMPLETE"
echo "=============================================="
echo ""
echo "Key annotated output columns (in *_annotated.tsv files):"
echo "  INDV1, INDV2     — sample IDs"
echo "  PHI_HAT          — kinship coefficient (vcftools relatedness2)"
echo "  POP1, POP2       — country/population from popfile (Chile, Mex_Sal, Peru, Blue)"
echo "  MORPH1, MORPH2   — color morph inferred from sample name (Red, Green, Blue, Mixed/RG)"
echo "  MORPH_PAIR       — e.g. 'Red × Green' or 'Green × Green'"
echo "  SAME_MORPH       — TRUE if both individuals share the same morph"
echo "  LOC1, LOC2       — site prefix inferred from sample name (e.g. Ar, Mo, Fr, Iq, Ta)"
echo "  SAME_LOCATION    — TRUE if LOC1 == LOC2 (same collection site)"
echo "  SAME_COUNTRY     — TRUE if POP1 == POP2 (same country/population label)"
