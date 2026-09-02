#!/usr/bin/env python3
"""
inspect_relatedness_by_meta.py

Cross-references vcftools --relatedness2 output with population metadata
to annotate related pairs with:
  - Country/population (from popfile)
  - Color morph (R=Red, G/V=Green, A/B=Blue, RG=Mixed, inferred from sample name)
  - Location prefix (inferred from sample name, e.g. Ar=Arica, Mo=Mollendo, etc.)
  - Same-location and same-morph flags

Usage:
    python inspect_relatedness_by_meta.py \\
        --relatedness relatedness2_nonblue.relatedness2 \\
        --popfile phymactis_all_redgreenblue_renamed_rm5_popfile.txt \\
        --label nonblue \\
        [--phi_min 0.0625] [--phi_max 0.5]
"""

import argparse
import csv
import re
import sys
from collections import defaultdict


# ──────────────────────────────────────────────────────────────
# COLOR MORPH EXTRACTION
# ──────────────────────────────────────────────────────────────

def extract_color_morph(sample_id):
    """
    Infer color morph from sample name.

    Full colour key (confirmed by PI):
      R          -> Red
      RG         -> Red  (NOT mixed — RG is a red morph)
      G          -> Green
      V          -> Green (Verde)
      Gl         -> Green (light green)
      Gd         -> Green (dark green)
      A          -> Blue  (Azul)
      B          -> Blue

    Case-sensitive — colour codes are uppercase or Title-case (Gl, Gd).
    Longer codes (RG, Gl, Gd) are checked before single-char codes.
    """
    s = sample_id
    s_norm = re.sub(r'[-]', '_', s)
    stripped = re.sub(r'^[PMS][_]', '', s_norm)

    m = re.match(r'^([A-Za-z]+?)(RG|Gl|Gd|[RGVAB])(\d)', stripped)
    if m:
        code = m.group(2)
        if code in ('R', 'RG'):              return 'Red'
        if code in ('G', 'V', 'Gl', 'Gd'):  return 'Green'
        if code in ('A', 'B'):               return 'Blue'

    if re.search(r'Gl\d', s): return 'Green'
    if re.search(r'Gd\d', s): return 'Green'
    if re.search(r'RG\d', s): return 'Red'
    m2 = re.search(r'([RGVAB])(\d+)$', s)
    if m2:
        c = m2.group(1)
        if c == 'R':         return 'Red'
        if c in ('G', 'V'):  return 'Green'
        if c in ('A', 'B'):  return 'Blue'

    return 'Unknown'


def extract_location_prefix(sample_id):
    """
    Extract site/locality code from sample name.

    Colour modifiers Gl (light) and Gd (dark) are NOT part of the location.
    RG is a colour code, not a location suffix.

    Examples:
      P_SaGl1  -> Sa    P_SaGd2  -> Sa    P_ChGl1 -> Ch
      P_ChRG1  -> Ch    ArR15    -> Ar     S_UnG1  -> Un
    """
    s = sample_id
    s_norm = re.sub(r'[-]', '_', s)
    stripped = re.sub(r'^[PMS][_]', '', s_norm)

    m = re.match(r'^([A-Za-z]+?)(RG|Gl|Gd|[RGVAB])(\d)', stripped)
    if m:
        return m.group(1)

    m2 = re.match(r'^([A-Za-z]+)', stripped)
    if m2:
        loc = m2.group(1)
        if len(loc) > 1 and loc[-1].upper() in 'RGVAB':
            loc = loc[:-1]
        return loc
    return 'Unknown'


def load_popfile(path):
    """Returns dict: sample_id → population_label"""
    pop = {}
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) >= 2:
                pop[parts[0]] = parts[1]
    return pop


# ──────────────────────────────────────────────────────────────
# LOAD RELATEDNESS2
# ──────────────────────────────────────────────────────────────

def load_relatedness2(path):
    """
    Parse vcftools relatedness2 output.
    Columns: INDV1 INDV2 N_AaAa N_AAaa N_AaAA N_AAAAa PHI_HAT
    Returns list of dicts.
    """
    rows = []
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        for row in reader:
            try:
                phi = float(row.get('RELATEDNESS_PHI', row.get('PHI_HAT')))
            except (ValueError, KeyError):
                phi = None
            rows.append({
                'indv1': row['INDV1'],
                'indv2': row['INDV2'],
                'phi':   phi,
                'raw':   row
            })
    return rows


# ──────────────────────────────────────────────────────────────
# ANNOTATE AND FILTER
# ──────────────────────────────────────────────────────────────

def annotate_pair(pair, pop_lookup):
    i1, i2 = pair['indv1'], pair['indv2']

    pop1 = pop_lookup.get(i1, 'Unknown')
    pop2 = pop_lookup.get(i2, 'Unknown')

    morph1 = extract_color_morph(i1)
    morph2 = extract_color_morph(i2)

    loc1 = extract_location_prefix(i1)
    loc2 = extract_location_prefix(i2)

    morph_pair = f"{morph1} × {morph2}"
    same_morph = morph1 == morph2 and morph1 not in ('Unknown', 'Mixed/RG')

    same_country = pop1 == pop2
    same_location = loc1.upper() == loc2.upper()

    return {
        'INDV1':        i1,
        'INDV2':        i2,
        'PHI_HAT': pair['phi'],
        'POP1':         pop1,
        'POP2':         pop2,
        'MORPH1':       morph1,
        'MORPH2':       morph2,
        'MORPH_PAIR':   morph_pair,
        'SAME_MORPH':   same_morph,
        'LOC1':         loc1,
        'LOC2':         loc2,
        'SAME_COUNTRY': same_country,
        'SAME_LOCATION': same_location,
    }


# ──────────────────────────────────────────────────────────────
# WRITE OUTPUT
# ──────────────────────────────────────────────────────────────

def write_annotated_table(rows, outpath):
    if not rows:
        print(f"  (no rows to write → {outpath})")
        return
    fieldnames = [
        'INDV1','INDV2','PHI_HAT',
        'POP1','POP2',
        'MORPH1','MORPH2','MORPH_PAIR','SAME_MORPH',
        'LOC1','LOC2','SAME_LOCATION','SAME_COUNTRY'
    ]
    with open(outpath, 'w', newline='') as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter='\t',
                                extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    print(f"  Written: {outpath}  ({len(rows)} pairs)")


def print_summary(label, annotated, phi_thresholds):
    print(f"\n{'='*60}")
    print(f" SUMMARY: {label}")
    print(f"{'='*60}")

    for lo, hi, tag in phi_thresholds:
        subset = [r for r in annotated
                  if r['PHI_HAT'] is not None
                  and r['PHI_HAT'] > lo and r['PHI_HAT'] < hi]
        if not subset:
            print(f"\n  [{tag}] phi ({lo}, {hi}): 0 pairs")
            continue

        print(f"\n  [{tag}] phi ({lo}, {hi}): {len(subset)} pairs")

        # Morph pair breakdown
        morph_counts = defaultdict(int)
        for r in subset:
            morph_counts[r['MORPH_PAIR']] += 1
        print("    Morph-pair breakdown:")
        for mp, cnt in sorted(morph_counts.items(), key=lambda x: -x[1]):
            print(f"      {mp:30s}  {cnt}")

        # Same-location
        same_loc = sum(1 for r in subset if r['SAME_LOCATION'])
        print(f"    Same location (prefix match): {same_loc} / {len(subset)}")

        # Same-country
        same_cty = sum(1 for r in subset if r['SAME_COUNTRY'])
        print(f"    Same country/population:      {same_cty} / {len(subset)}")


# ──────────────────────────────────────────────────────────────
# MAIN
# ──────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--relatedness', required=True,
                        help='Path to .relatedness2 file from vcftools')
    parser.add_argument('--popfile',     required=True,
                        help='Two-column popfile (sample_id  population)')
    parser.add_argument('--label',       default='run',
                        help='Label for output files (default: run)')
    parser.add_argument('--phi_min',     type=float, default=0.0,
                        help='Lower bound on PHI_HAT to include (default: 0.0)')
    parser.add_argument('--phi_max',     type=float, default=0.5,
                        help='Upper bound on PHI_HAT to include (default: 0.5)')
    args = parser.parse_args()

    print(f"\nLoading popfile: {args.popfile}")
    pop_lookup = load_popfile(args.popfile)
    print(f"  {len(pop_lookup)} individuals loaded")

    print(f"Loading relatedness2: {args.relatedness}")
    pairs = load_relatedness2(args.relatedness)
    print(f"  {len(pairs)} total pairs in file")

    # Keep only upper triangle (INDV1 != INDV2) within phi range
    pairs = [p for p in pairs
             if p['indv1'] != p['indv2']
             and p['phi'] is not None
             and p['phi'] > args.phi_min
             and p['phi'] < args.phi_max]
    print(f"  {len(pairs)} pairs after filtering (phi ∈ ({args.phi_min}, {args.phi_max}), self-pairs removed)")

    # Annotate
    annotated = [annotate_pair(p, pop_lookup) for p in pairs]
    # Sort by phi descending
    annotated.sort(key=lambda x: x['PHI_HAT'], reverse=True)

    # ── Write full annotated table ──
    out_full = f"relatedness2_{args.label}_annotated.tsv"
    write_annotated_table(annotated, out_full)

    # ── Write subset tables by morph pair ──
    morph_groups = defaultdict(list)
    for r in annotated:
        morph_groups[r['MORPH_PAIR']].append(r)

    print("\n  Morph-stratified output files:")
    for mp, rows in sorted(morph_groups.items()):
        safe_mp = re.sub(r'[^A-Za-z0-9_]', '_', mp)
        outpath = f"relatedness2_{args.label}_morph_{safe_mp}.tsv"
        write_annotated_table(rows, outpath)

    # ── Write same-location pairs ──
    same_loc_rows = [r for r in annotated if r['SAME_LOCATION']]
    write_annotated_table(same_loc_rows,
                          f"relatedness2_{args.label}_same_location.tsv")

    # ── Print summary ──
    phi_thresholds = [
        (0.0,   0.5,  'any positive'),
        (0.125, 0.5,  '2nd-degree+'),
        (0.25,  0.5,  '1st-degree'),
        (0.45,  0.5,  'clones'),
    ]
    print_summary(args.label, annotated, phi_thresholds)

    print(f"\nDone.\n")


if __name__ == '__main__':
    main()
