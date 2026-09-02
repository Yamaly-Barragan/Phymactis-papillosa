# CASTER species tree inference — *Phymactis papillosa*

Species tree estimation under the multi-species coalescent using
[CASTER](https://github.com/chaoszhang/ASTER) (Zhang et al. 2025). CASTER infers
a species tree directly from genome-wide alignments using site patterns, without
requiring pre-computed gene trees, and accommodates incomplete lineage sorting.

Run script: `run_caster.sh`

## Software
- [vcf2phylip v1.9](https://github.com/edgardomortiz/vcf2phylip) (Ortiz 2019)
- CASTER (`caster-site` and `caster-pair`), from the ASTER package

## Input data

| File | Description |
|------|-------------|
| `phymactis_rm8_noHybrids.vcf.gz` | Filtered biallelic SNP VCF with the three admixed El Salvador individuals (S-BaG1, S-BaRG1, S-BaRG2) removed |
| `phymactis_all_alloutgroups_renamed_rm8_popfile.txt` | Tab-delimited individual → population map (Blue, Mex_Sal, Peru, Chile, Outgroup) |

The three admixed individuals are excluded here because their admixed genomic
backgrounds violate the assumptions of the multi-species coalescent model. (They
are retained for the Dsuite analyses, where the aim is to maximise the
introgression signal — see `../dsuite/`.)

Final dataset: 338 individuals — Blue (47), Mex_Sal (87), Peru (109), Chile (94),
plus one outgroup individual (*Phymactis sanctaehelenae*).

## Step 1 — VCF to FASTA

```bash
python vcf2phylip.py -i phymactis_rm8_noHybrids.vcf.gz \
  --fasta --min-samples-locus 4 -o rm8_noHybrids_caster
```

Produces `phymactis_rm8_noHybrids.min4.fasta`: one IUPAC-coded sequence per
individual, so heterozygous sites are represented with standard ambiguity codes
rather than arbitrary phasing. `--min-samples-locus 4` requires each locus to be
present in at least four individuals.

## Step 2 — CASTER-site and CASTER-pair

Both modules are run independently on the same alignment so that the topology can
be cross-validated under two different site-pattern models: CASTER-site uses
MSC + F84 (accommodating mutation-rate heterogeneity across sites and lineages),
CASTER-pair uses MSC + LM (operating on pairs of sites).

```bash
caster-site -a POPMAP --root Outgroup -t 4 -o rm8_noHybrids.tre      ALIGNMENT 2> rm8_noHybrids.log
caster-pair -a POPMAP --root Outgroup -t 4 -o rm8_noHybrids_pair.tre ALIGNMENT 2> rm8_noHybrids_pair.log
```

Both are rooted on the outgroup *P. sanctaehelenae* (labelled `Outgroup` in the
population map) and run with 4 threads.

## Results

CASTER-pair recovered the better-resolved topology:

```
(Outgroup,(Blue,(Mex_Sal,(Chile,Peru))))
```

placing Blue as the most basal ingroup lineage, with Chile and Peru as sisters
(local bootstrap = 100) and moderate support at the node joining Mex_Sal to the
Chile–Peru clade (87.9).

CASTER-site recovered a concordant but less resolved topology; the internal
branch separating Blue from Mex_Sal was minimal, leaving that node effectively
unresolved (support 65.4 at the Mex_Sal / Chile–Peru node).

The CASTER-pair topology is used downstream as the reference tree for Dsuite
Fbranch and for the momi2 demographic models.
