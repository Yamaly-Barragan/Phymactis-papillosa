#!/usr/bin/env bash

# 1. Filter sites present in at least 60% of individuals
vcftools \
  --gzvcf phymactis_all_redgreenblue_renamed_rm5_snps_biallelic.vcf.gz \
  --max-missing 0.6 \
  --recode \
  --recode-INFO-all \
  --stdout \
  | bgzip -c > phymactis_all_redgreenblue_renamed_rm5_snps_biallelic_miss60.vcf.gz

bcftools index phymactis_all_redgreenblue_renamed_rm5_snps_biallelic_miss60.vcf.gz

# 2. Convert the filtered VCF to PLINK format
plink \
  --vcf phymactis_all_redgreenblue_renamed_rm5_snps_biallelic_miss60.vcf.gz \
  --allow-extra-chr \
  --double-id \
  --make-bed \
  --out treemix_miss60

# 3. Perform LD pruning
plink \
  --bfile treemix_miss60 \
  --allow-extra-chr \
  --indep-pairwise 50 10 0.2 \
  --out treemix_miss60

# 4. Create the LD-pruned VCF
plink \
  --bfile treemix_miss60 \
  --allow-extra-chr \
  --extract treemix_miss60.prune.in \
  --recode vcf bgz \
  --out treemix_miss60_LDpruned

bcftools index treemix_miss60_LDpruned.vcf.gz

# 5. Create the final LD-pruned PLINK dataset
plink \
  --vcf treemix_miss60_LDpruned.vcf.gz \
  --allow-extra-chr \
  --double-id \
  --make-bed \
  --out treemix_manual

# 6. Match population assignments to the PLINK FID_IID sample names
awk '{print $1"_"$1"\t"$1"_"$1"\t"$2}' \
  treemix_pops_file_all_redgreenblue.txt \
  > treemix_pops_file_all_redgreenblue_FIXED.clust

# 7. Calculate allele frequencies by population
plink \
  --bfile treemix_manual \
  --freq \
  --missing \
  --within treemix_pops_file_all_redgreenblue_FIXED.clust \
  --allow-extra-chr \
  --out treemix_manual

# 8. Convert allele frequencies to TreeMix format
python plink2treemix.py treemix_manual.frq.strat \
  > treemix_manual.treemix.frq

gzip treemix_manual.treemix.frq

# 9. Fit the rooted model without migration
treemix \
  -i treemix_manual.treemix.frq.gz \
  -o treemix_manual_blue_m0 \
  -k 500 \
  -root Blue

# 10. Fit rooted models with one to five migration edges
for m in {1..5}
do
  treemix \
    -i treemix_manual.treemix.frq.gz \
    -o treemix_manual_blue_m${m} \
    -m $m \
    -k 500 \
    -root Blue
done

# 11. Repeat the selected model using the recorded random seeds
while read -r output_prefix seed_entry
do
  seed=${seed_entry#seed=}

  treemix \
    -i treemix_manual.treemix.frq.gz \
    -o "$output_prefix" \
    -m 1 \
    -k 500 \
    -root Blue \
    -seed "$seed"
done < seeds_used.txt

# 12. Generate 100 block-bootstrap replicates
for i in {1..100}
do
  treemix \
    -i treemix_manual.treemix.frq.gz \
    -o treemix_manual_blue_m1_boot${i} \
    -bootstrap \
    -m 1 \
    -k 500 \
    -root Blue
done
