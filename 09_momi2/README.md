# Demographic inference and model comparison (momi2)

This folder contains the notebooks used to construct the joint site frequency spectrum (SFS), perform demographic inference, and compare the isolation and migration models presented in the manuscript.

**Input:**

* Filtered biallelic SNP dataset (VCF)
* Sample-to-population assignment file
* BED file containing the retained SNP positions
* Projected joint SFS

**Output:**

* Projected four-population folded joint SFS
* Maximum-likelihood parameter estimates
* Isolation and bidirectional migration models
* Log-likelihood and AIC model comparisons
* Estimated migration proportions
* Demographic-model plots

### Data files

The following files are required to reproduce the analyses:

* `phymactis_all_redgreenblue_renamed_rm5_snps_biallelic_miss50.vcf.gz`
* `phymactis_all_redgreenblue_renamed_rm5_snps_biallelic_miss50.vcf.gz.tbi`
* `phymactis_all_redgreenblue_renamed_rm5_snps_biallelic_miss50.bed`
* `pops_file_all.txt`
* `phymactis_all_sfs_75k_15ind_proj.pkl`

The VCF, index, BED, and projected SFS files will be available through the associated data repository. Place these files in this directory before running the notebooks.

### Notebook order

1. `09_00_SFS_preparation.ipynb`
2. `09_01_reference_Ne_selection.ipynb`
3. `09_02_model1_isolation.ipynb`
4. `09_03_model2_Blue_MexSal.ipynb`
5. `09_04_model3_Blue_Peru.ipynb`
6. `09_05_model4_Blue_Chile.ipynb`
7. `09_06_model5_MexSal_Peru.ipynb`
8. `09_07_model6_MexSal_Chile.ipynb`
9. `09_08_model7_Peru_Chile.ipynb`

Models 2–7 can be run independently after the projected SFS has been generated or placed in this directory.

### Software requirements

* Python
* Jupyter Notebook
* momi2
* pandas
* Matplotlib
* bgzip
* tabix
* Git
* wget

The SFS projection preview was performed using [easySFS](https://github.com/isaacovercast/easySFS). The BED file was generated using [vcf2bed.py](https://github.com/isaacovercast/lab-notebooks/tree/master/vcf2bed). Both tools are downloaded by `09_00_SFS_preparation.ipynb`.
