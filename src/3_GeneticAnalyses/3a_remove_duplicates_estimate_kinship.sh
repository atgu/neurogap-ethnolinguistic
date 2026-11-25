#!/bin/bash

# (1)duplicate removal and (2)estimate relatedness kinship
# Author: Mary T. Yohannes
# Run inside a VM    

# 1a) filter variants by minor allele frequency
/home/tboltz/apps/plink --bfile NeuroGAP_impted_final_INFO0.8_rsIDs --maf 0.05 --make-bed --out NeuroGAP_impted_final_INFO0.8_rsIDs_maf0.05

# 1b) identify duplicates and make a list of samples to keep/drop from the pairs 
/home/tboltz/apps/plink2 --bfile NeuroGAP_impted_final_INFO0.8_rsIDs_maf0.05 --king-cutoff 0.355

# 1c) create a dataset with the selected samples only 
/home/tboltz/apps/plink2 --bfile NeuroGAP_impted_final_INFO0.8_rsIDs_maf0.05 --keep plink2.king.cutoff.in.id --make-bed NeuroGAP_impted_final_INFO0.8_rsIDs_maf0.05_dedup

# 1d) copy/rename files 
cp plink2.king.cutoff.in.id NeuroGAP_duplicate_filtered_sample_ids.txt
cp plink2.king.cutoff.out.id removed_duplicate_samples.txt

# 2a) identify pairs of individuals who are genetically related up to the second degree - estimate kinship
/home/tboltz/apps/king -b NeuroGAP_impted_final_INFO0.8_rsIDs_maf0.05_dedup.bed --related --degree 2

# 2b) rename file 
mv king.kin0 NeuroGAP_impted_final_INFO0.8_rsIDs_maf0.05_dedup_2nddegree_relatives_king.kin0 


