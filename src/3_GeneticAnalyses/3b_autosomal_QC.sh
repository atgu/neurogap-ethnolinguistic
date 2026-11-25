#!/bin/bash

# Autosomal (1)sample & variant QC and (2) LD pruning 
# Author: Mary T. Yohannes
# Run inside a VM  

# 1a) Sample QC
plink2 --bfile /home/myohanne/mount-folder/glimpse2/plink/NeuroGAP_impted_final_INFO0.8_rsIDs --remove /home/myohanne/mount-folder/mary/ethnolinguistic/temp_files/qc_dup_ximp_nopheno_samples_to_remove_imputed_fam_id.txt --mind 0.01 --make-just-fam --out sample_qced

# 1b) Variant QC 
plink2 --bfile /home/myohanne/mount-folder/glimpse2/plink/NeuroGAP_impted_final_INFO0.8_rsIDs --keep sample_qced.fam --maf 0.005 --hwe 1e-6 --geno 0.01 --rm-dup force-first list --write-snplist --out sample_and_variant_qced

# 2a) LD pruning (frist round) 
plink2 --bfile /home/myohanne/mount-folder/glimpse2/plink/NeuroGAP_impted_final_INFO0.8_rsIDs --keep sample_qced.fam --extract sample_and_variant_qced.snplist --rm-dup force-first list --indep-pairwise 200 100 0.2 --out qced_and_ld_pruned

# 2a-1) Generate PLINK files 
plink2 --bfile /home/myohanne/mount-folder/glimpse2/plink/NeuroGAP_impted_final_INFO0.8_rsIDs --keep sample_qced.fam --extract qced_and_ld_pruned.prune.in --rm-dup force-first list --make-bed --out autosomes_qced_and_ld_pruned

# 2b) Re-prune because the number of variants is too large for PCA - LD pruning (second round)
plink2 --bfile /home/myohanne/mount-folder/mary/neurogap_imputed/qced_data/autosomes_qced_and_ld_pruned --indep-pairwise 200 100 0.1 --out ld_pruned_twice

# 2b-1) Generate PLINK files:
plink2 --bfile /home/myohanne/mount-folder/mary/neurogap_imputed/qced_data/autosomes_qced_and_ld_pruned --extract ld_pruned_twice.prune.in --make-bed --out autosomes_qced_and_ld_pruned_twice


