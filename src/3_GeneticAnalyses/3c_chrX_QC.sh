#!/bin/bash

# X Chromosome non-PAR females (1)sample & variant QC and (2) LD pruning 
# Author: Mary T. Yohannes
# Run inside a VM  

# 1a-1) Sample QC - using Hail/Python because the imputed X Chromosome is in a matrixtable format 
python3 - <<'PYTHON' 
import hail as hl
hl.init()

# Remove samples: duplicates, sex mismatch, missing phenotype  
bge_chrX = hl.import_vcf("/home/myohanne/mount-folder/glimpse2/INFO0.8_filtered/neurogap_final_merged_chrXnonPAR_females_INFO0.8.vcf.gz", force_bgz = True, reference_genome='GRCh38')
samples_to_remove_ht = hl.import_table("/home/myohanne/mount-folder/mary/ethnolinguistic/temp_files/qc_dup_ximp_nopheno_samples_to_remove_toni_mt_id.txt", no_header = True)
samples_to_remove = hl.literal(samples_to_remove_ht.f0.collect())
bge_chrX_filtered = bge_chrX.filter_cols(~samples_to_remove.contains(bge_chrX['s']))
bge_chrX_filtered = bge_chrX_filtered.filter_rows(hl.agg.any(bge_chrX_filtered.GT.is_non_ref()))

# Annotate additional IDs for later use 
id_matcher = hl.import_table("/home/myohanne/mount-folder/mary/ethnolinguistic/temp_files/imputed_fam_and_Toni_mt_id_match.txt",key = "toni_mt_id")
bge_chrX_annotated = bge_chrX_filtered.annotate_cols(imputed_fam_id = id_matcher[bge_chrX_filtered.s].imputed_fam_id)
bge_chrX_annotated.aggregate_cols(hl.agg.count_where(hl.is_missing(bge_chrX_annotated.imputed_fam_id))) # sanity check should print 0 
hl.export_plink(bge_chrX_annotated, output="/home/myohanne/ethnolinguistic/chrX/chrX_samples_removed", ind_id=bge_chrX_annotated.imputed_fam_id, varid=bge_chrX_annotated.rsid)

PYTHON

# 1a-2) Additional sample QC
plink2 --bfile chrX_samples_removed --mind 0.01 --make-just-fam --out sample_qced

# 1b) Variant QC 
plink2 --bfile chrX_samples_removed --keep sample_qced.fam --maf 0.005 --hwe 1e-6 --geno 0.01 --rm-dup force-first list --write-snplist --out sample_and_variant_qced

# 2a) LD pruning 
plink2 --bfile chrX_samples_removed --keep sample_qced.fam --extract sample_and_variant_qced.snplist --rm-dup force-first list --indep-pairwise 200 100 0.2 --out qced_and_ld_pruned

# 2a-1) Generate PLINK files 
plink2 --bfile chrX_samples_removed --keep sample_qced.fam --extract qced_and_ld_pruned.prune.in --make-bed --out chrX_qced_and_ld_pruned


