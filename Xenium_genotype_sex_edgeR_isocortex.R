library(data.table)
library(dplyr)
library(SingleCellExperiment)
library(scuttle)
library(scran)
library(tibble)
library(edgeR)

clust_annot = fread("/storage2/fs1/hwgabel/Active/mnemera/storage1_copy/RNAseq/Yao2023_mouse/Supplementary_tables/WMB-tax-20231215/cluster_annotation_full_with_colors_and_accession_20231215.csv")

#
genes_480 = fread("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv")
genes_5K = fread("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv")

#
genes_480_noNeg = genes_480[grep("ENSMUS", genes_480$EnsemblID), "EnsemblID"][[1]]
genes_5K_noNeg = genes_5K[grep("ENSMUS", genes_5K$EnsemblID), "EnsemblID"][[1]]
#genes of interest
genes_480_5K_noNeg = intersect(genes_480_noNeg, genes_5K_noNeg)


#ExpX3 45661
sce_ExpX3_adatas_45661_WT = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX3_Myt1L_45661_WT_sce.rds")
sce_ExpX3_adatas_45661_hKO  = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX3_Myt1L_45661_hKO_sce.rds")
sce_ExpX3_adatas_45661 = cbind(sce_ExpX3_adatas_45661_WT, sce_ExpX3_adatas_45661_hKO)
#subset for iso
iso_ExpX3_R1_WT_29110_10_sec01 = paste0("ExpX3_R1_WT_29110-10_sec01_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R1_WT_29110-10_sec01/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R2_WT_29110_9_sec04 = paste0("ExpX3_R2_WT_29110-9_sec04_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R2_WT_29110-9_sec04/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R3_WT_29110_17_sec06 = paste0("ExpX3_R3_WT_29110-17_sec06_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R3_WT_29110-17_sec06/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R1_Myt1L_Het_29110_16_sec02 = paste0("ExpX3_R1_Myt1L_Het_29110-16_sec02_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R1_Myt1L_Het_29110-16_sec02/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R2_Myt1L_Het_29110_12_sec03 = paste0("ExpX3_R2_Myt1L_Het_29110-12_sec03_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R2_Myt1L_Het_29110-12_sec03/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R3_Myt1L_Het_29110_18_sec05 = paste0("ExpX3_R3_Myt1L_Het_29110-18_sec05_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R3_Myt1L_Het_29110-18_sec05/ISO.csv", comment.char="#")$Cell.ID)

##counting numbers
length(iso_ExpX3_R1_WT_29110_10_sec01)
length(iso_ExpX3_R2_WT_29110_9_sec04)
length(iso_ExpX3_R3_WT_29110_17_sec06)
length(iso_ExpX3_R1_Myt1L_Het_29110_16_sec02)
length(iso_ExpX3_R2_Myt1L_Het_29110_12_sec03)
length(iso_ExpX3_R3_Myt1L_Het_29110_18_sec05)

###

iso_ExpX3_adatas_45661 = intersect(colnames(sce_ExpX3_adatas_45661),
                                       c(iso_ExpX3_R1_WT_29110_10_sec01, iso_ExpX3_R2_WT_29110_9_sec04, iso_ExpX3_R3_WT_29110_17_sec06,
                                         iso_ExpX3_R1_Myt1L_Het_29110_16_sec02, iso_ExpX3_R2_Myt1L_Het_29110_12_sec03, iso_ExpX3_R3_Myt1L_Het_29110_18_sec05))

sce_ExpX3_adatas_45661_iso = sce_ExpX3_adatas_45661[, iso_ExpX3_adatas_45661]
unique(colData(sce_ExpX3_adatas_45661_iso)$Hemibrain_name)

#ExpX3 56761
sce_ExpX3_adatas_56761_WT = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX3_Myt1L_56761_WT_sce.rds")
sce_ExpX3_adatas_56761_hKO  = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX3_Myt1L_56761_hKO_sce.rds")
sce_ExpX3_adatas_56761 = cbind(sce_ExpX3_adatas_56761_WT, sce_ExpX3_adatas_56761_hKO)


iso_ExpX3_R1_WT_29110_13_sec01 = paste0("ExpX3_R1_WT_29110-13_sec01_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R1_WT_29110-13_sec01/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R1_WT_29110_14_sec03 = paste0("ExpX3_R1_WT_29110-14_sec03_",
                                       read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R1_WT_29110-14_sec03/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R2_WT_29110_15_sec04 = paste0("ExpX3_R2_WT_29110-15_sec04_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R2_WT_29110-15_sec04/ISO.csv", comment.char="#")$Cell.ID)


iso_ExpX3_R2_Myt1L_Het_29110_11_sec02 = paste0("ExpX3_R2_Myt1L_Het_29110-11_sec02_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R2_Myt1L_Het_29110-11_sec02/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R3_Myt1L_Het_29044_3_sec05 = paste0("ExpX3_R3_Myt1L_Het_29044-3_sec05_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R3_Myt1L_Het_29044-3_sec05/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX3_R3_Myt1L_Het_29146_14_sec06 = paste0("ExpX3_R3_Myt1L_Het_29146-14_sec06_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R3_Myt1L_Het_29146-14_sec06/ISO.csv", comment.char="#")$Cell.ID)

##counting numbers
length(iso_ExpX3_R1_WT_29110_13_sec01)
length(iso_ExpX3_R1_WT_29110_14_sec03)
length(iso_ExpX3_R2_WT_29110_15_sec04)
length(iso_ExpX3_R2_Myt1L_Het_29110_11_sec02)
length(iso_ExpX3_R3_Myt1L_Het_29044_3_sec05)
length(iso_ExpX3_R3_Myt1L_Het_29146_14_sec06)
###

iso_ExpX3_adatas_56761 = intersect(colnames(sce_ExpX3_adatas_56761),
                                   c(iso_ExpX3_R1_WT_29110_13_sec01, iso_ExpX3_R1_WT_29110_14_sec03, iso_ExpX3_R2_WT_29110_15_sec04,
                                     iso_ExpX3_R2_Myt1L_Het_29110_11_sec02, iso_ExpX3_R3_Myt1L_Het_29044_3_sec05, iso_ExpX3_R3_Myt1L_Het_29146_14_sec06))


sce_ExpX3_adatas_56761_iso = sce_ExpX3_adatas_56761[, iso_ExpX3_adatas_56761]
unique(colData(sce_ExpX3_adatas_56761_iso)$Hemibrain_name)

###
#ExpX2 56662
sce_ExpX2_adatas_56662_WT = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX2_Myt1L_56662_WT_sce.rds")
sce_ExpX2_adatas_56662_hKO = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX2_Myt1L_56662_hKO_sce.rds")
sce_ExpX2_adatas_56662 = cbind(sce_ExpX2_adatas_56662_WT, sce_ExpX2_adatas_56662_hKO)

iso_ExpX2_R1_WT_29110_10_sec01 = paste0("ExpX2_R1_WT_29110-10_sec01_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX2_R1_WT_29110-10_sec01/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX2_R2_WT_29110_9_sec04 = paste0("ExpX2_R2_WT_29110-9_sec04_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX2_R2_WT_29110-9_sec04/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX2_R3_WT_29110_17_sec06 = paste0("ExpX2_R3_WT_29110-17_sec06_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX2_R3_WT_29110-17_sec06/ISO.csv", comment.char="#")$Cell.ID)


iso_ExpX2_R1_Myt1L_Het_29110_16_sec02 = paste0("ExpX2_R1_Myt1L_Het_29110-16_sec02_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX2_R1_Myt1L_Het_29110-16_sec02/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX2_R2_Myt1L_Het_29110_12_sec03 = paste0("ExpX2_R2_Myt1L_Het_29110-12_sec03_",
                                              read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX2_R2_Myt1L_Het_29110-12_sec03/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX2_R3_Myt1L_Het_29110_18_sec05 = paste0("ExpX2_R3_Myt1L_Het_29110-18_sec05_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX2_R3_Myt1L_Het_29110-18_sec05/ISO.csv", comment.char="#")$Cell.ID)
##counting
length(iso_ExpX2_R1_WT_29110_10_sec01)
length(iso_ExpX2_R2_WT_29110_9_sec04)
length(iso_ExpX2_R3_WT_29110_17_sec06)
length(iso_ExpX2_R1_Myt1L_Het_29110_16_sec02)
length(iso_ExpX2_R2_Myt1L_Het_29110_12_sec03)
length(iso_ExpX2_R3_Myt1L_Het_29110_18_sec05)   
##

iso_ExpX2_adatas_56662 = intersect(colnames(sce_ExpX2_adatas_56662),
                                   c(iso_ExpX2_R1_WT_29110_10_sec01, iso_ExpX2_R2_WT_29110_9_sec04, iso_ExpX2_R3_WT_29110_17_sec06,
                                     iso_ExpX2_R1_Myt1L_Het_29110_16_sec02, iso_ExpX2_R2_Myt1L_Het_29110_12_sec03, iso_ExpX2_R3_Myt1L_Het_29110_18_sec05))

sce_ExpX2_adatas_56662_iso = sce_ExpX2_adatas_56662[, iso_ExpX2_adatas_56662]
unique(colData(sce_ExpX2_adatas_56662_iso)$Hemibrain_name)


#ExpX4 56779
sce_ExpX4_adatas_56779_WT = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX4_Myt1L_56779_WT_sce.rds")
sce_ExpX4_adatas_56779_hKO = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX4_Myt1L_56779_hKO_sce.rds")
sce_ExpX4_adatas_56779 = cbind(sce_ExpX4_adatas_56779_WT, sce_ExpX4_adatas_56779_hKO)

iso_ExpX4_R1_WT_29110_13_sec01 = paste0("ExpX4_R1_WT_29110-13_sec01_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX4_R1_WT_29110-13_sec01/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX4_R1_WT_29110_15_sec04 = paste0("ExpX4_R1_WT_29110-15_sec04_",
                                       read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX4_R1_WT_29110-15_sec04/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX4_R2_WT_29110_14_sec03 = paste0("ExpX4_R2_WT_29110-14_sec03_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX4_R2_WT_29110-14_sec03/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX4_R1_Myt1L_Het_29146_14_sec06 = paste0("ExpX4_R1_Myt1L_Het_29146-14_sec06_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX4_R1_Myt1L_Het_29146-14_sec06/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX4_R1_Myt1L_Het_29110_11_sec02 = paste0("ExpX4_R1_Myt1L_Het_29110-11_sec02_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX4_R1_Myt1L_Het_29110-11_sec02/ISO.csv", comment.char="#")$Cell.ID)

iso_ExpX4_R2_Myt1L_Het_29044_3_sec05 = paste0("ExpX4_R2_Myt1L_Het_29044-3_sec05_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX4_R2_Myt1L_Het_29044-3_sec05/ISO.csv", comment.char="#")$Cell.ID)
##counting
length(iso_ExpX4_R1_WT_29110_13_sec01)
length(iso_ExpX4_R1_WT_29110_15_sec04)
length(iso_ExpX4_R2_WT_29110_14_sec03)
length(iso_ExpX4_R1_Myt1L_Het_29146_14_sec06)
length(iso_ExpX4_R1_Myt1L_Het_29110_11_sec02)
length(iso_ExpX4_R2_Myt1L_Het_29044_3_sec05)      
###

iso_ExpX4_adatas_56779 = intersect(colnames(sce_ExpX4_adatas_56779),
                                   c(iso_ExpX4_R1_WT_29110_13_sec01, iso_ExpX4_R1_WT_29110_15_sec04, iso_ExpX4_R2_WT_29110_14_sec03,
                                     iso_ExpX4_R1_Myt1L_Het_29146_14_sec06, iso_ExpX4_R1_Myt1L_Het_29110_11_sec02, iso_ExpX4_R2_Myt1L_Het_29044_3_sec05))

sce_ExpX4_adatas_56779_iso = sce_ExpX4_adatas_56779[, iso_ExpX4_adatas_56779]
unique(colData(sce_ExpX4_adatas_56779_iso)$Hemibrain_name)


source("/storage2/fs1/hwgabel/Active/mnemera/scripts/benchmarking_scripts/panel_by_panel/Xenium_genotype_sex_edgeR_implementation_funcs.R")

#combining slides
sce_ExpX3_45661_ExpX3_56761_Myt1L_iso = combine_slide_func(sce_ExpX3_adatas_45661_iso, sce_ExpX3_adatas_56761_iso)
sce_ExpX2_56662_ExpX4_56779_Myt1L_iso = combine_slide_func(sce_ExpX2_adatas_56662_iso, sce_ExpX4_adatas_56779_iso)


####
#all genes
#genotype contrast sex as covariate, no slide
cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_45661_iso, "ExpX3_Myt1L_45661_sex_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)
cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_56761_iso, "ExpX3_Myt1L_56761_sex_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)

cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX2_adatas_56662_iso, "ExpX2_Myt1L_56662_sex_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)
cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX4_adatas_56779_iso, "ExpX4_Myt1L_56779_sex_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)


supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_45661_iso, "ExpX3_Myt1L_45661_sex_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)
supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_56761_iso, "ExpX3_Myt1L_56761_sex_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)

supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX2_adatas_56662_iso, "ExpX2_Myt1L_56662_sex_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)
supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX4_adatas_56779_iso, "ExpX4_Myt1L_56779_sex_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)


subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_45661_iso, "ExpX3_Myt1L_45661_sex_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)
subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_56761_iso, "ExpX3_Myt1L_56761_sex_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)

subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX2_adatas_56662_iso, "ExpX2_Myt1L_56662_sex_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)
subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX4_adatas_56779_iso, "ExpX4_Myt1L_56779_sex_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)


##slide as a covariate
cluster_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX3_45661_ExpX3_56761_Myt1L_iso, "ExpX3_Myt1L_45661_ExpX3_Myt1L_56761_sex_covar_slide_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)
cluster_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX2_56662_ExpX4_56779_Myt1L_iso, "ExpX2_Myt1L_56662_ExpX4_Myt1L_56779_sex_covar_slide_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)

supertype_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX3_45661_ExpX3_56761_Myt1L_iso, "ExpX3_Myt1L_45661_ExpX3_Myt1L_56761_sex_covar_slide_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)
supertype_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX2_56662_ExpX4_56779_Myt1L_iso, "ExpX2_Myt1L_56662_ExpX4_Myt1L_56779_sex_covar_slide_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)

subclass_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX3_45661_ExpX3_56761_Myt1L_iso, "ExpX3_Myt1L_45661_ExpX3_Myt1L_56761_sex_covar_slide_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_5K_noNeg)
subclass_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX2_56662_ExpX4_56779_Myt1L_iso, "ExpX2_Myt1L_56662_ExpX4_Myt1L_56779_sex_covar_slide_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_noNeg)



###gene subset
#genotype contrast sex as covariate, no slide
cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_45661_iso, "ExpX3_Myt1L_45661_sex_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_56761_iso, "ExpX3_Myt1L_56761_sex_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)

cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX2_adatas_56662_iso, "ExpX2_Myt1L_56662_sex_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
cluster_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX4_adatas_56779_iso, "ExpX4_Myt1L_56779_sex_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)


supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_45661_iso, "ExpX3_Myt1L_45661_sex_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_56761_iso, "ExpX3_Myt1L_56761_sex_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)

supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX2_adatas_56662_iso, "ExpX2_Myt1L_56662_sex_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
supertype_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX4_adatas_56779_iso, "ExpX4_Myt1L_56779_sex_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)


subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_45661_iso, "ExpX3_Myt1L_45661_sex_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX3_adatas_56761_iso, "ExpX3_Myt1L_56761_sex_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)

subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX2_adatas_56662_iso, "ExpX2_Myt1L_56662_sex_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
subclass_genotype_DEGs_sexCovar_noSlide_func_genesAndNegProbes(sce_ExpX4_adatas_56779_iso, "ExpX4_Myt1L_56779_sex_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)


##slide as a covariate
cluster_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX3_45661_ExpX3_56761_Myt1L_iso, "ExpX3_Myt1L_45661_ExpX3_Myt1L_56761_sex_covar_slide_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
cluster_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX2_56662_ExpX4_56779_Myt1L_iso, "ExpX2_Myt1L_56662_ExpX4_Myt1L_56779_sex_covar_slide_covar_genotypeDEGs_by_cluster_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)

supertype_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX3_45661_ExpX3_56761_Myt1L_iso, "ExpX3_Myt1L_45661_ExpX3_Myt1L_56761_sex_covar_slide_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
supertype_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX2_56662_ExpX4_56779_Myt1L_iso, "ExpX2_Myt1L_56662_ExpX4_Myt1L_56779_sex_covar_slide_covar_genotypeDEGs_by_supertype_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)

subclass_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX3_45661_ExpX3_56761_Myt1L_iso, "ExpX3_Myt1L_45661_ExpX3_Myt1L_56761_sex_covar_slide_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)
subclass_genotype_DEGs_sexCovar_slideCovar_func_genesAndNegProbes(sce_ExpX2_56662_ExpX4_56779_Myt1L_iso, "ExpX2_Myt1L_56662_ExpX4_Myt1L_56779_sex_covar_slide_covar_genotypeDEGs_by_subclass_noCodewords_edgeR_extraMeta_480and5K_ISO.csv", ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", gene_subset=genes_480_5K_noNeg)



#################reading in hemis for singlecellexperiment objects
#ExpX3 45661
sce_ExpX3_adatas_45661_WT = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX3_Myt1L_45661_WT_sce.rds")
sce_ExpX3_adatas_45661_hKO  = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX3_Myt1L_45661_hKO_sce.rds")
sce_ExpX3_adatas_45661 = cbind(sce_ExpX3_adatas_45661_WT, sce_ExpX3_adatas_45661_hKO)
#subset for hemi
hemi_ExpX3_R1_WT_29110_10_sec01 = paste0("ExpX3_R1_WT_29110-10_sec01_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R1_WT_29110-10_sec01/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R2_WT_29110_9_sec04 = paste0("ExpX3_R2_WT_29110-9_sec04_",
                                       read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R2_WT_29110-9_sec04/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R3_WT_29110_17_sec06 = paste0("ExpX3_R3_WT_29110-17_sec06_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R3_WT_29110-17_sec06/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R1_Myt1L_Het_29110_16_sec02 = paste0("ExpX3_R1_Myt1L_Het_29110-16_sec02_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R1_Myt1L_Het_29110-16_sec02/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R2_Myt1L_Het_29110_12_sec03 = paste0("ExpX3_R2_Myt1L_Het_29110-12_sec03_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R2_Myt1L_Het_29110-12_sec03/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R3_Myt1L_Het_29110_18_sec05 = paste0("ExpX3_R3_Myt1L_Het_29110-18_sec05_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R3_Myt1L_Het_29110-18_sec05/hemi.csv", comment.char="#")$Cell.ID)


hemi_ExpX3_adatas_45661_WT = intersect(colnames(sce_ExpX3_adatas_45661),
                                   c(hemi_ExpX3_R1_WT_29110_10_sec01, hemi_ExpX3_R2_WT_29110_9_sec04, hemi_ExpX3_R3_WT_29110_17_sec06))

sce_ExpX3_adatas_45661_WT_hemi = sce_ExpX3_adatas_45661_WT[, hemi_ExpX3_adatas_45661_WT]
unique(colData(sce_ExpX3_adatas_45661_WT_hemi)$Hemibrain_name)

#ExpX3 56761
sce_ExpX3_adatas_56761_WT = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX3_Myt1L_56761_WT_sce.rds")
sce_ExpX3_adatas_56761_hKO  = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX3_Myt1L_56761_hKO_sce.rds")
sce_ExpX3_adatas_56761 = cbind(sce_ExpX3_adatas_56761_WT, sce_ExpX3_adatas_56761_hKO)


hemi_ExpX3_R1_WT_29110_13_sec01 = paste0("ExpX3_R1_WT_29110-13_sec01_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R1_WT_29110-13_sec01/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R1_WT_29110_14_sec03 = paste0("ExpX3_R1_WT_29110-14_sec03_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R1_WT_29110-14_sec03/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R2_WT_29110_15_sec04 = paste0("ExpX3_R2_WT_29110-15_sec04_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX3_R2_WT_29110-15_sec04/hemi.csv", comment.char="#")$Cell.ID)


hemi_ExpX3_R2_Myt1L_Het_29110_11_sec02 = paste0("ExpX3_R2_Myt1L_Het_29110-11_sec02_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R2_Myt1L_Het_29110-11_sec02/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R3_Myt1L_Het_29044_3_sec05 = paste0("ExpX3_R3_Myt1L_Het_29044-3_sec05_",
                                              read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R3_Myt1L_Het_29044-3_sec05/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_R3_Myt1L_Het_29146_14_sec06 = paste0("ExpX3_R3_Myt1L_Het_29146-14_sec06_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX3_R3_Myt1L_Het_29146-14_sec06/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX3_adatas_56761_WT = intersect(colnames(sce_ExpX3_adatas_56761),
                                   c(hemi_ExpX3_R1_WT_29110_13_sec01, hemi_ExpX3_R1_WT_29110_14_sec03, hemi_ExpX3_R2_WT_29110_15_sec04))

sce_ExpX3_adatas_56761_WT_hemi = sce_ExpX3_adatas_56761_WT[, hemi_ExpX3_adatas_56761_WT]
unique(colData(sce_ExpX3_adatas_56761_WT_hemi)$Hemibrain_name)

###
#ExpX2 56662
sce_ExpX2_adatas_56662_WT = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX2_Myt1L_56662_WT_sce.rds")
sce_ExpX2_adatas_56662_hKO = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX2_Myt1L_56662_hKO_sce.rds")
sce_ExpX2_adatas_56662 = cbind(sce_ExpX2_adatas_56662_WT, sce_ExpX2_adatas_56662_hKO)

hemi_ExpX2_R1_WT_29110_10_sec01 = paste0("ExpX2_R1_WT_29110-10_sec01_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX2_R1_WT_29110-10_sec01/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX2_R2_WT_29110_9_sec04 = paste0("ExpX2_R2_WT_29110-9_sec04_",
                                       read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX2_R2_WT_29110-9_sec04/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX2_R3_WT_29110_17_sec06 = paste0("ExpX2_R3_WT_29110-17_sec06_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX2_R3_WT_29110-17_sec06/hemi.csv", comment.char="#")$Cell.ID)


hemi_ExpX2_R1_Myt1L_Het_29110_16_sec02 = paste0("ExpX2_R1_Myt1L_Het_29110-16_sec02_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX2_R1_Myt1L_Het_29110-16_sec02/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX2_R2_Myt1L_Het_29110_12_sec03 = paste0("ExpX2_R2_Myt1L_Het_29110-12_sec03_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX2_R2_Myt1L_Het_29110-12_sec03/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX2_R3_Myt1L_Het_29110_18_sec05 = paste0("ExpX2_R3_Myt1L_Het_29110-18_sec05_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX2_R3_Myt1L_Het_29110-18_sec05/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX2_adatas_56662_WT = intersect(colnames(sce_ExpX2_adatas_56662),
                                   c(hemi_ExpX2_R1_WT_29110_10_sec01, hemi_ExpX2_R2_WT_29110_9_sec04, hemi_ExpX2_R3_WT_29110_17_sec06))

sce_ExpX2_adatas_56662_WT_hemi = sce_ExpX2_adatas_56662_WT[, hemi_ExpX2_adatas_56662_WT]
unique(colData(sce_ExpX2_adatas_56662_WT_hemi)$Hemibrain_name)


#ExpX4 56779
sce_ExpX4_adatas_56779_WT = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX4_Myt1L_56779_WT_sce.rds")
sce_ExpX4_adatas_56779_hKO = readRDS("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/SingleCellExperiment_objects/ExpX4_Myt1L_56779_hKO_sce.rds")
sce_ExpX4_adatas_56779 = cbind(sce_ExpX4_adatas_56779_WT, sce_ExpX4_adatas_56779_hKO)

hemi_ExpX4_R1_WT_29110_13_sec01 = paste0("ExpX4_R1_WT_29110-13_sec01_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX4_R1_WT_29110-13_sec01/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX4_R1_WT_29110_15_sec04 = paste0("ExpX4_R1_WT_29110-15_sec04_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX4_R1_WT_29110-15_sec04/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX4_R2_WT_29110_14_sec03 = paste0("ExpX4_R2_WT_29110-14_sec03_",
                                        read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/WT/ExpX4_R2_WT_29110-14_sec03/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX4_R1_Myt1L_Het_29146_14_sec06 = paste0("ExpX4_R1_Myt1L_Het_29146-14_sec06_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX4_R1_Myt1L_Het_29146-14_sec06/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX4_R1_Myt1L_Het_29110_11_sec02 = paste0("ExpX4_R1_Myt1L_Het_29110-11_sec02_",
                                               read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX4_R1_Myt1L_Het_29110-11_sec02/hemi.csv", comment.char="#")$Cell.ID)

hemi_ExpX4_R2_Myt1L_Het_29044_3_sec05 = paste0("ExpX4_R2_Myt1L_Het_29044-3_sec05_",
                                              read.csv("/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/tables/region_cellIDs/Myt1L_Het/ExpX4_R2_Myt1L_Het_29044-3_sec05/hemi.csv", comment.char="#")$Cell.ID)


hemi_ExpX4_adatas_56779_WT = intersect(colnames(sce_ExpX4_adatas_56779),
                                   c(hemi_ExpX4_R1_WT_29110_13_sec01, hemi_ExpX4_R1_WT_29110_15_sec04, hemi_ExpX4_R2_WT_29110_14_sec03))

sce_ExpX4_adatas_56779_WT_hemi = sce_ExpX4_adatas_56779_WT[, hemi_ExpX4_adatas_56779_WT]
unique(colData(sce_ExpX4_adatas_56779_WT_hemi)$Hemibrain_name)

#combining slides
sce_ExpX3_45661_ExpX3_56761_Myt1L_WT_hemi = combine_slide_func(sce_ExpX3_adatas_45661_WT_hemi, sce_ExpX3_adatas_56761_WT_hemi)
sce_ExpX2_56662_ExpX4_56779_Myt1L_WT_hemi = combine_slide_func(sce_ExpX2_adatas_56662_WT_hemi, sce_ExpX4_adatas_56779_WT_hemi)


####cluster to cluster DEGs, slide as covariate, shared genes
#WT
loop_cluster_to_cluster_DEGs_sexCovar_slideCovar_noGenotype_func(sce=sce_ExpX2_56662_ExpX4_56779_Myt1L_WT_hemi, ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", 
                                                                 save_table=TRUE,
                                                                 gene_subset=genes_480_5K_noNeg,
                                                                 output_file="ExpX2_56662_ExpX4_56779_Myt1L_WT_sex_covar_slide_covar_cluster_vs_cluster_DEGs_subset_edgeR_extraMeta_hemi_480and5K.csv")

loop_cluster_to_cluster_DEGs_sexCovar_slideCovar_noGenotype_func(sce=sce_ExpX3_45661_ExpX3_56761_Myt1L_WT_hemi, ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", 
                                                                 save_table=TRUE,
                                                                 gene_subset=genes_480_5K_noNeg,
                                                                 output_file="ExpX3_45661_ExpX3_56761_Myt1L_WT_sex_covar_slide_covar_cluster_vs_cluster_DEGs_subset_edgeR_extraMeta_hemi_480and5K.csv")




####cluster to cluster DEGs, slide as covariate, all genes
#WT
loop_cluster_to_cluster_DEGs_sexCovar_slideCovar_noGenotype_func(sce=sce_ExpX2_56662_ExpX4_56779_Myt1L_WT_hemi, ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", 
                                                                 save_table=TRUE, 
                                                                 output_file="ExpX2_56662_ExpX4_56779_Myt1L_WT_sex_covar_slide_covar_cluster_vs_cluster_DEGs_subset_edgeR_extraMeta_hemi_allGenes.csv")

loop_cluster_to_cluster_DEGs_sexCovar_slideCovar_noGenotype_func(sce=sce_ExpX3_45661_ExpX3_56761_Myt1L_WT_hemi, ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", 
                                                                 save_table=TRUE, 
                                                                 output_file="ExpX3_45661_ExpX3_56761_Myt1L_WT_sex_covar_slide_covar_cluster_vs_cluster_DEGs_subset_edgeR_extraMeta_hemi_allGenes.csv")




#hKO
#loop_cluster_to_cluster_DEGs_sexCovar_slideCovar_noGenotype_func(sce=sce_ExpX2_56662_ExpX4_56779_Myt1L_hKO, ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_480_gene_panel_ensembl_symbol.csv", 
 #                                                                save_table=TRUE, 
  #                                                               output_file="ExpX2_56662_ExpX4_56779_Myt1L_hKO_sex_covar_slide_covar_cluster_vs_cluster_DEGs_subset_edgeR_extraMeta.csv")


#loop_cluster_to_cluster_DEGs_sexCovar_slideCovar_noGenotype_func(sce=sce_ExpX3_45661_ExpX3_56761_Myt1L_hKO, ensembl_symbol_file="/storage2/fs1/hwgabel/Active/mnemera/spatial_transcriptomics/Xenium_5K_gene_panel_ensembl_symbol.csv", 
#                                                                 save_table=TRUE, 
#                                                                 output_file="ExpX3_45661_ExpX3_56761_Myt1L_hKO_sex_covar_slide_covar_cluster_vs_cluster_DEGs_subset_edgeR_extraMeta.csv")


