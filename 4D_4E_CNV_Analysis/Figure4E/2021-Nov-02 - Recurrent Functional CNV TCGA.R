## ################################################################## ##
##
## Script name: 
##
## Purpose of script:
##
## Author: Osama Shiraz Shah
##
## Date Created: 2021-11-02
##
## Copyright (c) Osama Shiraz Shah, 2021
## Email: shaho@upmc.edu
## Github: https://github.com/osamashiraz
## 
## ################################################################## ##
##
## Notes: (YYYY-MM-DD -> Update)
##    
##
## ################################################################## ##




## ****************************************************************** ##
##                            load essentials
## __________________________________________________________________ ##

`%notin%`=Negate(`%in%`)

library(magrittr)
library(ggplot2)
library(cowplot)
library(dplyr)
library(EnvStats)
library(ggpubr)
library(gridExtra)
library(ggthemes)
library(reshape2)

# icesTAF::mkdir("input")
# icesTAF::mkdir("output")
# icesTAF::mkdir("scripts")
# icesTAF::mkdir("logs")
# 
# setwd("./scripts/")

# options(warn = -1)

# rmarkdown::render("BRCA_samples_studied_ILCvsIDC.R", "pdf_document", output_file = "BRCA_samples_studied_ILCvsIDC.pdf")

## ................................................................... ##



#### DO LOH/GAIN W MUTATION AS ALTERATION

## APPROACH
# 1. Recurrent somatic alterations
#   - GISTIC +/- 2 cutoffs to select only high level amp & for <= -1 for deletions 
#   - binarize to make AMP and DEL matrix - 1 (altered) & 0 (WT)
#   - Summarize number of AMPS / DELs by PAM50 --> then ILC vs IDC, ILC vs LumA IDC and LumA ILC vs LumA IDC
# VALIDATION VIA CBIO FREQ
# 2. Subtype enriched events (do gene level and loci level)
#   - those occurring in 6 samples (similar to TCGA 2015 ILC supplementary)
#   - Fisher test for significance - altered/WT vs ILC/IDC - by PAM50
#   - Enrichment plot (ILC vs IDC) - p value is fisher value - color is AMP/DEL
# 3. Functional alterations (effect on RNAseq)
#   - T-Test or logistic regression to find correlation/significant difference
#   - Annotate functional ones
#   - Make enrichment plot again w functional ones (do gene level and loci level)
# 4. Onotate for clinical significance
#   - OncoVAR annotation for TSG/OG, oncoKB levels, driver scores
#   - DGI db for drugs against oncogen amplifications

## CONTROLS --> FGFR1, CCND1, ERBB2, CDH1  +  TCGA 2015-GISTIC plot gains/losses & MEMO RESULTS






##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##
#......................1.CHUNK START                                ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##
#{

## OncoVar 2021 annot
OncoVar_TCGA = vroom::vroom("Y:/02_Datasets/Resources/Annotations/OncoVar 2021/Genes/TCGA.BRCA.all.genes.OncoVar.tsv") %>% as.data.frame()
rownames(OncoVar_TCGA) = OncoVar_TCGA$Gene_symbol
OncoVar_TCGA$OncoKB = gsub(x = OncoVar_TCGA$OncoKB, pattern = "[|]Pan", replacement = "")


## LOAD GISTIC - CYTOBAND
geneCytoBand = vroom::vroom("Y:/02_Datasets/External/Bulk/Tumors/TCGA/CNV/Ciriello 2015 - Snapshot/GISTIC/ILC_LumA/all_thresholded.by_genes.txt") %>% as.data.frame()
head(geneCytoBand)
rownames(geneCytoBand) = geneCytoBand$`Gene Symbol`
geneCytoBand = geneCytoBand[,c("Gene Symbol", "Cytoband")]


## LOAD GISTIC
ILC_LumA_Amp = vroom::vroom("Y:/02_Datasets/External/Bulk/Tumors/TCGA/CNV/Ciriello 2015 - Snapshot/GISTIC/ILC_LumA/amp_genes.conf_99.txt") %>% as.data.frame()
IDC_LumA_Amp = vroom::vroom("Y:/02_Datasets/External/Bulk/Tumors/TCGA/CNV/Ciriello 2015 - Snapshot/GISTIC/IDC_LumA/amp_genes.conf_99.txt") %>% as.data.frame()


TCGA_GISTC = vroom::vroom("Y:/02_Datasets/External/Bulk/Tumors/TCGA/CNV/cbio/data_CNA_genes.txt") %>% as.data.frame()
dim(TCGA_GISTC)
TCGA_GISTC[1:5, 1:5]
TCGA_GISTC = TCGA_GISTC[!duplicated(TCGA_GISTC$Hugo_Symbol),] # 2 duplicated only
rownames(TCGA_GISTC) = TCGA_GISTC$Hugo_Symbol
TCGA_GISTC = TCGA_GISTC[, -c(1,2)]
TCGA_GISTC = as.matrix(TCGA_GISTC)


# evaluate distributions for cutoffs of gistic
plot(density(TCGA_GISTC["CDH1",]))
plot(density(TCGA_GISTC["ERBB2",]))
plot(density(TCGA_GISTC["ESR1",]))
plot(density(TCGA_GISTC["FGFR1",]))
plot(density(TCGA_GISTC["CTNNB1",]))

rowSums(TCGA_GISTC == +1) %>% sort(decreasing = T) %>% head(1000) %>% names() -> topAMP
head(topAMP)
## what are the genes w +2 and +1 and -1 and -2
temp = OncoVar_TCGA[topAMP,]; temp = subset(temp, `Driver Level` > 0)
temp[!is.na(temp$Gene_symbol), c("Gene_symbol", "OncoKB","Oncogene", "OncoVar","Driver Level")]
table(temp$OncoKB) %>% sort()

# hard to say what genes may be functional


## TCGA Clinical Data
ClinData = read.csv("Y:/02_Datasets/External/Bulk/Tumors/TCGA/MetaData/TCGA_BRCA_Meta_Harmonized_w_mDLC_elasticNet_subclasses.csv")
rownames(ClinData) = ClinData$X

commonSamples = intersect(ClinData$X, colnames(TCGA_GISTC))
ClinData = ClinData[commonSamples,]
TCGA_GISTC = TCGA_GISTC[, commonSamples]

ILC_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC")$X
ILC_ERpos_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC" & TCGA.BRCA_2015_ER.IHC %in% "Positive")$X
ILC_ERneg_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC" & TCGA.BRCA_2015_ER.IHC %in% "Negative")$X
ILC_LumA_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC" & TCGA.BRCA_2015_PAM50 %in% "LumA")$X
ILC_LumB_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC" & TCGA.BRCA_2015_PAM50 %in% "LumB")$X
ILC_Her2_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC" & TCGA.BRCA_2015_PAM50 %in% "Her2")$X
ILC_Basal_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC" & TCGA.BRCA_2015_PAM50 %in% "Basal")$X

IDC_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "IDC")$X
IDC_ERpos_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "IDC" & TCGA.BRCA_2015_ER.IHC %in% "Positive")$X
IDC_ERneg_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "IDC" & TCGA.BRCA_2015_ER.IHC %in% "Negative")$X
IDC_LumA_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "IDC" & TCGA.BRCA_2015_PAM50 %in% "LumA")$X
IDC_LumB_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "IDC" & TCGA.BRCA_2015_PAM50 %in% "LumB")$X
IDC_Her2_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "IDC" & TCGA.BRCA_2015_PAM50 %in% "Her2")$X
IDC_Basal_cases = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "IDC" & TCGA.BRCA_2015_PAM50 %in% "Basal")$X

HER2_cases = subset(ClinData, TCGA.BRCA_2015_PAM50 %in% "Her2")$X







## 1. AMP and DEL MATRIX
TCGA_GISTC_AMP = TCGA_GISTC
TCGA_GISTC_AMP[TCGA_GISTC_AMP < 2] = 0 # using +2
#TCGA_GISTC_AMP[TCGA_GISTC_AMP < 0] = 0 # using both +1 & +2
unique(as.numeric(TCGA_GISTC_AMP))
TCGA_GISTC_AMP[TCGA_GISTC_AMP == 2] = 1
unique(as.numeric(TCGA_GISTC_AMP))
TCGA_GISTC_AMP[1:5, 1:5]

TCGA_GISTC_HOMOdel = TCGA_GISTC
TCGA_GISTC_HOMOdel[TCGA_GISTC_HOMOdel > -2] = 0 # using -2
#TCGA_GISTC_HOMOdel[TCGA_GISTC_HOMOdel > 0] = 0 # using both -1 & -2
unique(as.numeric(TCGA_GISTC_HOMOdel))
TCGA_GISTC_HOMOdel[TCGA_GISTC_HOMOdel == -2] = -1
TCGA_GISTC_HOMOdel = abs(TCGA_GISTC_HOMOdel)
unique(as.numeric(TCGA_GISTC_HOMOdel))
TCGA_GISTC_HOMOdel[1:5, 1:5]



TCGA_GISTC_HOMOdel["CDH1", ILC_cases]
rowSums(TCGA_GISTC_HOMOdel[, ILC_cases]) %>% sort(decreasing = T) %>% head(15)
rowSums(TCGA_GISTC_AMP[, ILC_cases]) %>% sort(decreasing = T) %>% head(15)

rowSums(TCGA_GISTC_HOMOdel[, HER2_cases]) %>% sort(decreasing = T) %>% head(15)
rowSums(TCGA_GISTC_AMP[, HER2_cases]) %>% sort(decreasing = T) %>% head(20)




## 2. MELT AMP AND DEL DF INTO CNV ALTERATION DF

cnvFreq_byGroup = function(AMP, DEL, samples){
  amp_temp = rowSums(AMP[,samples]) %>% as.numeric()
  ampFreq = data.frame(Prop = round(100*(amp_temp)/length(samples), 2), Freq = amp_temp, N = length(samples), Type = "AMP")
  ampFreq$Alteration = paste0(rownames(AMP), "+")

  del_temp = rowSums(DEL[,samples]) %>% as.numeric()
  delFreq = data.frame(Prop = round(100*(del_temp/length(samples)), 2), Freq = del_temp, N = length(samples), Type = "DEL")
  delFreq$Alteration = paste0(rownames(DEL), "-")
  
  cnvFreq = rbind(ampFreq[,c(3,4,5,1,2)], delFreq[,c(3,4,5,1,2)])
  cnvFreq$Gene = rownames(AMP)
  
  rownames(cnvFreq) = cnvFreq$Alteration
  return(cnvFreq)
}

doEnrichmentTest = function(AMP, DEL, samples, annot, cutOff = 5) {
  # remove cnv occuring less than 5 samples
  
  AMP = AMP[,samples]
  DEL = DEL[,samples]
  
  AMP = AMP[rowSums(AMP) > cutOff,]
  DEL = DEL[rowSums(DEL) > cutOff,]
  
  rownames(AMP) = paste0(rownames(AMP), "+")
  rownames(DEL) = paste0(rownames(DEL), "-")
  CNV_mat = rbind(AMP, DEL)
  
  Ft_out = matrix(nrow = nrow(CNV_mat), ncol = 3, data = NA)
  colnames(Ft_out) = c("estimate", "pval", "qval")
  rownames(Ft_out) = rownames(CNV_mat)
    
  for (i in 1:nrow(CNV_mat)) {
    ft_out = fisher.test(CNV_mat[rownames(CNV_mat)[i],] %>% as.character(), annot)
    Ft_out[i,'estimate'] = ft_out$estimate
    Ft_out[i,'pval'] = ft_out$p.value
  }
  
  Ft_out[,"qval"] = p.adjust(Ft_out[,"pval"], method = "BH")
  Ft_out = as.data.frame(Ft_out)
  Ft_out$log10qVal = -log10(Ft_out$qval)
  return(Ft_out)
}


# rm(DEL)
# AMP = TCGA_GISTC_AMP
# DEL = TCGA_GISTC_HOMOdel
# samples = c(ILC_cases, IDC_LumA_cases)
# annot = ClinData[samples, "TCGA.BRCA_2015_Final.Pathology"]
# table(annot)



# group1_IDs = subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC" & TCGA.BRCA_2015_ER.IHC %in% "Negative")$SampleIDs
group1_IDs = ILC_ERpos_cases # ILC_LumA_cases subset(ClinData, TCGA.BRCA_2015_Final.Pathology %in% "ILC" & TCGA.BRCA_2015_PAM50 %in% "LumA")
group2_IDs = IDC_LumA_cases # IDC_LumA_cases


ILC_CNV = cnvFreq_byGroup(TCGA_GISTC_AMP, TCGA_GISTC_HOMOdel, group1_IDs) 
head(subset(ILC_CNV[order(ILC_CNV$Freq, decreasing = T),], Type %in% "AMP"), 10)
head(subset(ILC_CNV[order(ILC_CNV$Freq, decreasing = T),], Type %in% "DEL"), 10)

subset(geneCytoBand, `Gene Symbol` %in% head(subset(ILC_CNV[order(ILC_CNV$Freq, decreasing = T),], Type %in% "DEL"), 10)$Gene)


ILC_CNV["PTPRVP+",]

# icesTAF::mkdir("../output/TCGA_ILC_recurrentCNVs/")
# write.table(ILC_CNV, file = "../output/TCGA_ILC_recurrentCNVs/ILC_CNV_Basal.tsv", quote = F, sep = "\t")

subset(ILC_CNV, Gene %in% c("PTEN","CDH1","PTPRVP")) # pos controls
dim(ILC_CNV)

IDC_CNV = cnvFreq_byGroup(TCGA_GISTC_AMP, TCGA_GISTC_HOMOdel, group2_IDs) 
head(subset(IDC_CNV[order(IDC_CNV$Freq, decreasing = T),], Type %in% "AMP"), 10)
head(subset(IDC_CNV[order(IDC_CNV$Freq, decreasing = T),], Type %in% "DEL"), 10)

subset(geneCytoBand, `Gene Symbol` %in% head(subset(IDC_CNV[order(IDC_CNV$Freq, decreasing = T),], Type %in% "AMP"), 10)$Gene)

dim(IDC_CNV)
subset(IDC_CNV, Gene %in% c("PVT1","MYC")) # pos controls

# icesTAF::mkdir("../output/TCGA_ILC_recurrentCNVs/")
# write.table(IDC_CNV, file = "../output/TCGA_ILC_recurrentCNVs/IDC_CNV_Basal.tsv", quote = F, sep = "\t")


ILCvIDC_enrichment_test = doEnrichmentTest(AMP = TCGA_GISTC_AMP, DEL = TCGA_GISTC_HOMOdel, cutOff = 5,
                                           samples = c(group1_IDs, group2_IDs), 
                                           annot = ClinData[c(group1_IDs, group2_IDs), "TCGA.BRCA_2015_Final.Pathology"])
enriched_events = subset(ILCvIDC_enrichment_test, qval < 0.15)
rownames(enriched_events)

events = rownames(enriched_events)

EnrichmentDF = data.frame(IDC = IDC_CNV[events,]$Prop, ILC = ILC_CNV[events,]$Prop, IDC_CNV[events,c(1,2,4)], enriched_events)
EnrichmentDF$label = rownames(EnrichmentDF)
dim(EnrichmentDF)

#EnrichmentDF = subset(EnrichmentDF, IDC > 5 | ILC > 5) # more than 5% of samples have it

head(OncoVar_TCGA)
EnrichmentDF$Driver = OncoVar_TCGA[gsub(x = EnrichmentDF$label, pattern = "[+]|[-]", replacement = ""), "Driver Level"]
EnrichmentDF$OncoKB = OncoVar_TCGA[gsub(x = EnrichmentDF$label, pattern = "[+]|[-]", replacement = ""), "OncoKB"]
EnrichmentDF$Consensus_Score = OncoVar_TCGA[gsub(x = EnrichmentDF$label, pattern = "[+]|[-]", replacement = ""), "Consensus_Score"]

head(EnrichmentDF)
EnrichmentDF_driver = subset(EnrichmentDF, Driver %in% c(1,2,3,4))
EnrichmentDF_driver$OncoKB[EnrichmentDF_driver$OncoKB %in% c("Y","N","Oncogene/TSG")] = "Other"
dim(EnrichmentDF_driver)

EnrichmentDF_driver$diff = (EnrichmentDF_driver$IDC - EnrichmentDF_driver$ILC)
EnrichmentDF_driver$ILC_IDC_ratio = log2((EnrichmentDF_driver$ILC+0.01)/(EnrichmentDF_driver$IDC+0.01))
plot(density(EnrichmentDF_driver$diff))

dim(EnrichmentDF_driver)


plot(density(EnrichmentDF_driver$estimate))
EnrichmentDF_driver$estimate[is.infinite(EnrichmentDF_driver$estimate)] = 100
labelDF = subset(EnrichmentDF_driver, OncoKB %in% c("Oncogene","TSG") & Driver %in% c(2,3,4)) # estimate is odds ratio - & (estimate > 1.5 | estimate < 0.5)
dim(labelDF)
labelDF = labelDF[order(abs(labelDF$diff), decreasing = T),]
labelDF = rbind(head(subset(labelDF, diff > 0),10), head(subset(labelDF, diff < 0),10))

a = ggplot(EnrichmentDF_driver, aes(ILC, IDC, color = OncoKB, label=label, shape = Type)) + geom_point(aes(size = log10qVal), show.legend = F, alpha = 0.5) + myTheme + 
  scale_size_continuous(breaks = seq(min(EnrichmentDF_driver$log10qVal), max(EnrichmentDF_driver$log10qVal), 0.1), range = c(4,10)) + 
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = 'red', alpha = 0.6) +# xlim(0,100) + ylim(0,100) +
  ggrepel::geom_label_repel(data = labelDF, aes(label = label), max.overlaps = 120, force = T, box.padding = 0.8) + 
  scale_color_manual(values = c("Oncogene"="red", "TSG"='blue',"Other"="gray"))

plotly::ggplotly(a, tooltip = c("x","y","ILC","IDC","OncoKB","label","Driver","Type"))



# add cyto
EnrichmentDF_raw = data.frame(IDC = IDC_CNV$Prop, ILC = ILC_CNV$Prop, IDC_CNV)
EnrichmentDF_raw$cytoband = geneCytoBand[gsub(x = rownames(EnrichmentDF_raw), replacement = "", pattern = "[+|-]"), "Cytoband"]
EnrichmentDF_raw = EnrichmentDF_raw[!duplicated(EnrichmentDF_raw$cytoband),]
EnrichmentDF_raw = subset(EnrichmentDF_raw, IDC > 0 | ILC > 0) 
head(EnrichmentDF_raw)


EnrichmentDF$cytoband = geneCytoBand[gsub(x = rownames(EnrichmentDF), replacement = "", pattern = "[+|-]"), "Cytoband"]
EnrichmentDF_cytoSum = EnrichmentDF
EnrichmentDF_cytoSum = EnrichmentDF_cytoSum[!is.na(EnrichmentDF_cytoSum$cytoband),]
head(EnrichmentDF_cytoSum)

EnrichmentDF_cytoSum = EnrichmentDF_cytoSum %>% group_by(cytoband) %>% mutate(genes = paste0(label, collapse = ", "))
EnrichmentDF_cytoSum = EnrichmentDF_cytoSum[,-10]

EnrichmentDF_cytoSum = EnrichmentDF_cytoSum[!duplicated(EnrichmentDF_cytoSum$cytoband),]

dim(EnrichmentDF_cytoSum)

ggplot(EnrichmentDF_cytoSum, aes(ILC, IDC, color = Type, size = log10qVal)) + geom_point() + myTheme + 
  ggrepel::geom_label_repel(aes(label = cytoband), size = 5) + 
  geom_point(data = EnrichmentDF_raw[setdiff(rownames(EnrichmentDF_raw), rownames(EnrichmentDF_cytoSum)),], 
             aes(ILC, IDC), color = "gray", alpha = 0.8, size = 2)
  




# TCGA_GISTC_ANOTed = TCGA_GISTC
# TCGA_GISTC_ANOTed[TCGA_GISTC == 1] = "GAIN"
# TCGA_GISTC_ANOTed[TCGA_GISTC == 2] = "AMP"
# TCGA_GISTC_ANOTed[TCGA_GISTC == 0] = "WT"
# TCGA_GISTC_ANOTed[TCGA_GISTC == -1] = "LOH"
# TCGA_GISTC_ANOTed[TCGA_GISTC == -2] = "DEL"
# unique(TCGA_GISTC_ANOTed %>% as.character())

TCGA_GISTC_AMP_DEL = TCGA_GISTC



TCGA_CNV_DF = melt(TCGA_GISTC)
names(TCGA_CNV_DF) = c("Gene", "ID", "Status")
head(TCGA_CNV_DF)
dim(TCGA_CNV_DF)

TCGA_CNV_DF$Histology = ClinData[TCGA_CNV_DF$ID, "TCGA.BRCA_2015_Final.Pathology"]
TCGA_CNV_DF$PAM50 = ClinData[TCGA_CNV_DF$ID, "TCGA.BRCA_2015_PAM50"]

TCGA_CNV_DF = subset(TCGA_CNV_DF, Histology %in% c("ILC","IDC") & PAM50 %notin% c("Basal","Normal"))

TCGA_CNV_DF_SUB = TCGA_CNV_DF
TCGA_CNV_DF_SUB$Status[TCGA_CNV_DF_SUB$Status < 2 & TCGA_CNV_DF_SUB$Status > -2] = 0
# TCGA_CNV_DF_SUB$Status[TCGA_CNV_DF_SUB$Status %in% c("WT","LOH","GAIN")] = 0
# TCGA_CNV_DF_SUB$Status[TCGA_CNV_DF_SUB$Status %in% c("AMP", "DEL")] = 1
# TCGA_CNV_DF_SUB$Status[TCGA_CNV_DF_SUB$Status %in% c("WT","LOH","GAIN")] = 0
# TCGA_CNV_DF_SUB$Status[TCGA_CNV_DF_SUB$Status %in% c("AMP", "DEL")] = 1


## Frequency
sample_space = length(unique(TCGA_CNV_DF_SUB$ID))

TCGA_CNV_DF_SUB$Status = as.numeric(TCGA_CNV_DF_SUB$Status)

CNV_Freq = TCGA_CNV_DF_SUB %>% group_by(Gene, Histology, Status) %>% summarise(n = n()) %>% mutate(freq = n / sum(n))

subset(CNV_Freq, Gene %in% c("ERBB2"))



ggplot()







#} 
#......................# CHUNK END 
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##





##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##
#......................1.CHUNK START                                ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##
#{



#} 
#......................# CHUNK END 
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##






##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##
#...................... SESSION INFO                                ####
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##
#{

file_name = tail(unlist(stringi::stri_split(str = rstudioapi::getSourceEditorContext(), regex = "/")),1)
writeLines(capture.output(sessionInfo()), paste0(file_name, "_sessionInfo.txt"))

#} 
#......................# SESSION INFO 
##%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%##


