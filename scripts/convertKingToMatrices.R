#!/usr/bin/env Rscript

rm(list=ls())
sampleTabFile <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.csv"
infileName <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/BaselBeechMonitoring_king.kin"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/king"
rm(list=ls())

## arguments from commandline
myarg <- commandArgs()
argPos <- grep("--args", myarg, fixed = TRUE)
sampleTabFile <- as.character(myarg[argPos+1])
infileName <- as.character(myarg[argPos+2])
outfilePrefix <- as.character(myarg[argPos+3])

################################################################################################
### do it
sampleTab <- read.csv(sampleTabFile, row.names = 1, header = TRUE, stringsAsFactors = FALSE) # see common functions
myData <- read.table(infileName, sep = '\t', header = TRUE, stringsAsFactors = FALSE)
if (sum(myData$Kinship <= 0) > 0) {
  cat("WARNING: replacing", sum(myData$Kinship <= 0), "negative or zero kinship values with the lowest non-zero\n")
  mask <- myData$Kinship <= 0
  myData$Kinship[mask] <- min(myData$Kinship[myData$Kinship>0])
}

samplesInKinFile <- union(myData$ID1, myData$ID2)
missingSamples <- setdiff(rownames(sampleTab), samplesInKinFile)
if (length(missingSamples) > 0) {
  cat("WARNING:", length(missingSamples), "samples are missing.\n")
  sampleTab <- sampleTab[rownames(sampleTab) %in% samplesInKinFile,]
}

allSamples <- rownames(sampleTab)
myData$HetConcRev <- 1-myData$HetConc
myData$KinshipRev <- 1-myData$Kinship
for (curCol in c("HetConcRev", "HomIBS0", "KinshipRev")) {
  temp <- matrix(NA, nrow = length(allSamples), ncol = length(allSamples), dimnames = list(allSamples, allSamples))
  diag(temp) <- 0
  temp[cbind(myData$ID1, myData$ID2)] <- myData[[curCol]]
  temp[cbind(myData$ID2, myData$ID1)] <- myData[[curCol]]
  write.csv(temp, paste0(outfilePrefix, ".", curCol, ".distances.csv"))
}

#write.table(setdiff(rownames(sampleTab), myData$ID1), "/home/marc/Downloads/forDomMissingSamplesInKinFile.txt", col.names = FALSE, row.names = FALSE, quote = FALSE)
#length(rownames(sampleTab))
#sum(rownames(sampleTab) %in% myData$ID1)
#setdiff(rownames(sampleTab), myData$ID1)
#sum(myData$ID1 %in% rownames(sampleTab))
#sum(myData$ID2 %in% rownames(sampleTab))
#summary(myData$HetConc)
#subset(myData, HetConc > 0.9)
#subset(myData, HetConc < 0.25)
#summary(myData$HomIBS0)
#subset(myData, HomIBS0 > 0.55)
#subset(myData, HomIBS0 < 0.01)
#FID: Family ID for the pair
#ID1: Individual ID for the first individual of the pair
#ID2: Individual ID for the second individual of the pair
#N_SNP: The number of SNPs that do not have missing genotypes in either of the individual
#Z0: Pr(IBD=0) as specified by the provided pedigree data
#Phi: Kinship coefficient as specified by the provided pedigree data
#HetHet: Proportion of SNPs with double heterozygotes (e.g., AG and AG)
#IBS0: Porportion of SNPs with zero IBS (identical-by-state) (e.g., AA and GG)
#Kinship: Estimated kinship coefficient from the SNP data
#Error: Flag indicating differences between the estimated and specified kinship coefficients (1 for error, 0.5 for warning)