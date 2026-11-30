#!/usr/bin/env Rscript

rm(list = ls())
infileNameSNPtoGenes <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/forGemmaDepths.adultVerl.snpToGene.csv"
infileNameSNPs <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/forGemmaDepths.adultVerl.ullm.sig.csv"
infileNameGenes <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/forGemmaDepths.adultVerl.sigGenes.annot.csv"
outfileName <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/forGemmaDepths.adultVerl.tableForSI.csv"
rm(list = ls())

## arguments from commandline
myarg <- commandArgs()
argPos <- grep("--args", myarg, fixed = TRUE)
infileNameSNPtoGenes <- as.character(myarg[argPos+1])
infileNameSNPs <- as.character(myarg[argPos+2])
infileNameGenes <- as.character(myarg[argPos+3])
outfileName <- as.character(myarg[argPos+4])

# packages
options(java.parameters = "-Xmx14g")
suppressPackageStartupMessages({
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")
})

#########################################################################################
# load data
mySNPs <- read.csv(infileNameSNPs, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
myGenes <- read.csv(infileNameGenes, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
myTrans <- read.csv(infileNameSNPtoGenes, row.names = 1, header = TRUE, stringsAsFactors = FALSE)

withGenes <- intersect(rownames(mySNPs), rownames(myTrans))
mySNPs$geneID <- "none"
mySNPs[withGenes,"geneID"] <- myTrans[withGenes, "gene"]

for (toAdd in colnames(myGenes)) {
  mySNPs[[toAdd]] <- "none"
  mySNPs[withGenes, toAdd] <- myGenes[myTrans[withGenes, "gene"], toAdd]
}

toReport <- c("chrom", "pos", "p_wald", "p_lrt", "p_score", "geneID", colnames(myGenes))
out <- mySNPs[,toReport]
write.csv(out, outfileName, row.names = FALSE)






