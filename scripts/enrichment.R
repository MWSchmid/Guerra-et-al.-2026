#!/usr/bin/env Rscript

rm(list = ls())
infileNamePannzer <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/Bhaga.Pannzer.simplified.csv.gz"
testSetFile <- "/media/localData/tempSVMtoja/genesInRegion.txt"
referenceSetFile <- "/media/localData/tempSVMtoja/referenceGenes.txt"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/enrichment/genesInRegion"
rm(list = ls())

## arguments from commandline
myarg <- commandArgs()
argPos <- grep("--args", myarg, fixed = TRUE)
infileNamePannzer <- as.character(myarg[argPos+1])
testSetFile <- as.character(myarg[argPos+2])
referenceSetFile <- as.character(myarg[argPos+3])
outfilePrefix <- as.character(myarg[argPos+4])

# packages
options(java.parameters = "-Xmx14g")
suppressPackageStartupMessages({
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")
})

#########################################################################################
# load data
testSet <- scan(testSetFile, what = "character")
referenceSet <- scan(referenceSetFile, what = "character")
myAnnot <- read.csv(infileNamePannzer, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
gene2term4topGO <- lapply(myAnnot$BP, function(x) unlist(strsplit(x, ";")))
names(gene2term4topGO) <- rownames(myAnnot)

#########################################################################################
# GO enrichment
hurz <- f.topGO.wrapper(referenceSet, testSet, gene2term4topGO, dirname(outfilePrefix), prefix = basename(outfilePrefix), onto = "BP", minNodeSize = 1)
hurz <- f.topGO.wrapper(referenceSet, testSet, gene2term4topGO, dirname(outfilePrefix), prefix = basename(outfilePrefix), onto = "BP", minNodeSize = 5)








