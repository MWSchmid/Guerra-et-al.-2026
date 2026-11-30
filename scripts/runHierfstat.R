#!/usr/bin/env Rscript

rm(list = ls())
#columnToUse <- c("site", "stage")
columnToUse <- "stage"
sampleTabInfile <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.csv"
snpInfile <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/filt.csv.gz"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/filt.hierfstat"
scriptDir <- "/media/pure/SofiaVanMoorsel_Toja/scripts"
rm(list = ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
columnToUse <- unlist(strsplit(as.character(myarg[argPos+1]), ","))
sampleTabInfile <- as.character(myarg[argPos+2])
snpInfile <- as.character(myarg[argPos+3])
outfilePrefix <- as.character(myarg[argPos+4])

# packages
suppressPackageStartupMessages({
  library("adegenet")
  library("hierfstat")
  library("pegas")
  source(file.path(scriptDir, "commonFunctions.R"))
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")
})

set.seed(333)

#########################################################################################
# load data
sampleTab <- read.csv(sampleTabInfile, stringsAsFactors = FALSE, row.names = 1, comment.char = "%")
snpData <- f.read.file.with.rownames.fast(snpInfile, compressed = grepl("gz$", snpInfile))
#rownames(sampleTab) <- paste0("sample_", rownames(sampleTab))
common <- intersect(rownames(sampleTab), colnames(snpData))
sampleTab <- sampleTab[rownames(sampleTab) %in% common,]
snpData <- snpData[,rownames(sampleTab)]

if (length(columnToUse) > 1) {
  sampleTab$popFactor <- apply(sampleTab[,columnToUse], 1, function(x) paste0(x, collapse = "_"))
} else {
  sampleTab$popFactor <- sampleTab[[columnToUse]]
}

f.print.message("loaded")
print(table(sampleTab$popFactor))

################################################################################################
## sample 10 %
snpData <- snpData[rowSums(snpData=="./.")==0,]
if (nrow(snpData) > 2.5e4) {
  f.print.message("sampling 25 k")
  snpData <- snpData[sample.int(nrow(snpData), 2.5e4),]
}

gc()

################################################################################################
## summaries
snpData <- as.matrix(t(snpData))
snpData <- gsub("/", "", snpData)
snpData[snpData == ".."] <- NA
colnames(snpData) <- gsub('.', "__", colnames(snpData), fixed = TRUE)

agData <- df2genind(snpData, sep = "", ncode = 2, ploidy = 2, pop = sampleTab$popFactor)
#forHierStat <- genind2hierfstat(agData)

# From Tere: Second, we obtained overall F st and pairwise F st values using the functions wc and genet.dist, respectively from the package hierfstat,
# and calculated the confidence intervals of the pairwise F st values using the function boot.ppfst, from the same package, with 999 permutations to
# determine whether F st values were significantly different from zero, that is, to find evidence of significant population differentiation.
f.print.message("Using hard-coded difference")
overall <- hierfstat::wc(agData)
f.print.message("Overall Fst =", overall$FST, "| FIS = ", overall$FIS)
bootTest <- boot.ppfst(agData)
upperLimit <- bootTest$ul["juvenil", "adult"]
lowerLimit <- bootTest$ll["juvenil", "adult"]
f.print.message("boot.ppfst lower and upper limit:", lowerLimit, upperLimit)



















