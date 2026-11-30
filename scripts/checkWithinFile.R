#!/usr/bin/env Rscript

rm(list=ls())
sampleTabFile <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.csv"
chromSizesFile <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/chromSizes.txt"
infileName <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/withinDiffFreqDepths.test.csv.gz"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/withinDiffFreqDepths"
rm(list=ls())

## arguments from commandline
myarg <- commandArgs()
argPos <- grep("--args", myarg, fixed = TRUE)
sampleTabFile <- as.character(myarg[argPos+1])
chromSizesFile <- as.character(myarg[argPos+2])
infileName <- as.character(myarg[argPos+3])
outfilePrefix <- as.character(myarg[argPos+4])

source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")

################################################################################################
### load
sampleTab <- read.csv(sampleTabFile, header = TRUE, stringsAsFactors = FALSE, row.names = 1)
siteToColorTab <- unique(sampleTab[,c("site", "color")])
siteToColor <- siteToColorTab$color; names(siteToColor) <- siteToColorTab$site
genomeSize <- read.csv(chromSizesFile, header = TRUE, stringsAsFactors = FALSE)
genomeSize <- genomeSize[order(genomeSize$size, decreasing = TRUE),]
myData <- f.read.file.with.rownames.fast(infileName, compressed = grepl("\\.gz$", infileName), hasHeader = TRUE)
numTested <- nrow(myData)

################################################################################################
# subset already a bit
toKeep <- rowSums(myData<0.00001, na.rm = TRUE)>0
f.print.message("Keeping", sum(toKeep), "SNPs with at least one P < 0.00001")
myData <- myData[toKeep, ]
#myData$chrom <- unlist(lapply(strsplit(rownames(myData), "__"), function(x) x[1]))
#myData$pos <- as.numeric(unlist(lapply(strsplit(rownames(myData), "__"), function(x) x[2])))
#genomeSize <- subset(genomeSize, size > 5e6)
#myData <- subset(myData, chrom %in% genomeSize$chrom)

################################################################################################
# table for the pairwise sites
siteCols <- grep("_vs_", colnames(myData), value = TRUE)
allSites <- sort(unique(unlist(strsplit(siteCols, "_vs_"))))
out <- matrix(NA, nrow = length(allSites), ncol = length(allSites), dimnames = list(allSites, allSites))
for (curPair in siteCols) {
  temp <- unlist(strsplit(curPair, "_vs_"))
  numSig <- sum(myData[[curPair]] < 0.00001, na.rm = TRUE)
  out[temp[1], temp[2]] <- round(numSig/numTested*100, 6)
}
write.csv(out, paste0(outfilePrefix, ".sitePairs.csv"))
forPlot <- out

################################################################################################
# table for the pairwise sites
withinCols <- setdiff(colnames(myData), siteCols)
out <- data.frame(
  site = withinCols,
  percSig = round(colSums(myData[,withinCols] < 0.00001, na.rm = TRUE)/numTested*100, 6)
)
write.csv(out, paste0(outfilePrefix, ".withinSite.csv"), row.names = FALSE)
forPlot[cbind(out$site, out$site)] <- out$percSig
forPlot[lower.tri(forPlot)] <- t(forPlot)[lower.tri(t(forPlot))]  

################################################################################################
# plot the differences in a heatmap
pdf(paste0(outfilePrefix, ".heatmap.pdf"), height = 10, width = 10)
gplots::heatmap.2(forPlot, col = viridis::magma(31), trace="none", scale = "none", margins = c(15,15), ColSideColors = siteToColor[colnames(forPlot)], RowSideColors = siteToColor[colnames(forPlot)])
invisible(dev.off())


#mean(forPlot[lower.tri(forPlot)])
#mean(diag(forPlot))
#range(forPlot[lower.tri(forPlot)])
#range(diag(forPlot))


