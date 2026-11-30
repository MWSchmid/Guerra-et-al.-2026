#!/usr/bin/env Rscript

rm(list=ls())
sampleTabFile <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/publicSampleTab.withColor.csv"
infileNameOfficial <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/droughtSNPs.complete.csv"
infileNameSNPs <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/officialDroughtSNPs.public.filt.csv.gz"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/officialDroughtSNPsPublic"
rm(list=ls())


## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
sampleTabFile <- as.character(myarg[argPos+1])
infileNameOfficial <- as.character(myarg[argPos+2])
infileNameSNPs <- as.character(myarg[argPos+3])
outfilePrefix <- as.character(myarg[argPos+4])

## load packages silently
suppressPackageStartupMessages({
  library("vegan") # permanova
  library("dendextend") # color labels
  library("nor1mix") # parent-to-offspring vs other distances
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")
  #source(file.path(scriptDir, "commonFunctions.R"))
})

set.seed(333)

################################################################################################
### load data
sampleTab <- read.csv(sampleTabFile, row.names = 1, header = TRUE, stringsAsFactors = FALSE) # see common functions
myTest <- f.read.file.with.rownames.fast(infileNameOfficial, compressed = grepl("\\.gz", infileNameOfficial))
myData <- f.read.file.with.rownames.fast(infileNameSNPs, compressed = grepl("\\.gz", infileNameSNPs))
commonSNPs <- intersect(rownames(myTest), rownames(myData))
myTest <- myTest[commonSNPs,]
myData <- myData[commonSNPs,]

################################################################################################
### check whether ref or alt are associated with healthy individuals
#myTest$healthyAssocWith <- ifelse(myTest$healthy > myTest$damaged, "alt", "ref")
#table(myTest$healthyAssocWith)

translator <- c("0/0" = 0, "0/1" = 0.5, "1/1" = 1, "./." = NA)
myDataFreq <- apply(myData, 2, function(x) translator[x])
rownames(myDataFreq) <- rownames(myData)

################################################################################################
### revert alt/ref in case the healthy allele is the reference allele
mask <- myTest$healthyAssocWith == "ref"
for (curCol in colnames(myDataFreq)) {
  myDataFreq[mask, curCol] <- abs(myDataFreq[mask, curCol] - 1)
}

################################################################################################
### summing up the columns would give now 1/2 healthy alleles
healthyAlleleFraction <- round(colMeans(myDataFreq, na.rm = TRUE)*100, 2)
sampleTab$percResAlleles <- healthyAlleleFraction[rownames(sampleTab)]
outSummary <- aggregate(sampleTab$percResAlleles, by = list(site = sampleTab$Location, pheno = sampleTab$Phenotype), function(x) mean(x, na.rm = TRUE))
colnames(outSummary)[colnames(outSummary)=="x"] <- "percentHealthyAlleles"
write.csv(sampleTab, paste0(outfilePrefix, ".perSampleHA.csv"))
write.csv(outSummary, paste0(outfilePrefix, ".HAsummary.csv"), row.names = FALSE)
summaryByPheno <- aggregate(sampleTab$percResAlleles, by = list(pheno = sampleTab$Phenotype), function(x) mean(x, na.rm = TRUE))
print(summaryByPheno)

################################################################################################
### plot
orderedSites <- unique(sampleTab$Location)
sampleTab$locAndPheno <- paste0(sampleTab$Location, '_', sampleTab$Phenotype)
sampleTab$locAndPheno <- factor(sampleTab$locAndPheno, levels = paste0(rep(orderedSites, each = 2), "_", c("damaged", "healthy")))
sampleTab <- sampleTab[order(sampleTab$locAndPheno),]
forGroupToColor <- unique(sampleTab[,c("color", "locAndPheno")])
groupToColor <- forGroupToColor$color; names(groupToColor) <- forGroupToColor$locAndPheno

sampleTab <- subset(sampleTab, !is.na(percResAlleles))
testRes <- anova(lm(percResAlleles ~ Location + Phenotype + Location:Phenotype, data = sampleTab))
write.csv(testRes, paste0(outfilePrefix, ".percHA.test.csv"))

pdf(paste0(outfilePrefix, ".percHA.boxplot.pdf"), height = 6, width = 14)
layout(matrix(c(1,2), nrow = 1), widths = c(10, 4))
boxplot(sampleTab$percResAlleles ~ sampleTab$locAndPheno, las = 1, xlab = "Location and Phenotype", ylab = paste0("Percent healthy alleles (n = ", nrow(myData),")"), col = groupToColor, xaxt = "n", ylim = c(40,100))
plot.new()
legend("center", fill = groupToColor, legend = names(groupToColor))
invisible(dev.off())

phenoToColor <- c("healthy" = "chartreuse3", "damaged" = "firebrick3")
sampleTab$Pheno <- factor(sampleTab$Pheno, levels = c("healthy", "damaged"))
pdf(paste0(outfilePrefix, ".pheno.percHA.boxplot.pdf"), height = 6, width = 6)
layout(matrix(c(1,2), nrow = 1), widths = c(10, 4))
boxplot(sampleTab$percResAlleles ~ sampleTab$Pheno, las = 1, xlab = "Phenotype", ylab = paste0("Percent healthy alleles (n = ", nrow(myData),")"), col = phenoToColor, xaxt = "n", ylim = c(40,100))
invisible(dev.off())






















