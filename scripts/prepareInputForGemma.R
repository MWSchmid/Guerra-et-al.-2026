#!/usr/bin/env Rscript

rm(list=ls())
traitsToUse <- c("height")
sampleTabFile <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.onlyJuvenile.csv"
infileName <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/filt.csv.gz"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/forGemma.juvenile"
providedFreqs <- FALSE
averagePhenotypes <- FALSE

traitsToUse <- unlist(strsplit("verl18,verl19,verl20,verl21,verl22,verl23,verl24,verl25", ","))
sampleTabFile <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.onlyAdult.csv"
infileName <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/filt.csv.gz"
outfilePrefix <- "/media/localData/tempSVMtoja/forGemma.adultVerl"
providedFreqs <- FALSE
averagePhenotypes <- TRUE
rm(list=ls())

## arguments from commandline
myarg <- commandArgs()
argPos <- grep("--args", myarg, fixed = TRUE)
traitsToUse <- unlist(strsplit(myarg[argPos+1], ","))
sampleTabFile <- as.character(myarg[argPos+2])
infileName <- as.character(myarg[argPos+3])
outfilePrefix <- as.character(myarg[argPos+4])
providedFreqs <- "--providedFreqs" %in% myarg
averagePhenotypes <- "--average" %in% myarg

library("data.table")
f.read.file.with.rownames.fast <- function(infileName, columnNames = c(), compressed = FALSE, hasHeader = TRUE) {
  require("data.table")
  if (compressed) {
    out <- fread(cmd=paste("zcat", infileName), data.table = FALSE, header = hasHeader)
  } else {
    out <- fread(infileName, data.table = FALSE, header = hasHeader)
  }
  rownames(out) <- out[,1]
  out[,1] <- NULL
  if (length(columnNames) > 0) {
    colnames(out) <- columnNames
  }
  return(out)
}

################################################################################################
### do it
sampleTab <- read.csv(sampleTabFile, row.names = 1, header = TRUE, stringsAsFactors = FALSE) # see common functions
myData <- f.read.file.with.rownames.fast(infileName, compressed = grepl("\\.gz$", infileName), hasHeader = TRUE)
commonSamples <- intersect(rownames(sampleTab), colnames(myData))
sampleTab <- sampleTab[commonSamples,]
myData <- myData[,commonSamples]

write.table(commonSamples, paste0(outfilePrefix, ".sampleOrder.txt"), row.names = FALSE, col.names = FALSE, quote = FALSE)

################################################################################################
### convert to 0, 1, 2 genotype if not already provided
if (!providedFreqs) {
  translator <- c("./." = NA, "0/0" = 0, "0/1" = 1, "1/1" == 2)
  prevNames <- rownames(myData)
  myData <- apply(myData, 2, function(x) translator[x])
  rownames(myData) <- prevNames
}

################################################################################################
### genotype table, ref and alt are unimportant
genoOut <- data.frame(
  snp = rownames(myData),
  ref = rep("N", nrow(myData)),
  alt = rep("N", nrow(myData)),
  stringsAsFactors = FALSE
)
genoOut <- cbind(genoOut, myData)
write.table(genoOut, paste0(outfilePrefix, ".geno.csv"), quote = FALSE, col.names = FALSE, row.names = FALSE, sep = ',')

################################################################################################
### phenotype table
if (averagePhenotypes) {
  phenoOut <- rowMeans(sampleTab[,traitsToUse], na.rm = TRUE)
  cat("Used average.\n")
} else {
  phenoOut <- sampleTab[,traitsToUse]
}

write.table(phenoOut, paste0(outfilePrefix, ".pheno.tsv"), quote = FALSE, col.names = FALSE, row.names = FALSE, sep = '\t')
