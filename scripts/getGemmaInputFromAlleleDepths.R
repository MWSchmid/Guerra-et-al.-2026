#!/usr/bin/env Rscript

rm(list=ls())
infileNameLabels <- "/media/localData/tempSVMtoja/sampleOrder.txt"
infileNameAlleleDepths <- "/media/localData/tempSVMtoja/alleleDepthPassed.tsv"
outfileName <- "/media/localData/tempSVMtoja/forGemmaAlleleFreqs.csv"
rm(list=ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
infileNameLabels <- as.character(myarg[argPos+1])
infileNameAlleleDepths <- as.character(myarg[argPos+2])
outfileName <- as.character(myarg[argPos+3])

library("parallel")
library("data.table")
f.read.file.without.rownames.fast <- function(infileName, columnNames = c(), compressed = FALSE, hasHeader = TRUE) {
  require("data.table")
  if (compressed) {
    out <- fread(cmd=paste("zcat", infileName), data.table = FALSE, header = hasHeader)
  } else {
    out <- fread(infileName, data.table = FALSE, header = hasHeader)
  }
  if (length(columnNames) > 0) {
    colnames(out) <- columnNames
  }
  return(out)
}

################################################################################################
### load data
myLabels <- scan(infileNameLabels, what = "character")
myData <- f.read.file.without.rownames.fast(infileNameAlleleDepths, compressed = FALSE, hasHeader = FALSE)
rownames(myData) <- paste0(myData$V1, "__", myData$V2)
myData$V1 <- myData$V2 <- myData$V3 <- myData$V4 <- NULL
colnames(myData) <- myLabels

################################################################################################
### convert to depths between 0 and 2
f.get.one.entry <- function(y) {
  both <- as.numeric(y)
  return(both[2]/sum(both)*2)
}
f.get.depths <- function(x) {
  temp <- strsplit(x, ",")
  out <- unlist(lapply(temp, f.get.one.entry))
  return(out)
}
out <- as.data.frame(mclapply(myData, f.get.depths, mc.cores = 30))
dimnames(out) <- dimnames(myData)
write.csv(out, outfileName, quote = FALSE)

  