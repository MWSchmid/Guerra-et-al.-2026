#!/usr/bin/env Rscript

rm(list=ls())
infileNameLabels <- "/media/localData/tempSVM/uniquePrefix.txt"
infileNameKinship <- "/media/localData/tempSVM/kmers_table.kinship"
outfileName <- "/media/localData/tempSVM/kmers.distances.csv"
rm(list=ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
infileNameLabels <- as.character(myarg[argPos+1])
infileNameKinship <- as.character(myarg[argPos+2])
outfileName <- as.character(myarg[argPos+3])

################################################################################################
### load data
myLabels <- scan(infileNameLabels, what = "character")
myData <- read.table(infileNameKinship, stringsAsFactors = FALSE, header = FALSE)
rownames(myData) <- myLabels
colnames(myData) <- myLabels
myDist <- 1-myData
write.csv(myDist, outfileName)