#!/usr/bin/env Rscript

rm(list=ls())
infileName <- "/media/localData/tempSVMtoja/split_0.depth" # a vcf file
outfileName <- "/media/localData/tempSVMtoja/split_0.cov" # csv outputfile
scriptDir <- "/media/pure/SofiaVanMoorsel_Toja/scripts" # path to the folder that contains commonFunctions.R
rm(list=ls())

################################################################################################
################################################################################################
################################################################################################
### THIS IS COMMAND LINE PARSING

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
infileName <- as.character(myarg[argPos+1])
outfileName <- as.character(myarg[argPos+2])

### THIS WAS COMMAND LINE PARSING
################################################################################################
################################################################################################
################################################################################################

library("data.table")

myData <- fread(infileName, data.table = FALSE, header = TRUE, sep = ";")

f.get.cov <- function(x) {
  return(unlist(lapply(strsplit(x, ","), function(y) sum(as.numeric(y)))))
}

myData <- as.matrix(myData[,5:ncol(myData)])
myCov <- t(apply(myData, 1, f.get.cov))

out <- data.frame(
  sample = colnames(myCov),
  covSum = colSums(myCov),
  numNotZero = colSums(myCov>0),
  numTot = rep(nrow(myCov), ncol(myCov)),
  stringsAsFactors = FALSE
)

write.csv(out, outfileName, quote = FALSE, row.names = FALSE)