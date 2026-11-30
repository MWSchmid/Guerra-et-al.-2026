#!/usr/bin/env Rscript

rm(list=ls())
snpInfile <- "/media/pure/Pure_MarketStudy/GitIgnore_results/sms.snps.csv"
outfileName <- "/media/pure/Pure_MarketStudy/GitIgnore_results/sms.dist.csv"
rm(list=ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
snpInfile <- as.character(myarg[argPos+1])
outfileName <- as.character(myarg[argPos+2])

## load packages silently
suppressPackageStartupMessages({
  library("methods")
  library("data.table")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")
})

################################################################################################
### load data
snpData <- f.read.file.with.rownames.fast(snpInfile)
snpData[(snpData == "..")|(snpData == "./.")] <- NA

################################################################################################
### DOUBLE CHECK THAT THE DATA ARE NOT NUMERIC!
if (is.numeric(snpData)) {
  f.print.message("ERROR: encountered numeric SNPs.")
  quit("no", 1)
}

################################################################################################
### calculate distance, report the sum (0 if both alleles the same, 0.5 if one or more but not all the same, 1 if none the same)
separator <- ''
if (sum(apply(snpData, 2, function(x) sum(grepl("/", x)))) == (nrow(snpData)*ncol(snpData)-sum(is.na(snpData)))) {
  separator <- '/'
}
f.print.message(paste0("using '", separator, "' as separator"))
forGenotypeLookup <- as.character(c(".", 0:9)) # NOTE that 9 is the maximum if you use an empty separator
forLookupTable <- c()
for(gtA in forGenotypeLookup) {
  for (gtB in forGenotypeLookup) {
    forLookupTable <- c(forLookupTable, paste0(gtA, separator, gtB))
  }
}

genotypeLookup <- matrix(NA, nrow = length(forLookupTable), ncol = length(forLookupTable), dimnames = list(forLookupTable, forLookupTable))
for(gtA in forLookupTable) {
  for (gtB in forLookupTable) {
    genotypeLookup[gtA, gtB] <- f.get.genotype.distance(gtA, gtB, separator)
  }
}

commonSamples <- colnames(snpData)
binSnpCov <- !is.na(snpData)
diffSum <- matrix(NA, nrow = length(commonSamples), ncol = length(commonSamples), dimnames = list(commonSamples, commonSamples))
matchCount <- matrix(NA, nrow = length(commonSamples), ncol = length(commonSamples), dimnames = list(commonSamples, commonSamples))
counter <- 0
if (nrow(snpData) == 1) {
  f.print.message("Warning: just one snp.")
  for (i in 1:(length(commonSamples)-1)) {
    sampleA <- commonSamples[i]
    for (j in (i+1):length(commonSamples)) {
      sampleB <- commonSamples[j]
      if (sum(binSnpCov[1,c(sampleA, sampleB)]) == 2) {
        matchCount[sampleA, sampleB] <- 1
        diffSum[sampleA, sampleB] <- genotypeLookup[snpData[1,sampleA], snpData[1,sampleB]]
      }
    }
  }
} else {
  for (i in 1:(length(commonSamples)-1)) {
    sampleA <- commonSamples[i]
    for (j in (i+1):length(commonSamples)) {
      sampleB <- commonSamples[j]
      commonMask <- rowSums(binSnpCov[,c(sampleA, sampleB)]) == 2
      if (sum(commonMask) == 0) { next }
      forDist <- snpData[commonMask, c(sampleA, sampleB)]
      if (is.vector(forDist)) {
        matchCount[sampleA, sampleB] <- 1
        diffSum[sampleA, sampleB] <- genotypeLookup[forDist[sampleA], forDist[sampleB]]
      } else {
        matchCount[sampleA, sampleB] <- nrow(forDist)
        #curDiffSum <- apply(forDist, 1, function(x) genotypeLookup[x[1], x[2]])
        #a <- matrix(1:9, nrow = 3, dimnames = list(c("3", "2", "1"), c("3", "2", "1")))
        #b <- matrix(as.character(sample(1:3, 8, TRUE)), nrow = 4)
        #a[b]
        curDiffSum <- genotypeLookup[as.matrix(forDist)]
        diffSum[sampleA, sampleB] <- sum(curDiffSum)
      }
      #counter <- counter+1
      #if (counter %% 10000 == 0) {
      #  cat('#\n')
      #} else {
      #  if (counter %% 100 == 0) {
      #    cat('#')
      #  }
      #}
    }
  }
  #cat('\n')
}

snpDist <- diffSum/matchCount
write.csv(snpDist, file = outfileName, row.names = TRUE)
if (grepl("\\.csv$", outfileName)) {
  write.csv(matchCount, file = gsub("\\.csv$", ".matchCount.csv", outfileName), row.names = TRUE)
}


