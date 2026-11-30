#!/usr/bin/env Rscript

rm(list=ls())
minCov <- 30 # minimal coverage
maxCov <- 10000 # maximal coverage
percSamples <- 80 # percent of samples without NA calls
infileName <- "/media/mwschmid/myData/MWSchmid/Ramona_knotweed/GitIgnore_results_ampli/probes.bcftools.snps.vcf.gz" # a vcf file
outfileName <- "/media/mwschmid/myData/MWSchmid/Ramona_knotweed/GitIgnore_results_ampli/probes.bcftools.filt.letters.csv" # csv outputfile
scriptDir <- "/media/mwschmid/myData/MWSchmid/Ramona_knotweed/scripts" # path to the folder that contains commonFunctions.R
keepAllVariants <- FALSE
filterMAF <- FALSE
setLowCovToNA <- TRUE
addRef <- FALSE
convertToLetter <- TRUE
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
minCov <- as.numeric(myarg[argPos+1])
maxCov <- as.numeric(myarg[argPos+2])
percSamples <- as.numeric(myarg[argPos+3])
infileName <- as.character(myarg[argPos+4])
outfileName <- as.character(myarg[argPos+5])
if (minCov < 1) { minCov <- 1 }

keepAllVariants <- FALSE
if ("--keepAllVariants" %in% myarg) {
  keepAllVariants <- TRUE
}

filterMAF <- TRUE
if ("--noMAF" %in% myarg) {
  filterMAF <- FALSE
}

setLowCovToNA <- TRUE
if ("--reportLowCov" %in% myarg) {
  setLowCovToNA <- FALSE
}

addRef <- FALSE
if ("--addRefAs" %in% myarg) {
  addRef <- TRUE
  refName <- myarg[which(myarg == "--addRefAs") + 1]
}

convertToLetter <- TRUE
if ("--keepNumeric" %in% myarg) {
  convertToLetter <- FALSE
}

### THIS WAS COMMAND LINE PARSING
################################################################################################
################################################################################################
################################################################################################

## load packages silently
suppressPackageStartupMessages({
  library("vcfR")
  source(file.path(scriptDir, "commonFunctions.R"))
})

################################################################################################
### load data
temp <- f.read.vcf.file(infileName)  # see functionsForVCFs.R
genoTypes <- temp$genoTypes
snpCoverage <- temp$snpCoverage
metaData <- temp$metaData
genoTypes <- gsub("|", "/", genoTypes, fixed = TRUE)

if (is.vector(genoTypes)) {
  newRowName <- paste0(metaData[1,"CHROM"], '__', metaData[1,"POS"], "__", metaData[1,"REF"], "__", metaData[1,"ALT"])
  genoTypes <- matrix(genoTypes, nrow = 1, ncol = length(genoTypes), dimnames = list(newRowName, names(genoTypes)))
  snpCoverage <- matrix(snpCoverage, nrow = 1, ncol = length(snpCoverage), dimnames = list(newRowName, names(snpCoverage)))
  temp <- unlist(metaData[1,c("CHROM", "POS", "REF", "ALT")])
  metaData <- matrix(temp, nrow = 1, ncol = length(temp), dimnames = list(newRowName, names(temp)))
} else {
  metaData[,"ID"] <- paste0(metaData[,"CHROM"], "__", metaData[,"POS"], "__", metaData[,"REF"], "__", metaData[,"ALT"])#gsub(":", "_", metaData[,"ID"])
  rownames(genoTypes) <- metaData[,"ID"]
  rownames(snpCoverage) <- metaData[,"ID"]
  rownames(metaData) <- metaData[,"ID"]
}

################################################################################################
### filter by coverage
snpCoverage[(snpCoverage < minCov) | (snpCoverage > maxCov)] <- NA
percNoNA <- rowMeans(!is.na(snpCoverage))*100
maskToKeep <- percNoNA > percSamples

if (sum(maskToKeep) == 0) {
  f.print.message("No SNP passed the filter, no output.")
  quit("no", 0)
} else {
  f.print.message("% NA sample filter, keeping", sum(maskToKeep), "SNPs.")
}

snpCoverage <- snpCoverage[maskToKeep,, drop=FALSE]
genoTypes <- genoTypes[maskToKeep,, drop=FALSE]
metaData <- metaData[maskToKeep,, drop=FALSE]

################################################################################################
### keep only sites with two variants
if (!keepAllVariants) {
  f.print.message("WARNING, this is a modified filter that removes sites with more than two variants!")
  maskToKeep <- apply(genoTypes, 1, function(x) sum(grepl("2|3|4|5|6|7|8|9", x))) == 0
  f.print.message("Removing", sum(!maskToKeep), "sites with more than two variants.")
  if (sum(maskToKeep) == 0) {
    f.print.message("No SNP passed the only-two-variants filter, no output.")
    quit("no", 0)
  }
  snpCoverage <- snpCoverage[maskToKeep,, drop=FALSE]
  genoTypes <- genoTypes[maskToKeep,, drop=FALSE]
  metaData <- metaData[maskToKeep,, drop=FALSE]
}

################################################################################################
### quick check, how many sites have all three genotypes, remove unique genotype entries
#numHomVarCall <- apply(genoTypes, 1, function(x) )
genoVars <- apply(genoTypes, 1, function(x) paste0(sort(unique(x[!is.na(x)])), collapse = '|'))
table(genoVars)
numGenosPerSite <- apply(genoTypes, 1, function(x) length(unique(x[!is.na(x)])))
table(numGenosPerSite)
f.print.message("removing", sum(numGenosPerSite == 1), "sites with only one genotype.")
maskToKeep <- numGenosPerSite>1

if (sum(maskToKeep) == 0) {
  f.print.message("No SNP left after single-genotype filter, no output.")
  quit("no", 0)
}
snpCoverage <- snpCoverage[maskToKeep,, drop=FALSE]
genoTypes <- genoTypes[maskToKeep,, drop=FALSE]
metaData <- metaData[maskToKeep,, drop=FALSE]

################################################################################################
### MAF filter
if (filterMAF) {
  minorAlleleFrequency <- apply(as.matrix(genoTypes), 1, function(x) f.get.allele.frequency.second.most.abundant(x))
  f.print.message("removing", sum(minorAlleleFrequency <= 5), "sites with MAF < 5 %")
  maskToKeep <- minorAlleleFrequency > 5
  snpCoverage <- snpCoverage[maskToKeep,, drop=FALSE]
  genoTypes <- genoTypes[maskToKeep,, drop=FALSE]
  metaData <- metaData[maskToKeep,, drop=FALSE]
  if (sum(maskToKeep) == 0) {
    f.print.message("No SNP left after MAF filter, no output.")
    quit("no", 0)
  }
}

range(snpCoverage, na.rm = TRUE)
summaryForRamona <- apply(snpCoverage, 2, function(x) {temp <- summary(x); if (length(temp)==6) {temp <- c(temp, 0)}; return(temp)})
rownames(summaryForRamona) <- c("min", "1stQuart", "median", "mean", "3rdQuart", "max", "NA")
write.csv(summaryForRamona, "/media/mwschmid/myData/MWSchmid/Ramona_knotweed/report/ampliSeq_coverageSummaryAtFilteredSNPs.csv")

################################################################################################
f.histogram <- function(x, y = c(), xName = "", useFreq = FALSE, doNotShowSummary = FALSE, useLog = FALSE, ...) 
{
  if (length(x) == length(y)) {
    toPlot <- list(x = x, y = y)
    class(toPlot) <- "density"
  } else {
    toPlot <- density(x)
  }
  if (useFreq) { 
    toPlot$y <- toPlot$y * length(x)
  }
  if (useLog) {
    if (useFreq) { toPlot$y <- log2(toPlot$y+1) }
    else { cat("log only possible for useFreq = TRUE\n") }
  }
  par(mar = c(5,4,1,1))
  plot(
    toPlot,
    #main = "",
    bty = "n",
    xaxs = "r",
    yaxs = "r",
    xlab = xName,
    ylab = "",
    las = 1,
    cex = 0.4,
    tck = 0.01,
    ...
  )
  if (!doNotShowSummary) {
    text(
      par("usr")[1] + par("usr")[2]/15,
      par("usr")[4] - par("usr")[4]/15,
      adj = c(0,1),
      labels = paste(c("median:", "mean:", "sd:"),
                     c(round(median(x), digits = 3),
                       round(mean(x), digits = 3),
                       round(sd(x), digits = 3)),
                     collapse = "\n", sep=" ")
    )
  }
}

#callRate <- round(rowMeans(!is.na(genoTypes))*100,2)
#pdf("/media/mwschmid/myData/MWSchmid/Ramona_knotweed/report/ampliSeq.callRate.pdf", height = 4, width = 4)
#f.histogram(callRate, xName = "Callrate in % (after filter)", main = "")
#invisible(dev.off())

################################################################################################
### change format to letters
if (setLowCovToNA) {
  genoTypes[is.na(snpCoverage)] <- "./."
}

if (nrow(metaData) > 1) {
  allVars <- apply(metaData[,c("REF", "ALT")], 1, function(x) {out <- c(x[1], unlist(strsplit(x[2], ','))); return(out)})
  if (is.matrix(allVars)) {
    allVars <- as.list(as.data.frame(allVars, stringsAsFactors = FALSE))
  }
  names(allVars) <- rownames(metaData)#paste0(metaData[,"CHROM"], '_', metaData[,"POS"])
} else {
  temp <- c(metaData[,"REF"], unlist(strsplit(metaData[,"ALT"], ',')))
  allVars <- list(hurz = temp)
  names(allVars) <- rownames(metaData)
}

genoTypes[is.na(genoTypes)] <- "./."

if (!convertToLetter) {
  out <- as.data.frame(genoTypes)
} else {
  outList <- list()
  numDone <- 0
  for (curRow in rownames(genoTypes)) {
    numDone <- numDone + 1
    if ((numDone %% 1000) == 0) {
      cat("#")
    }
    if ((numDone %% 10000) == 0) {
      cat("\n")
    }
    curVars <- allVars[[curRow]]
    outList[[curRow]] <- sapply(genoTypes[curRow, ], function(y) {temp <- unlist(strsplit(y, "/")); if (sum(temp=='.')>0) {out <- "N/N"} else {out <- paste0(curVars[as.numeric(temp)+1], collapse = "/")}; return(out)})
  }
  cat("\n")
  out <- as.data.frame(do.call("rbind", outList), stringsAsFactors = FALSE)
}

if (addRef) {
  out[[refName]] <- paste0(metaData[, "REF"], "/", metaData[, "REF"])
}

write.csv(out, outfileName, quote = FALSE)

