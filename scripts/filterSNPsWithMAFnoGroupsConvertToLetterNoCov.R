#!/usr/bin/env Rscript

rm(list=ls())
percSamples <- 50 # percent of samples without NA calls
infileName <- "/media/localData/tempSVMtoja/split_109.vcf" # a vcf file
outfileName <- "/media/localData/tempSVMtoja/split_109.csv" # csv outputfile
scriptDir <- "/media/pure/SofiaVanMoorsel_Toja/scripts" # path to the folder that contains commonFunctions.R
keepAllVariants <- FALSE
filterMAF <- FALSE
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
percSamples <- as.numeric(myarg[argPos+1])
infileName <- as.character(myarg[argPos+2])
outfileName <- as.character(myarg[argPos+3])

keepAllVariants <- FALSE
if ("--keepAllVariants" %in% myarg) {
  keepAllVariants <- TRUE
}

filterMAF <- TRUE
if ("--noMAF" %in% myarg) {
  filterMAF <- FALSE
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
metaData <- temp$metaData
genoTypes <- gsub("|", "/", genoTypes, fixed = TRUE)

if (is.vector(genoTypes)) {
  onlyOneEntry <- TRUE
  newRowName <- paste0(metaData[1,"CHROM"], '__', metaData[1,"POS"], "__", metaData[1,"REF"], "__", gsub(",", "_", metaData[1,"ALT"]))
  genoTypes <- matrix(genoTypes, nrow = 1, ncol = length(genoTypes), dimnames = list(newRowName, names(genoTypes)))
  temp <- unlist(metaData[1,c("CHROM", "POS", "REF", "ALT")])
  metaData <- matrix(temp, nrow = 1, ncol = length(temp), dimnames = list(newRowName, names(temp)))
} else {
  metaData[,"ID"] <- paste0(metaData[,"CHROM"], "__", metaData[,"POS"], "__", metaData[,"REF"], "__", gsub(",", "_", metaData[,"ALT"]))#gsub(":", "_", metaData[,"ID"])
  rownames(genoTypes) <- metaData[,"ID"]
  rownames(metaData) <- metaData[,"ID"]
  onlyOneEntry <- FALSE
}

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
  if (!onlyOneEntry) {
    genoTypes <- genoTypes[maskToKeep,,drop=FALSE]
    metaData <- metaData[maskToKeep,,drop=FALSE]
  }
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
  f.print.message("No SNP passed single-genotype filter.")
  quit("no", 0)
}
if (!onlyOneEntry) {
  genoTypes <- genoTypes[maskToKeep,,drop=FALSE]
  metaData <- metaData[maskToKeep,,drop=FALSE]
}

################################################################################################
### filter for NA rate
callRate <- round(rowMeans(!is.na(genoTypes))*100, 2)
maskToKeep <- callRate >= percSamples

if (sum(maskToKeep) == 0) {
  f.print.message("No SNP passed single-genotype filter.")
  quit("no", 0)
}
if (!onlyOneEntry) {
  genoTypes <- genoTypes[maskToKeep,,drop=FALSE]
  metaData <- metaData[maskToKeep,,drop=FALSE]
}


################################################################################################
### MAF filter
if (filterMAF) {
  minorAlleleFrequency <- apply(as.matrix(genoTypes), 1, function(x) f.get.allele.frequency.second.most.abundant(x))
  f.print.message("removing", sum(minorAlleleFrequency <= 5), "sites with MAF < 5 %")
  maskToKeep <- minorAlleleFrequency > 5
  if (sum(maskToKeep) == 0) {
    f.print.message("No SNP passed MAF filter.")
    quit("no", 0)
  }
  if (!onlyOneEntry) {
    genoTypes <- genoTypes[maskToKeep,,drop=FALSE]
    metaData <- metaData[maskToKeep,,drop=FALSE]
  }
}

################################################################################################
### change format to letters
if (!onlyOneEntry) {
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

