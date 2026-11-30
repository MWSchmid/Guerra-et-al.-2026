#!/usr/bin/env Rscript

rm(list=ls())
baseDir <- "/media/pure/SofiaVanMoorsel_Toja"
sampleTabFile <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.csv"
sampleOrderFile <- "/home/marc/Downloads/forGemma.both.sampleOrder.txt"
infileName <- "/home/marc/Downloads/forGemma.both.geno.csv"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results"
scriptDir <- "/media/pure/SofiaVanMoorsel_Toja/scripts"
rm(list=ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
sampleTabFile <- as.character(myarg[argPos+1])
sampleOrderFile <- as.character(myarg[argPos+2])
infileName <- as.character(myarg[argPos+3])
outfilePrefix <- as.character(myarg[argPos+4])

# number of cores
numCoresAvailable <- parallel::detectCores()-2

## load packages silently
suppressPackageStartupMessages({
  library("parallel")
  library("adegenet")
  library("RColorBrewer")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")
  source("/media/mwschmid/myData/MWSchmid/MethAn/MethAnR.R")
})

f.print.message <- function(...) { cat("=== ", format(Sys.time(), "%Y %b %d %X"), paste("===", ...,"\n")) }

################################################################################################
# load data
sampleTab <- read.csv(sampleTabFile, header = TRUE, stringsAsFactors = FALSE, row.names = 1)
snpData <- f.read.file.with.rownames.fast(infileName, compressed = grepl("\\.gz$", infileName), hasHeader = TRUE)
snpData <- snpData[, 3:ncol(snpData)] # the ref/alt columns
sampleOrder <- scan(sampleOrderFile, what = "character")
colnames(snpData) <- sampleOrder
commonSamples <- intersect(rownames(sampleTab), colnames(snpData))
sampleTab <- sampleTab[commonSamples,]
snpData <- snpData[,commonSamples]
snpData[snpData=="./."] <- NA
#snpData <- snpData[sample.int(nrow(snpData), 1e4),]

################################################################################################
### factors
sampleTab$group <- paste0(sampleTab$site, "__", sampleTab$stage)
sampleTab$site <- as.factor(sampleTab$site)
sampleTab$stage <- factor(sampleTab$stage, levels = c("adult", "juvenil"))

################################################################################################
## filter for non-NA by group
numNotNAperGroup <- f.summarize.columns(!is.na(snpData), data.frame(sample=rownames(sampleTab), group = sampleTab$group), sum)
toKeep <- rowSums(numNotNAperGroup >= 5) == length(unique(sampleTab$group))
f.print.message("Keeping", sum(toKeep), "SNPs with at least 5 calls per group.")
snpData <- snpData[toKeep,]

################################################################################################
## clean
numNotNAperGroup <- NULL
toKeep <- NULL
gc()


################################################################################################
GLOBAL_sampleTab <<- sampleTab
GLOBAL_allSitePairs <<- list()
GLOBAL_allSites <<- sort(unique(GLOBAL_sampleTab$site))
for (i in 1:(length(GLOBAL_allSites)-1)) {
  for (j in (i+1):length(GLOBAL_allSites)) {
    GLOBAL_allSitePairs[[paste0(GLOBAL_allSites[i], "_vs_", GLOBAL_allSites[j])]] <- c(as.character(GLOBAL_allSites[i]), as.character(GLOBAL_allSites[j]))
  }
}

################################################################################################
### test for association geno ~ site + stage
f.test.association <- function(x) {
  topTemp <- data.frame(
    site = GLOBAL_sampleTab[names(x), "site"],
    stage = GLOBAL_sampleTab[names(x), "stage"],
    geno = unlist(x)/2, # data frame compatibility # divided by 2 because of gemma scaling
    stringsAsFactors = FALSE, row.names = NULL
  )
  topTemp <- subset(topTemp, !is.na(geno))
  numEntries <- length(GLOBAL_allSitePairs)+length(GLOBAL_allSites)
  out <- rep(NA, numEntries)
  names(out) <- c(names(GLOBAL_allSitePairs), as.character(GLOBAL_allSites))
  ### do all pairwise site comparisons 
  for (curName in names(GLOBAL_allSitePairs)) {
    #curName <- names(GLOBAL_allSitePairs)[1]
    temp <- subset(topTemp, site %in% GLOBAL_allSitePairs[[curName]])
    numCases <- table(temp$geno)
    majorFrac <- max(numCases)/sum(numCases)*100
    if (majorFrac < 90) {
      mod <- as.matrix(anova(glm(geno ~ site, data = temp, family = quasibinomial("logit")), test = "F"))
      out[curName] <- mod["site", "Pr(>F)"]
    } else {
      out[curName] <- NA
    }
  }
  ### do all within-site generation comparisons
  for (curName in GLOBAL_allSites) {
    #curName <- GLOBAL_allSites[1]
    temp <- subset(topTemp, site == curName)
    numCases <- table(temp$geno)
    majorFrac <- max(numCases)/sum(numCases)*100
    if (majorFrac < 90) {
      mod <- as.matrix(anova(glm(geno ~ stage, data = temp, family = quasibinomial("logit")), test = "F"))
      out[curName] <- mod["stage", "Pr(>F)"]
    } else {
      out[curName] <- NA
    }
  }
  return(out)
}
splitIndices <- split(1:nrow(snpData), round(1:nrow(snpData)/10000, 1))
#hurz <- as.data.frame(t(apply(snpData[x,], 1, f.test.association)))
#for (i in 1:nrow(splitData[[1]])) {
#  narf <- f.test.association(splitData[[1]][i,])
#  x <- splitData[[1]][i,]
#}
#results <- lapply(splitData, function (x) as.data.frame(t(apply(x, 1, f.test.association))))
results <- mclapply(splitIndices, function (x) as.data.frame(t(apply(snpData[x,], 1, f.test.association))), mc.cores = numCoresAvailable)
results <- do.call("rbind", results)
rownames(results) <- rownames(snpData) 
write.csv(results, paste0(outfilePrefix, ".test.csv"))
system(paste0("pigz -f -p4 ", outfilePrefix, ".test.csv"))

# filter and summary
pValCols <- grep("^pVal_", colnames(results), value = TRUE)
for (curCol in pValCols) {
  results[[gsub("^pVal_", "fdr_", curCol)]] <- p.adjust(results[[curCol]], "fdr")
}
fdrCols <- grep("^fdr_", colnames(results), value = TRUE)
sigMask <- results[,fdrCols] < 0.1
anySig <- rowSums(sigMask, na.rm = TRUE) > 0
strongest <- results[anySig,, drop = FALSE]
if (nrow(strongest)>0) {
  write.csv(strongest, paste0(outfilePrefix, ".test.strongest.csv"))
  write.table(snpData[rownames(strongest),], paste0(outfilePrefix, ".snp.strongest.tsv"), sep = '\t', quote = FALSE)
  
  out <- rbind(colSums(sigMask, na.rm = TRUE), colMeans(sigMask, na.rm = TRUE))
  rownames(out) <- c("sum", "mean")
  colnames(out) <- gsub(".*_", "", colnames(out))
  write.csv(out, paste0(outfilePrefix, ".summary.csv"))
  print(out)
}







