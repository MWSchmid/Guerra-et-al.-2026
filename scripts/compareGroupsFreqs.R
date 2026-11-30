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
### test for association geno ~ site + stage
f.test.association <- function(x) {
  temp <- data.frame(
    site = GLOBAL_sampleTab[names(x), "site"],
    stage = GLOBAL_sampleTab[names(x), "stage"],
    geno = unlist(x)/2, # data frame compatibility # the division by 2 is here because the freqs for GEMMA were scaled to 0..2
    stringsAsFactors = FALSE, row.names = NULL
  )
  temp <- subset(temp, !is.na(geno))
  numCases <- table(temp$geno)
  # only test if the major state does not account for more than 90 %
  majorFrac <- max(numCases)/sum(numCases)*100
  if (majorFrac < 90) {
    mod <- as.matrix(anova(glm(geno ~ site + stage + site:stage, data = temp, family = quasibinomial("logit")), test = "F"))
    totalDeviance <- mod[1,"Resid. Dev"]
    residualDeviance <- mod[c("site", "stage", "site:stage"),"Resid. Dev"]
    devianceChange <- totalDeviance-residualDeviance
    percDev <- round(devianceChange/totalDeviance*100, 5)
    pValue <- mod[c("site", "stage", "site:stage"), "Pr(>F)"]
  } else {
    percDev <- rep(NA, 3)
    pValue <- rep(NA, 3)
  }
  # another out
  countsPerGroup <- aggregate(temp$geno, by = list(group = paste0(temp$site, "__", temp$stage)), function(y) round(mean(as.numeric(y)-1)*100,2))
  out <- c(percDev, pValue, countsPerGroup$x)
  names(out) <- c(paste0("percDev_", c("site", "stage", "int")), paste0("pVal_", c("site", "stage", "int")), countsPerGroup$group)
  return(out)
}

GLOBAL_sampleTab <<- sampleTab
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
percCols <- grep("^percDev_", colnames(results), value = TRUE)
pValCols <- grep("^pVal_", colnames(results), value = TRUE)
for (curCol in pValCols) {
  results[[gsub("^pVal_", "fdr_", curCol)]] <- p.adjust(results[[curCol]], "fdr")
}
fdrCols <- grep("^fdr_", colnames(results), value = TRUE)
sigMask <- (results[,percCols] > 20) & (results[,fdrCols] < 0.05)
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







