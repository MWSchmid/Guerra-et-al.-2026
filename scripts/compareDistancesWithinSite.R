#!/usr/bin/env Rscript

rm(list=ls())
scriptDir <- "/media/pure/SofiaVanMoorsel_Toja/scripts"
designTable <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.csv"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/distances"
allDistanceFiles <- list.files("/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results", "distances.csv", full.names = TRUE)
rm(list=ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
designTable <- as.character(myarg[argPos+1])
outfilePrefix <- as.character(myarg[argPos+2])
imputeNA <- ifelse(myarg[argPos+3] == "yes", TRUE, FALSE)
allDistanceFiles <- myarg[argPos+4:length(myarg)]
allDistanceFiles <- grep("Distance.*\\.csv$|Distance\\.csv$|distance.*\\.csv$|distance\\.csv$|dist\\.csv$|distances\\.csv$", allDistanceFiles, value = TRUE)
print(allDistanceFiles)

## load packages silently
suppressPackageStartupMessages({
  library("vegan") # permanova
  library("dendextend") # color labels
  source(file.path(scriptDir, "commonFunctions.R"))
})

################################################################################################
### load data
sampleTab <- read.csv(designTable, row.names = 1, header = TRUE, stringsAsFactors = FALSE) # see common functions
allDistances <- lapply(allDistanceFiles, function(x) read.csv(x, header = TRUE, row.names = 1, stringsAsFactors = FALSE))
names(allDistances) <- gsub("king\\.", "", gsub("\\.dist.*", "", basename(allDistanceFiles)))
commonSamples <- intersect(Reduce(intersect, lapply(allDistances, rownames)), rownames(sampleTab))
cat("Using", length(commonSamples), "common samples.\n")
sampleTab <- sampleTab[commonSamples,]

for (curSet in names(allDistances)) {
  temp <- as.matrix(allDistances[[curSet]])
  diag(temp) <- 0
  temp[lower.tri(temp)] <- t(temp)[lower.tri(t(temp))]  
  allDistances[[curSet]] <- temp[commonSamples,commonSamples]
}

##########################################################################################
### compare everything to each other
allSets <- names(allDistances)
allSites <- unique(sampleTab$site)

allTests <- list()
for (i in 1:(length(allSets)-1)) {
  for (j in (i+1):length(allSets)) {
    first <- allSets[i]
    second <- allSets[j]
    firstData <- allDistances[[first]]
    secondData <- allDistances[[second]]
    # check for each population
    for (curSite in allSites) {
      selSamples <- rownames(sampleTab)[sampleTab$site == curSite]
      firstDataSub <- firstData[selSamples, selSamples]
      secondDataSub <- secondData[selSamples, selSamples]
      testRes <- mantel(firstDataSub, secondDataSub, permutations=999)
      out <- c(first, second, curSite, testRes$statistic, testRes$signif, NA, length(selSamples))
      allTests[[paste0(first, '_', second, '_', curSite)]] <- out
    }
  }
}
allTests <- do.call("rbind", allTests)
colnames(allTests) <- c("first", "second", "site", "statistic", "pValue", "FDR", "numSamples")
rownames(allTests) <- NULL
allTests <- as.data.frame(allTests, stringsAsFactors = FALSE)
allTests$statistic <- as.numeric(allTests$statistic)
allTests$pValue <- as.numeric(allTests$pValue)
allTests$FDR <- p.adjust(allTests$pValue, "fdr")
if (sum(allTests$FDR>0.001) == 0) {
  cat("All tests are significant.\n")
} else {
  cat("Not all tests are equally significant, check in detail.\n") # was not the case
}
write.csv(allTests, paste0(outfilePrefix, ".allMantelTests.csv"), row.names = FALSE, quote = FALSE)

### plot the correlation values for all the pairs
allTests$combination <- paste0(allTests$first, "_", allTests$second)
pdf(paste0(outfilePrefix, ".distanceCorrelations.pdf"), height = 7, width = 8)
par(oma = c(0,0,0,0), mar = c(10,5,1,1))
boxplot(statistic ~ combination, data = allTests, las = 2, xlab = "", ylab = "Correlation between within-site distances")
invisible(dev.off())
#length(unique(allTests$combination))

##########################################################################################
### change to long format and indicate if mother<>offspring, within mother, within offspring
allDistancesLong <- list()
for (curSet in names(allDistances)) {
  myDataMat <- as.matrix(allDistances[[curSet]])
  myDataMat[lower.tri(myDataMat, diag = TRUE)] <- NA
  myDataLong <- data.frame(
    pwDist = as.vector(myDataMat),
    sampleA = rep(rownames(myDataMat), ncol(myDataMat)),
    sampleB = rep(colnames(myDataMat), each = nrow(myDataMat)),
    stringsAsFactors = FALSE
  )
  myDataLong <- subset(myDataLong, !is.na(pwDist))
  ### add infos
  myDataLong$popA <- sampleTab[myDataLong$sampleA, "site"]
  myDataLong$popB <- sampleTab[myDataLong$sampleB, "site"]
  myDataLong$stageA <- sampleTab[myDataLong$sampleA, "stage"]
  myDataLong$stageB <- sampleTab[myDataLong$sampleB, "stage"]
  myDataLong$distanceType <- "none"
  #myDataLong$distanceType[(myDataLong$popA == myDataLong$popB) & (myDataLong$stageA != myDataLong$stageB)] <- "withinSiteBetweenStages"
  #myDataLong$distanceType[(myDataLong$popA == myDataLong$popB) & (myDataLong$stageA == "adult") & (myDataLong$stageB == "adult")] <- "withinSiteWithinAdult"
  #myDataLong$distanceType[(myDataLong$popA == myDataLong$popB) & (myDataLong$stageA == "juvenil") & (myDataLong$stageB == "juvenil")] <- "withinSiteWithinJuvenile"
  #myDataLong$distanceType[(myDataLong$popA != myDataLong$popB) & (myDataLong$stageA != myDataLong$stageB)] <- "betweenSiteBetweenStages"
  #myDataLong$distanceType[(myDataLong$popA != myDataLong$popB) & (myDataLong$stageA == "adult") & (myDataLong$stageB == "adult")] <- "betweenSiteWithinAdult"
  #myDataLong$distanceType[(myDataLong$popA != myDataLong$popB) & (myDataLong$stageA == "juvenil") & (myDataLong$stageB == "juvenil")] <- "betweenSiteWithinJuvenile"
  #myDataLong$distanceType <- factor(myDataLong$distanceType, levels = c("withinSiteWithinJuvenile", "withinSiteWithinAdult", "withinSiteBetweenStages", "betweenSiteWithinJuvenile", "betweenSiteWithinAdult", "betweenSiteBetweenStages"))
  myDataLong$distanceType[(myDataLong$popA == myDataLong$popB) & (myDataLong$stageA != myDataLong$stageB)] <- "wSbS"
  myDataLong$distanceType[(myDataLong$popA == myDataLong$popB) & (myDataLong$stageA == "adult") & (myDataLong$stageB == "adult")] <- "wSwA"
  myDataLong$distanceType[(myDataLong$popA == myDataLong$popB) & (myDataLong$stageA == "juvenil") & (myDataLong$stageB == "juvenil")] <- "wSwJ"
  myDataLong$distanceType[(myDataLong$popA != myDataLong$popB) & (myDataLong$stageA != myDataLong$stageB)] <- "bSbS"
  myDataLong$distanceType[(myDataLong$popA != myDataLong$popB) & (myDataLong$stageA == "adult") & (myDataLong$stageB == "adult")] <- "bSwA"
  myDataLong$distanceType[(myDataLong$popA != myDataLong$popB) & (myDataLong$stageA == "juvenil") & (myDataLong$stageB == "juvenil")] <- "bSwJ"
  myDataLong$distanceType <- factor(myDataLong$distanceType, levels = c("wSwJ", "wSwA", "wSbS", "bSwJ", "bSwA", "bSbS"))
  myDataLong$metric <- curSet
  allDistancesLong[[curSet]] <- myDataLong
}
#allDistancesLong <- do.call("rbind", allDistancesLong)

##########################################################################################
### plot for each metric the different distance types
for (curSet in names(allDistancesLong)) {
  temp <- allDistancesLong[[curSet]]
  temp$distanceType <- droplevels(temp$distanceType)
  numTypes <- length(unique(temp$distanceType))
  testRes <- anova(lm(pwDist ~ distanceType, data = temp))
  pdf(paste0(outfilePrefix, ".distType.", curSet, ".pdf"), height = 7, width = 3+numTypes/2)
  par(oma = c(0,0,0,0), mar = c(5,5,1,1))
  boxplot(pwDist ~ distanceType, data = temp, las = 1, xlab = "", ylab = "Pairwise distance")
  invisible(dev.off())
}


##########################################################################################
### plot within-site pcoa and dendrograms?
sampleTab$colorWithin <- c("juvenil" = "darkgoldenrod3", "adult" = "darkorchid3")[sampleTab$stage]
for (curSet in names(allDistances)) {
  for (curSite in allSites) {
    selSamples <- rownames(sampleTab)[sampleTab$site == curSite]
    temp <- allDistances[[curSet]][selSamples, selSamples]
    pdf(paste0(outfilePrefix, ".ws.", curSet, ".", curSite, ".pdf"), height = 5, width = 5+length(selSamples)*0.3)
    layout(matrix(c(1,2), ncol = 2), widths = c(5, length(selSamples)*0.3))
    forPlot <- cmdscale(temp)
    plot(forPlot, pch = sampleTab[rownames(forPlot), "pch"], col = sampleTab[rownames(forPlot), "colorWithin"], xlab = "", ylab = "", las = 1)
    dend <- as.dendrogram(hclust(as.dist(temp)))
    labels_colors(dend) <- sampleTab[labels(dend), "colorWithin"]
    plot(dend, las = 1, ylab = "Genetic distance")
    invisible(dev.off())
  }
}

##########################################################################################
### quick-check high-relatedness pairs
quit("no", 0)
checkThem <- read.table("/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/high_relatedness_pairs.txt", header = FALSE, stringsAsFactors = FALSE, col.names = c("sampleA", "sampleB", "kinship"))
# cbind(sampleTab[checkThem$sampleA,"site"], sampleTab[checkThem$sampleB,"site"])
poi <- list()
for (curSet in names(allDistances)) {
  poi[[curSet]] <- allDistances[[curSet]][cbind(checkThem$sampleA, checkThem$sampleB)]
}
poi <- t(do.call("rbind", poi))

summary(allDistancesLong$filtSNP$pwDist)
summary(allDistancesLong$kmers$pwDist)












