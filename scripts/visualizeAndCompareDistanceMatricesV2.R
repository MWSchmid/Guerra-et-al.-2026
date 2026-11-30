#!/usr/bin/env Rscript

rm(list=ls())
scriptDir <- "/media/pure/SofiaVanMoorsel_Toja/scripts"
designTable <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.csv"
rDir <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/distances"
allDistanceFiles <- c("/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/filtSNP.distances.csv", "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/kmers.distances.csv")
allDistanceFiles <- list.files("/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results", "distances.csv", full.names = TRUE)
imputeNA <- TRUE
rm(list=ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
designTable <- as.character(myarg[argPos+1])
rDir <- as.character(myarg[argPos+2])
imputeNA <- ifelse(myarg[argPos+3] == "yes", TRUE, FALSE)
allDistanceFiles <- myarg[argPos+4:length(myarg)]
allDistanceFiles <- grep("Distance.*\\.csv$|Distance\\.csv$|distance.*\\.csv$|distance\\.csv$|dist\\.csv$|distances\\.csv$", allDistanceFiles, value = TRUE)
print(allDistanceFiles)

## load packages silently
suppressPackageStartupMessages({
  library("MASS") # isoMDS
  library("vegan") # permanova
  library("ape") # impute missing distances
  library("Rtsne") # t-SNE
  library("dartR") # heatmap
  library("ASRgenomics") # Kinship matrix
  library("dendextend") # color labels
  source(file.path(scriptDir, "commonFunctions.R"))
})

## create the result directory if it does not exist
if (!dir.exists(rDir)) { dir.create(rDir, FALSE) }

################################################################################################
### load data
sampleTab <- read.csv(designTable, row.names = 1, header = TRUE, stringsAsFactors = FALSE) # see common functions
allDistances <- f.load.many.distance.files(allDistanceFiles, imputeNA, rownames(sampleTab)) # see common functions
f.print.message("Using", nrow(sampleTab), "entries.")

################################################################################################
### replace zero-distance not in the diagonal with a low value (10th of the lowest value)
for (curSet in names(allDistances)) {
  temp <- allDistances[[curSet]]
  numZeroOrNegDist <- sum(temp[upper.tri(temp)] <= 0)
  if (numZeroOrNegDist > 1) {
    minimalValue <- min(temp[upper.tri(temp) & (temp > 0)], na.rm = TRUE)
    temp[temp <= 0] <- minimalValue
    diag(temp) <- 0
    allDistances[[curSet]] <- temp
    f.print.message("replaced", numZeroOrNegDist, "zero or negative distance with the lowest value in the matrix.")
  }
}

################################################################################################
### visualize
#curSet <- names(allDistances)[1]
for (curSet in names(allDistances)) {
  myData <- allDistances[[curSet]]
  myDist <- as.dist(myData)
  ################################################################################################
  ### isoMDS
  forPlot <- tryCatch(isoMDS(myDist)$points, error = function(e) {NA}, finally = cat("###\n"))
  if (is.matrix(forPlot)) {
    pdf(file.path(rDir, paste0("isoMDS_", curSet, ".pdf")), height = 4, width = 4)
    plot(forPlot, pch = sampleTab[rownames(forPlot), "pch"], col = sampleTab[rownames(forPlot), "color"])
    invisible(dev.off())
  }
  ################################################################################################
  ### tSNE
  #set perplexity if necessery not bigger than 3 * perplexity < nrow(X) - 1, do also in loop!!
  distVis <- Rtsne(myDist, is_distance = TRUE, perplexity = floor((nrow(myData)-1)/3))
  pdf(file.path(rDir, paste0("tsne_", curSet, ".pdf")), height = 4, width = 4)
  plot(distVis$Y, asp = 1, pch = sampleTab[colnames(myData), "pch"], col = sampleTab[colnames(myData), "color"], cex = 0.75, cex.axis = 1.25, cex.lab = 1.25, cex.main = 1.5, xlab = "t-SNE dimension 1", ylab = "t-SNE dimension 2", main = "2D t-SNE projection")
  invisible(dev.off())
  
  ################################################################################################
  ### a dendrogram
  pdf(file.path(rDir, paste0("hclust_", curSet, ".pdf")), height = 8, width = nrow(sampleTab)*0.3)
  dend <- as.dendrogram(hclust(myDist))
  labels_colors(dend) <- sampleTab[labels(dend), "color"]
  plot(dend)
  invisible(dev.off())

  ################################################################################################
  # PCoA
  pcoaRes <- cmdscale(myDist, eig = TRUE)
  percVarX <- round(pcoaRes$eig[1]/sum(pcoaRes$eig)*100, 2)
  percVarY <- round(pcoaRes$eig[2]/sum(pcoaRes$eig)*100, 2)
  forPlot <- pcoaRes$points
  pdf(file.path(rDir, paste0("pcoa_", curSet, ".pdf")), height = 4, width = 4)
  plot(forPlot, pch = sampleTab[rownames(forPlot), "pch"], col = sampleTab[rownames(forPlot), "color"],
       xlab = paste0("PCoA axis 1 (", percVarX, "%)"),
       ylab = paste0("PCoA axis 2 (", percVarY, "%)"))
  invisible(dev.off())
  
  ################################################################################################
  ### a heatmap
  pdf(file.path(rDir, paste0("heatmap_", curSet, ".pdf")), height = 16, width = 20)
  gl.plot.heatmap(myDist, palette_divergent = viridis::viridis, verbose = 0, ColSideColors = sampleTab[colnames(myData), "color"])#, Rowv = FALSE
  #gl.plot.heatmap(myDist, 0)
  invisible(dev.off())

  ################################################################################################
  ### use the kinship matrix
  myKinship <- 1-myData
  pdf(file.path(rDir, paste0("kinship_", curSet, ".pdf")), height = 16, width = 16)
  narf <- kinship.heatmap(myKinship)
  invisible(dev.off())
}

##########################################################################################
### check if there are more than one files
if (length(allDistanceFiles) < 2) {
  f.print.message("Less than two matrices. Skipping comparison.")
  quit("no", 0)
}

##########################################################################################
### compare everything to each other
allSets <- names(allDistances)

allTests <- list()
for (i in 1:(length(allSets)-1)) {
  for (j in (i+1):length(allSets)) {
    first <- allSets[i]
    second <- allSets[j]
    firstData <- allDistances[[first]]
    secondData <- allDistances[[second]]
    commonSamplesForDist <- intersect(rownames(firstData), rownames(secondData)) # because of Ver_cha phenotypes
    if (length(commonSamplesForDist)<10) {
      cat("Too few common samples for mantel test between", first, "and", second, ".\n")
      next
    }
    temp <- mantel(firstData[commonSamplesForDist,commonSamplesForDist], secondData[commonSamplesForDist,commonSamplesForDist], permutations=9999)
    allTests[[paste0(first, '_', second)]] <- c(first, second, temp$statistic, temp$signif, NA, length(commonSamplesForDist))
  }
}
allTests <- do.call("rbind", allTests)
colnames(allTests) <- c("first", "second", "statistic", "pValue", "FDR", "numSamples")
rownames(allTests) <- NULL
allTests <- as.data.frame(allTests, stringsAsFactors = FALSE)
allTests$FDR <- p.adjust(as.numeric(allTests$pValue), "fdr")
write.csv(allTests, file.path(rDir, "MantelTests.csv"), row.names = FALSE, quote = FALSE)
