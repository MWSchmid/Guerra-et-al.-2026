#!/usr/bin/env Rscript

rm(list=ls())
imputeNA <- TRUE
scriptDir <- "/media/pure/SofiaVanMoorsel_Toja/scripts"
designTable <- "/media/pure/SofiaVanMoorsel_Toja/report/sampleTab.csv"
envDataInfile <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/envData.csv"
nutDataInfile <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/nutrientData.csv"
distanceInfile <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/filtSNP.distances.csv"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/design.filtSNPs"

distanceInfile <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/forGemmaDepths.both.distances.csv"
rm(list=ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
imputeNA <- ifelse(myarg[argPos+1] == "yes", TRUE, FALSE)
designTable <- as.character(myarg[argPos+2])
envDataInfile <- as.character(myarg[argPos+3])
nutDataInfile <- as.character(myarg[argPos+4])
distanceInfile <- as.character(myarg[argPos+5])
outfilePrefix <- as.character(myarg[argPos+6])

## load packages silently
suppressPackageStartupMessages({
  library("vegan") # permanova
  library("dendextend") # color labels
  library("nor1mix") # parent-to-offspring vs other distances
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")
  #source(file.path(scriptDir, "commonFunctions.R"))
})

set.seed(333)

################################################################################################
### function to make colors a bit brighter/transparent
f.add.alpha <- function(col, alpha=1){
  if(missing(col)){stop("Please provide a vector of colours.")}
  apply(sapply(col, col2rgb)/255, 2, function(x) rgb(x[1], x[2], x[3], alpha=alpha))
}

################################################################################################
### load data
envData <- read.csv(envDataInfile, header = TRUE, stringsAsFactors = FALSE)
nutData <- read.csv(nutDataInfile, row.names = 1, header = TRUE, stringsAsFactors = FALSE)
sampleTab <- read.csv(designTable, row.names = 1, header = TRUE, stringsAsFactors = FALSE) # see common functions
myGenDist <- read.csv(distanceInfile, header = TRUE, row.names = 1, stringsAsFactors = FALSE)
# the order matters, do the fill-up first
myGenDist <- as.matrix(myGenDist)
diag(myGenDist) <- 0
myGenDist[lower.tri(myGenDist)] <- t(myGenDist)[lower.tri(t(myGenDist))]  
# then the resorting
commonSamples <- intersect(rownames(sampleTab), rownames(myGenDist))
cat("Using", length(commonSamples), "common samples.\n")
sampleTab <- sampleTab[commonSamples,]
myGenDist <- myGenDist[commonSamples, commonSamples]

write.csv(table(sampleTab$site, sampleTab$stage), paste0(outfilePrefix, ".numberOfTreesPerSite.csv"))
#write.table(setdiff(rownames(sampleTab), rownames(myGenDist)), "/media/pure/SofiaVanMoorsel_Toja/report/missingSamples.txt", row.names = FALSE, col.names = FALSE, quote = FALSE)

##########################################################################################
# quick test damaged trees and mortality by site type
additionalVars <- c("treeAge18", "percDamTree", "mortality")
siteType <- unique(sampleTab[,c("site", "siteType")]); rownames(siteType) <- siteType$site
temp <- nutData[,additionalVars]
temp$siteType <- siteType[rownames(temp), "siteType"]
testRes <- matrix(NA, nrow = length(additionalVars), ncol = 2, dimnames = list(additionalVars, c("perSS", "pValue")))
for (curVar in additionalVars) {
  curRes <- as.matrix(anova(lm(as.formula(paste0(curVar, "~ siteType")), data = temp)))
  pVal <- curRes[1, "Pr(>F)"]
  percSS <- round(curRes[1, "Sum Sq"]/sum(curRes[, "Sum Sq"])*100, 2)
  testRes[curVar,] <- c(percSS, pVal)
}
write.csv(testRes, paste0(outfilePrefix, ".damAgeMortByType.csv"), quote = FALSE)

##########################################################################################
### check distances and impute if requested
if (sum(is.na(myGenDist)) & imputeNA) {
  library("ape")
  prevNames <- dimnames(myGenDist)
  myGenDist <- additive(myGenDist)
  dimnames(myGenDist) <- prevNames
}

##########################################################################################
### dbRDA, Condition()
#myRes <- dbrda(as.dist(myGenDist) ~ sampleTab$siteType + sampleTab$site + sampleTab$stage + sampleTab$siteType:sampleTab$stage + sampleTab$site:sampleTab$stage)
myRes <- dbrda(as.dist(myGenDist) ~ sampleTab$site + sampleTab$stage + sampleTab$site:sampleTab$stage)
myTest <- anova(myRes)
modelP <- as.matrix(myTest)["Model", "Pr(>F)"]
#summary(myRes)

# plot RDA
axes <- summary(myRes)$sites
temp <- summary(myRes)$cont
percExplained <- temp$importance[,1:2]
pdf(paste0(outfilePrefix, ".dbRDA.pdf"), height = 5, width = 10)
par(mfrow=c(1,2))
plot(axes[,1:2], col=sampleTab$color, bg=sampleTab$color, pch = sampleTab$pch, cex = 2, main = paste0("P = ", modelP), xlab = paste0("CC1: ", round(percExplained[2,1]*100, 1), "%"), ylab = paste0("CC2: ", round(percExplained[2,2]*100, 1), "%")) # mono hist is a dot, mix hist is a triangle
limitsInOriginal <- par("usr")
barplot(temp$importance["Eigenvalue",], main="PCA Eigenvalues", col="black", xlab = "", ylab = "")
invisible(dev.off())

#f.open.figure(rDir, "CCA_rarefied_withEllipse.svg", TRUE, height = 10, width = 5)
#par(mfrow=c(2,1))
#plot(axes[,1:2], col=curColor, bg=curColor, pch = curPch, cex = 2, xlab = paste0("CAP1: ", round(percExplained[2,1]*100, 1), "%"), ylab = paste0("CAP2: ", round(percExplained[2,2]*100, 1), "%")) # mono hist is a dot, mix hist is a triangle
#ordiellipse(pcoa, sampleTab$dia, xlim = limitsInOriginal[1:2], ylim = limitsInOriginal[3:4])
#barplot(temp$importance["Eigenvalue",], main="PCA Eigenvalues", col="black", xlab = "", ylab = "")
#f.close.figure()


##########################################################################################
### distance by design permanova
permRes <- adonis(as.dist(myGenDist) ~ site + stage + site:stage, data = sampleTab, permutations = 999, parallel = 1)
permRes <- as.data.frame(permRes$aov.tab)
write.csv(permRes, paste0(outfilePrefix, ".perm.design.csv"))
permRes <- adonis(as.dist(myGenDist) ~ siteType + site + stage + siteType:stage + site:stage, data = sampleTab, permutations = 999, parallel = 1)
permRes <- as.data.frame(permRes$aov.tab)
write.csv(permRes, paste0(outfilePrefix, ".perm.designWithSiteType.csv"))

##########################################################################################
### env and soil data
averageEnvData <- aggregate(envData[,c("regen", "etverh", "kwbmin", "ltemp")], by = list("site" = envData$site), function(x) mean(x, na.rm = TRUE))
rownames(averageEnvData) <- averageEnvData$site; averageEnvData$site <- NULL
write.csv(averageEnvData, paste0(outfilePrefix, ".averageEnvData.csv"))
allSiteData <- cbind(nutData, averageEnvData[rownames(nutData), ])

### add also individual env data
for (curYear in unique(envData$year)) {
  temp <- subset(envData, year == curYear)
  rownames(temp) <- temp$site
  temp$site <- temp$year <- NULL
  colnames(temp) <- paste0(colnames(temp), "_", curYear)
  allSiteData <- cbind(allSiteData, temp[rownames(allSiteData),])
}
allSiteData <- allSiteData[,colSums(is.na(allSiteData))!=nrow(allSiteData)] # 1981 has no rain data

##########################################################################################
### distance by environmental variable
permanovaColumns <- c("percSS", "pValue", "FDR")
permanovaResults <- matrix(0, nrow = ncol(allSiteData), ncol = length(permanovaColumns), dimnames = list(colnames(allSiteData), permanovaColumns))
for (curVar in colnames(allSiteData)) {
  temp <- sampleTab
  temp$var <- as.numeric(allSiteData[sampleTab$site, curVar])
  #permRes <- adonis(as.dist(myGenDist) ~ stage + var + var:stage, data = temp, permutations = 999, parallel = 1, add = TRUE) # add  = TRUE avoids negative SS and F
  #permRes <- as.data.frame(permRes$aov.tab)
  #permanovaResults[curVar, "percSS"] <- round(permRes["var", "SumsOfSqs"]/sum(permRes$SumsOfSqs)*100, 2)
  #permanovaResults[curVar, "pValue"] <- permRes["var", "Pr(>F)"]
  permRes <- adonis(as.dist(myGenDist) ~ stage + var + site, data = temp, permutations = 999, parallel = 1, add = TRUE) # add  = TRUE avoids negative SS and F
  permRes <- as.data.frame(permRes$aov.tab)
  permanovaResults[curVar, "percSS"] <- round(permRes["var", "SumsOfSqs"]/sum(permRes$SumsOfSqs)*100, 2)
  alternativeF <- permRes["var", "MeanSqs"]/permRes["site", "MeanSqs"]
  alternativeP <- 1 - pf(alternativeF, permRes["var", "Df"], permRes["site", "Df"])
  permanovaResults[curVar, "percSS"] <- round(permRes["var", "SumsOfSqs"]/sum(permRes$SumsOfSqs)*100, 2)
  permanovaResults[curVar, "pValue"] <- alternativeP
}
permanovaResults[,"FDR"] <- p.adjust(permanovaResults[,"pValue"], "fdr")
write.csv(permanovaResults, paste0(outfilePrefix, ".perm.envAndSoil.csv"))

##########################################################################################
##########################################################################################
# within site and stage genetic variation
##########################################################################################
##########################################################################################

# order Sites according to dryness gradient, just for the betadisper plot, nfk100 is water storage capacity
orderedSites <- rownames(allSiteData)[order(allSiteData$nfk100, decreasing = FALSE)]

##########################################################################################
### Within site and generation, obtain a variation metric, use centroid
mask <- sampleTab$stage == "juvenil"
sampleTab$color[mask] <- f.add.alpha(sampleTab$color[mask], 0.5)
sampleTab$siteAndStage <- paste0(sampleTab$site, '_', sampleTab$stage)
sampleTab$siteAndStage <- factor(sampleTab$siteAndStage, levels = paste0(rep(orderedSites, each = 2), "_", c("juvenil", "adult")))
sampleTab <- sampleTab[order(sampleTab$siteAndStage),]
forGroupToColor <- unique(sampleTab[,c("color", "siteAndStage")])
groupToColor <- forGroupToColor$color; names(groupToColor) <- forGroupToColor$siteAndStage

myMod <- betadisper(as.dist(myGenDist), sampleTab$siteAndStage, "centroid")
testRes <- permutest(myMod, pairwise = TRUE, permutations = 999)
temp <- do.call("cbind", testRes$pairwise)
write.csv(temp, paste0(outfilePrefix, ".centroidDistance.pairwise.csv"))
write.csv(testRes$tab, paste0(outfilePrefix, ".centroidDistance.global.csv"))

# get significant only
temp <- as.data.frame(temp)
temp$groupA <- gsub("-.*", "", rownames(temp))
temp$groupB <- gsub(".*-", "", rownames(temp))
temp$siteA <- gsub("_juvenil|_adult", "", temp$groupA)
temp$siteB <- gsub("_juvenil|_adult", "", temp$groupB)
temp$stageA <- gsub(".*_", "", temp$groupA)
temp$stageB <- gsub(".*_", "", temp$groupB)
out <- subset(temp, stageA == stageB & permuted < 0.05)
out <- out[order(out$stageA), c("siteA", "siteB", "stageA", "permuted")]
write.csv(out, paste0(outfilePrefix, ".centroidDistance.pairwise.sig.csv"), row.names = FALSE)

pdf(paste0(outfilePrefix, ".centroidDistance.boxplot.pdf"), height = 6, width = 14)
layout(matrix(c(1,2), nrow = 1), widths = c(10, 4))
boxplot(myMod, las = 1, xlab = "Site and Stage", ylab = "Distance to centroid", col = groupToColor[levels(myMod$group)], xaxt = "n")
plot.new()
legend("center", fill = groupToColor, legend = names(groupToColor))
invisible(dev.off())

##########################################################################################
### get the distance to centroid and average per site and stage,
### check if there is a difference in the values themselves or the delta along an environmental variable
averageDistToCentroid <- aggregate(myMod$distances, by = list(siteAndStage = myMod$group), mean)
colnames(averageDistToCentroid)[colnames(averageDistToCentroid)=="x"] <- "aveDist"
averageDistToCentroid$site <- gsub("_juvenil$|_adult$", "", averageDistToCentroid$siteAndStage)
averageDistToCentroid$stage <- gsub(".*_", "", averageDistToCentroid$siteAndStage)
forDiff <- f.long.to.wide(averageDistToCentroid, "site", "stage", "aveDist")[rownames(allSiteData),]
forDiff$delta <- forDiff$juvenil - forDiff$adult

testRes <- as.data.frame(anova(lm(aveDist ~ stage, data = averageDistToCentroid)))
write.csv(testRes, paste0(outfilePrefix, ".aveDistToCentByStage.csv"))

allPercSS <- matrix(0, nrow = ncol(allSiteData), ncol = ncol(forDiff), dimnames = list(colnames(allSiteData), colnames(forDiff)))
allPvalues <- matrix(0, nrow = ncol(allSiteData), ncol = ncol(forDiff), dimnames = list(colnames(allSiteData), colnames(forDiff)))
for (curTarget in colnames(forDiff)) {
  for (curVar in colnames(allSiteData)) {
    myFit <- lm(forDiff[[curTarget]] ~ allSiteData[[curVar]])
    testRes <- as.matrix(anova(myFit))
    allPercSS[curVar, curTarget] <- round(testRes[1,"Sum Sq"]/sum(testRes[,"Sum Sq"])*100, 2)
    allPvalues[curVar, curTarget] <- testRes[1,"Pr(>F)"]
    # plot if raw P significant
    if (allPvalues[curVar, curTarget] < 0.05) {
      pdf(paste0(outfilePrefix, ".gved.", curTarget, ".", curVar, ".pdf"), height = 5, width = 5)
      plot(forDiff[[curTarget]] ~ allSiteData[[curVar]], xlab = curVar, ylab = paste0("Distance to centroid (", curTarget, ")"), las = 1)
      abline(myFit, col = "magenta")
      invisible(dev.off())
    }
  }
}
allFDRvalues <- matrix(p.adjust(allPvalues, "fdr"), nrow = nrow(allPvalues), ncol = ncol(allPvalues), dimnames = dimnames(allPvalues))

write.csv(allPercSS, paste0(outfilePrefix, ".gved.percSS.csv"))
write.csv(allPvalues, paste0(outfilePrefix, ".gved.Pval.csv"))
write.csv(allFDRvalues, paste0(outfilePrefix, ".gved.FDR.csv"))


##########################################################################################
# do the offspring to parent analysis
myDataMat <- as.matrix(myGenDist)
myDataMat[lower.tri(myDataMat, diag = TRUE)] <- NA
myDataLong <- data.frame(
  pwDist = as.vector(myDataMat),
  sampleA = rep(rownames(myDataMat), ncol(myDataMat)),
  sampleB = rep(colnames(myDataMat), each = nrow(myDataMat)),
  stringsAsFactors = FALSE
)
myDataLong <- subset(myDataLong, !is.na(pwDist))
myDataLong$siteA <- sampleTab[myDataLong$sampleA, "site"]
myDataLong$siteB <- sampleTab[myDataLong$sampleB, "site"]
myDataLong$stageA <- sampleTab[myDataLong$sampleA, "stage"]
myDataLong$stageB <- sampleTab[myDataLong$sampleB, "stage"]
myDataLong$suffixA <- gsub(".*_", "", myDataLong$sampleA)
myDataLong$suffixB <- gsub(".*_", "", myDataLong$sampleB)

# classify distance type
myDataLong$distType <- "betweenSites"
myDataLong$distType[myDataLong$siteA == myDataLong$siteB] <- "withinSitesBetweenGen"
myDataLong$distType[(myDataLong$siteA == myDataLong$siteB)&(myDataLong$stageA == myDataLong$stageB)] <- "withinSitesWithinGen"
myDataLong$distType[(myDataLong$siteA == myDataLong$siteB)&(myDataLong$stageA != myDataLong$stageB)&(myDataLong$suffixA == myDataLong$suffixB)] <- "potentialParentToOffspring"

################################################################################################
# use the potential parent to offspring and two distributions with nor1mix
parToOff <- myDataLong$pwDist[myDataLong$distType == "potentialParentToOffspring"]
normFit <- norMixMLE(parToOff, 2, maxiter = 200)
threshA <- normFit[1,1]+3*normFit[1,2]
threshB <- normFit[2,1]-3*normFit[2,2]
sdThreshold <- mean(c(threshA, threshB))
meanThreshold <- mean(normFit[1:2,1])

pdf(paste0(outfilePrefix, ".parentToOffspringDistances.pdf"), width = 5, height = 5)
plot(density(parToOff, bw = "SJ"), main = "Genetic distances", xlab = "Distance", las = 1, ylim = c(0, ceiling(max(density(parToOff, bw = "SJ")$y))+1))
rug(parToOff)
lines(normFit, col="magenta")
#abline(v = sdThreshold, col="black")
points(normFit[1:2,1], c(1,1), col = "firebrick3", pch = 6)
#abline(v = normFit[1:2,1], col = "firebrick3")
abline(v = meanThreshold, col="dodgerblue3")
invisible(dev.off())


quit("no", 0)
################################################################################################
# reclassify distance type
myDataLong$distType <- "betweenSites"
myDataLong$distType[myDataLong$siteA == myDataLong$siteB] <- "withinSitesBetweenGen"
myDataLong$distType[(myDataLong$siteA == myDataLong$siteB)&(myDataLong$stageA == myDataLong$stageB)] <- "withinSitesWithinGen"
myDataLong$distType[(myDataLong$siteA == myDataLong$siteB)&(myDataLong$stageA != myDataLong$stageB)&(myDataLong$pwDist < meanThreshold)] <- "parentToOffspring"
#myDataLong$class <- factor(myDataLong$distType, levels = c("parentToOffspring", "withinSitesWithinGen", "withinSitesBetweenGen", "betweenSites"))
#boxplot(myDataLong$pwDist ~ myDataLong$class)

myDataLong$distType[myDataLong$pwDist < meanThreshold] <- "parentToOffspring"
checkThese <- subset(myDataLong, distType == "parentToOffspring" & siteA!=siteB)
sort(table(c(checkThese$sampleA, checkThese$sampleB)), decreasing = TRUE)

rafzWangenWeirdos <- c("FS_3_A_3", "FS_3_A_5", "FS_3_A_8")#, "FS_1_A_4", "FS_2_A_7")
subset(checkThese, (sampleA%in%rafzWangenWeirdos)|(sampleB%in%rafzWangenWeirdos))
table(checkThese$siteA, checkThese$siteB)
# Rafz and Wangen SZ have may in common






temp <- subset(sampleTab, stage == "adult")
verlCol <- grep("^verl", colnames(temp), value = TRUE)
boxplot(temp[,verlCol])











