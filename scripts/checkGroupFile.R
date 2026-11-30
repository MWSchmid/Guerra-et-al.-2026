#!/usr/bin/env Rscript

rm(list=ls())
chromSizesFile <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_helpers/chromSizes.txt"
infileName <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/groupDiffFreqDepths.test.csv.gz"
outfilePrefix <- "/media/pure/SofiaVanMoorsel_Toja/GitIgnore_results/groupDiffFreqDepths"
rm(list=ls())

## arguments from commandline
myarg <- commandArgs()
argPos <- grep("--args", myarg, fixed = TRUE)
chromSizesFile <- as.character(myarg[argPos+1])
infileName <- as.character(myarg[argPos+2])
outfilePrefix <- as.character(myarg[argPos+3])

source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")

################################################################################################
### do it
genomeSize <- read.csv(chromSizesFile, header = TRUE, stringsAsFactors = FALSE)
genomeSize <- genomeSize[order(genomeSize$size, decreasing = TRUE),]
myData <- f.read.file.with.rownames.fast(infileName, compressed = grepl("\\.gz$", infileName), hasHeader = TRUE)

################################################################################################
# subset already a bit
pValCols <- grep("^pVal_", colnames(myData), value = TRUE)
toKeep <- rowSums(myData[,pValCols]<0.01, na.rm = TRUE)>0
f.print.message("Keeping", sum(toKeep), "SNPs with at least one P < 0.01")
myData <- myData[toKeep, ]
myData$chrom <- unlist(lapply(strsplit(rownames(myData), "__"), function(x) x[1]))
myData$pos <- as.numeric(unlist(lapply(strsplit(rownames(myData), "__"), function(x) x[2])))
genomeSize <- subset(genomeSize, size > 5e6)
myData <- subset(myData, chrom %in% genomeSize$chrom)

modelTerms <- c("site", "stage", "int")
for (curTerm in modelTerms) {
  pValCol <- paste0("pVal_", curTerm)
  devCol <- paste0("percDev_", curTerm)
  myData[[pValCol]][is.na(myData[[pValCol]])] <- 1
  numSig <- sum(myData[[pValCol]] < 0.00001)
  #numSig <- sum((myData[[pValCol]] < 0.00001) & (myData[[devCol]] > 20))
  f.print.message(curTerm, ":", numSig)
}

################################################################################################
# filter a bit
modelTerms <- c("site", "stage", "int")
for (curTerm in modelTerms) {
  pValCol <- paste0("pVal_", curTerm)
  myData[[pValCol]][is.na(myData[[pValCol]])] <- 1
  if (sum(myData[[pValCol]] < 0.01)>1e5) {
    f.print.message("Taking 100'000 most significant SNPs")
    selected <- order(myData[[pValCol]], decreasing = FALSE)[1:1e5]
    subData <- myData[selected,]
    maxP <- max(subData[[pValCol]])
  } else {
    subData <- myData[myData[[pValCol]] < 0.01,]
    maxP <- 0.01
  }
  logCol <- paste0("logP_", curTerm)
  subData[[logCol]] <- -log10(subData[[pValCol]])
  ################################################################################################
  # genome plot
  maxChromSize <- max(genomeSize$size)/1e6
  numChroms <- nrow(genomeSize)
  ylimit <- c(floor(-log10(maxP)), ceiling(max(subData[[logCol]]))) # start at 2 because we filtered already for P < 0.01
  xlimit <- c(-0.5,maxChromSize)
  xAchse <- seq(0, floor(maxChromSize), by = 5)
  yAchse <- pretty(ylimit)
  pdf(paste0(outfilePrefix, ".", curTerm, ".positions.pdf"), pointsize = 15, width = maxChromSize/2, height = 3*numChroms)
  par(oma=c(6,6,1,1))
  layout(mat = c(1:numChroms), width = rep(1,numChroms), height = rep(2,numChroms))
  for (i in 1:numChroms){
    par(mar = c(1,1,1,1))
    curChrom <- genomeSize$chrom[i]
    subDat <- subset(subData, chrom == curChrom)
    xPositions <- subDat$pos/1e6
    pointColor <- f.map2color(subDat[[logCol]], rev(viridis::magma(7)))
    plot(xPositions, subDat[[logCol]], type="p", pch = 16, cex = 3, col = pointColor, ylim=ylimit, xlim=xlimit, ylab="", xlab ="",yaxt="n",xaxt="n",cex.lab = 1.5, cex.axis = 1.5,bty="n", lwd = 1)
    if (maxP == 0.01) {
      abline(h = 5, col = "red", lty = 2)
    } else {
      abline(h = 10, col = "red", lty = 2)
    }
    
    # other things
    #points(centromeres[i],cenY,pch=16,cex=3,bg="black")
    mtext(curChrom,side=4,cex=1,adj=0.5,padj=-3)
    axis(1, at=xAchse,labels=as.character(xAchse),col.axis="black",las=0, cex.axis = 1.5, cex.lab = 1.5)
    axis(2, at=yAchse,labels=as.character(yAchse),col.axis="black",las=0, cex.axis = 1.5, cex.lab = 1.5, las = 1)
    if (i == numChroms) {
      #mtext("-log10(P-value)",side=2,cex=1,adj=numChroms*1.5-1,padj=-4)
      if (maxP == 0.01) {
        mtext(paste0("-log10(P-value), only P < ", maxP, " are shown (n = ", nrow(subData), ")"),side=2,cex=1,adj=-numChroms/2,padj=-4)
      } else {
        mtext(paste0("-log10(P-value), only top 100'000 SNPs are shown"),side=2,cex=1,adj=-numChroms/2-1,padj=-4)
      }
      mtext("Position (Mb)",side=1,cex=1,adj=0.5,padj=4)
    }
  }
  invisible(dev.off())
}







quit("no", 0)
################################################################################################
# filter strongly for the site SNPs to use it as a figure in the paper
curTerm <- "site"
pValCol <- paste0("pVal_", curTerm)
percDevCol <- paste0("percDev_", curTerm)
myData[[pValCol]][is.na(myData[[pValCol]])] <- 1
selected <- (myData[[pValCol]] < 0.00001) & (myData[[percDevCol]] >= 20)
subData <- myData[selected,]
maxP <- 0.00001
logCol <- paste0("logP_", curTerm)
subData[[logCol]] <- -log10(subData[[pValCol]])
################################################################################################
# genome plot
maxChromSize <- max(genomeSize$size)/1e6
numChroms <- nrow(genomeSize)
ylimit <- c(floor(-log10(maxP)), ceiling(max(subData[[logCol]]))) # start at 2 because we filtered already for P < 0.01
xlimit <- c(-0.5,maxChromSize)
xAchse <- seq(0, floor(maxChromSize), by = 5)
yAchse <- pretty(ylimit)
pdf(paste0(outfilePrefix, ".", curTerm, ".forPaper.pdf"), pointsize = 15, width = maxChromSize/2, height = 3*numChroms)
par(oma=c(6,6,1,1))
layout(mat = c(1:numChroms), width = rep(1,numChroms), height = rep(2,numChroms))
for (i in 1:numChroms){
  par(mar = c(1,1,1,1))
  curChrom <- genomeSize$chrom[i]
  subDat <- subset(subData, chrom == curChrom)
  xPositions <- subDat$pos/1e6
  pointColor <- f.map2color(subDat[[logCol]], rev(viridis::magma(7)))
  plot(xPositions, subDat[[logCol]], type="p", pch = 16, cex = 3, col = pointColor, ylim=ylimit, xlim=xlimit, ylab="", xlab ="",yaxt="n",xaxt="n",cex.lab = 1.5, cex.axis = 1.5,bty="n", lwd = 1)
  if (maxP == 0.01) {
    abline(h = 5, col = "red", lty = 2)
  } else {
    abline(h = 10, col = "red", lty = 2)
  }
  
  # other things
  #points(centromeres[i],cenY,pch=16,cex=3,bg="black")
  mtext(curChrom,side=4,cex=1,adj=0.5,padj=-3)
  axis(1, at=xAchse,labels=as.character(xAchse),col.axis="black",las=0, cex.axis = 1.5, cex.lab = 1.5)
  axis(2, at=yAchse,labels=as.character(yAchse),col.axis="black",las=0, cex.axis = 1.5, cex.lab = 1.5, las = 1)
  if (i == numChroms) {
    mtext(paste0("-log10(P-value), only P < 1e-5 and %-Dev > 20 SNPs are shown"),side=2,cex=1,adj=-numChroms/2-1,padj=-4)
    mtext("Position (Mb)",side=1,cex=1,adj=0.5,padj=4)
  }
}
invisible(dev.off())







