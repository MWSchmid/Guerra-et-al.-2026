#!/usr/bin/env Rscript

rm(list=ls())
infileName <- "/media/mwschmid/myData/MWSchmid/AntonAebischer_GardiaGenome/GitIgnore_finalGenomes/KO188/Pannzer.anno.txt.gz"
outfileName <- "/media/mwschmid/myData/MWSchmid/AntonAebischer_GardiaGenome/GitIgnore_finalGenomes/KO188/Pannzer.simplified"
rm(list=ls())

## extract the path to the script itself
myarg <- commandArgs(trailingOnly = FALSE)
scriptName <- gsub("--file=", "", grep("--file=", myarg, value = TRUE))
scriptDir <- dirname(scriptName)

## arguments from commandline
argPos <- grep("--args", myarg, fixed = TRUE)
infileName <- as.character(myarg[argPos+1])
outfileName <- as.character(myarg[argPos+2])

## load packages silently
suppressPackageStartupMessages({
  library("RColorBrewer")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapperAds.R")
  source("/media/mwschmid/myData/MWSchmid/Development/R/RNAseqWrapper_overviewBandwidthFix.R")
})

## load data
myData <- f.read.table(infileName, header = TRUE, quote = "")
myData <- subset(myData, !(type %in% c("original_DE", "qseq")))
myData$score <- round(as.numeric(myData$score), 2)
myData$PPV <- round(as.numeric(myData$PPV), 2)
myData$forSplit <- sapply(myData$type, function(x) unlist(strsplit(x, "_"))[1])
myDataSplit <- split(myData, myData$forSplit)

## some things
allGenes <- unique(myData$qpid)

## outfile
# gene ID, name, description [normalized score] (sorted)
geneDesc <- data.frame(name = rep("none",length(allGenes)),
                       description = rep("none", length(allGenes)),
                       BP = rep("none", length(allGenes)),
                       MF = rep("none", length(allGenes)),
                       CC = rep("none", length(allGenes)),
                       EC = rep("none", length(allGenes)),
                       KEGG = rep("none", length(allGenes)),
                       row.names = allGenes, stringsAsFactors = FALSE)

#  gene names
temp <- myDataSplit$GN
idToName <- sapply(unique(temp$qpid), function(x) paste0(unique(temp$desc[temp$qpid == x]), collapse = ";"))
geneDesc[names(idToName), "name"] <- idToName

# descriptions
temp <- myDataSplit$DE
idToDescription <- sapply(unique(temp$qpid), function(x) paste0(paste0(temp$desc[temp$qpid == x], " [", temp$PPV[temp$qpid == x], "]"), collapse = ";"))
geneDesc[names(idToDescription), "description"] <- idToDescription
geneDesc$description <- gsub("'", "", geneDesc$description)
geneDesc$description <- gsub('"', "", geneDesc$description)

# GO terms
for (toAdd in intersect(c("BP", "MF", "CC"), names(myDataSplit))) {
  temp <- myDataSplit[[toAdd]]
  idToValue <- sapply(unique(temp$qpid), function(x) paste0(paste0("GO:", unique(temp$id[temp$qpid == x])), collapse = ";"))
  geneDesc[names(idToValue), toAdd] <- idToValue
}

# EC/KEGG
for (toAdd in intersect(c("EC", "KEGG"), names(myDataSplit))) {
  temp <- myDataSplit[[toAdd]]
  idToValue <- sapply(unique(temp$qpid), function(x) paste0(paste0(temp$id[temp$qpid == x], " [", temp$PPV[temp$qpid == x], "] ", temp$desc[temp$qpid == x]), collapse = ";"))
  geneDesc[names(idToValue), toAdd] <- idToValue
}

# remove quote marks



# write out
colsToWrite <- c("name", "description", intersect(colnames(geneDesc), names(myDataSplit)))
write.csv(geneDesc[,colsToWrite], outfileName, quote = TRUE)

#head(geneDesc[,c("name", "BP", "MF", "CC", "KEGG")])


