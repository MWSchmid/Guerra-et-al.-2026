#!/usr/bin/env python
import sys
import gzip

usage = """

python %s fastaFile chromPosRefAltCSV

""" % sys.argv[0]

if len(sys.argv) < 3:
    sys.exit(usage)

fastaFile = sys.argv[1]
variantFile = sys.argv[2]

def myopen(fileName, mode="r"):
    """open either a regular or a compressed file"""
    if fileName.endswith(".gz"):
        return gzip.open(fileName, mode=mode)
    else:
        return open(fileName, mode=mode)

def loadFasta(fastaFile):
    genomeDict = {}
    with myopen(fastaFile, 'r') as infile:
        for line in infile:
            if line[0] == '>':
                chromosome = line.strip().split(' ')[0][1:]
                genomeDict.update({chromosome:[]})
            else:
                genomeDict[chromosome].append(line[0:-1])
        for chromosome in genomeDict:
            sequence = ''.join(genomeDict[chromosome])
            genomeDict[chromosome] = sequence.upper()
    return genomeDict

sequences = loadFasta(fastaFile)

numTot = 0
skippedLength = 0
skippedNotFitting = 0
switchedRef = 0
with myopen(variantFile) as infile:
    header = infile.readline()
    fields = header.strip().split(',')
    fields[3] = "refMatched"
    fields[4] = "altMatched"
    print ','.join([','.join(fields[:5]), "wasSwitched", "refAccordingToStacks", "altAccordingToStacks", ','.join(fields[5:])])
    for line in infile:
        numTot += 1
        fields = line.strip().split(',')
        chrom, pos, ref, alt = fields[1:5]
        #print >> sys.stderr, chrom
        #print >> sys.stderr, pos
        #print >> sys.stderr, ref
        #print >> sys.stderr, alt
        pos = int(pos)
        if not (len(ref) == 1 and len(alt) == 1 and ref != '-' and alt != '-'):
            skippedLength += 1
            continue
        realReference = sequences[chrom][pos-1]
        if ref != realReference and alt != realReference:
            skippedNotFitting += 1
            print >> sys.stderr, line[:-1]
            continue
        if ref == realReference:
            outRef = ref
            outAlt = alt
            wasSwitched = "no"
        elif alt == realReference:
            outRef = alt
            outAlt = ref
            switchedRef += 1
            wasSwitched = "yes"
        else:
            print >> sys.stderr, "should not end up here"
        outPos = str(pos - 1) # make zero-based
        print ','.join([fields[0], chrom, outPos, outRef, outAlt, wasSwitched, ref, alt, ','.join(fields[5:])])
                        
    
print >> sys.stderr, "processed %d lines, skipped %d due to length and %d because alleles did not match. Switched alleles for %d entries." % (numTot, skippedLength, skippedNotFitting, switchedRef)
