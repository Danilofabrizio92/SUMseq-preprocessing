#!/usr/local/bin/Rscript

library(argparse)
library(ArchR)
library(qs)
library(rhdf5)

parser <- ArgumentParser(description= 'ArchR object creation')
parser$add_argument('--input', '-i', help= 'Individual fragment files', nargs = "+",  required= TRUE)
parser$add_argument('--inputMerged',  help= '(Merged) fragment files', nargs = 1,  required= FALSE)
parser$add_argument('--sampleNames', '-s', help= 'Samples names', nargs = "+",  required= TRUE)
parser$add_argument('--outputDir', '-o', help= 'Output directory', nargs= 1, required= TRUE)
parser$add_argument('--log', '-l', help= 'Log file', nargs= 1, required= TRUE)
parser$add_argument('--genome', help= 'Genome', nargs= 1, required= TRUE)
parser$add_argument('--minFrags', help= 'minFrags parameter of ArchR', nargs= 1, type = "integer", required= TRUE)
parser$add_argument('--useMergedFragmentFile', help= 'Use merged fragment file instead of individual ones', action='store_true')
parser$add_argument('--threads', help= 'Number of threads', nargs= 1, type = "integer", required= TRUE)

xargs <- parser$parse_args()

outdir <-dirname(xargs$outputDir)

setwd(outdir)

addArchRGenome(xargs$genome)
addArchRThreads(threads = xargs$threads)

if (xargs$useMergedFragmentFile) {
    inputFiles = xargs$inputMerged
    sampleNames = "merged_allSamples"
} else {
    inputFiles = xargs$input
    sampleNames = xargs$sampleNames
}

# Disable file locking, hopefully increases ArchR stability
rhdf5::h5disableFileLocking()

ArrowFiles <- createArrowFiles(
    inputFiles = inputFiles,
    sampleNames = sampleNames,
    minTSS = 4, # Can be filtered more stringently later
    minFrags = xargs$minFrags,
    addTileMat = TRUE,
    logFile = xargs$log,
    addGeneScoreMat = FALSE,
    subThreading = FALSE,
    threads = 1, # avoid potential issues with HDF5 accessibility
    force = TRUE
)

ArchRProject <- ArchRProject(ArrowFiles = paste0(outdir, ArrowFiles),
                             outputDirectory = outdir,
                             copyArrows = outdir, 
                             threads = 1)


qs::qsave(ArchRProject, paste0(outdir, "/ArchRProject.minFrags", xargs$minFrags, ".qs"))
