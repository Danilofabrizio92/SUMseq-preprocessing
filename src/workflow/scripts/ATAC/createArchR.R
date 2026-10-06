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

xargs <- list()
xargs <- parser$parse_args()
# Save xargs object to disk for easier debugging in R
saveRDS(xargs, paste0(xargs$outputDir, "/xargs.rds")) # qs::qsave(xargs, paste0(xargs$outputDir, "/xargs.qs"))


outdir <- xargs$outputDir
setwd(outdir)

if (xargs$genome == "hg19" | xargs$genome == "hg38" | xargs$genome == "mm9" | xargs$genome == "mm10") {
    addArchRGenome(xargs$genome)
    
    genomeAnnotation = ArchR::getGenomeAnnotation()
    geneAnnotation   = ArchR::getGeneAnnotation()
    
} else if (xargs$genome == "chm13v2") {
    
    library(BSgenome.Hsapiens.NCBI.T2T.CHM13v2.0)
    library(org.Hs.eg.db)
    
    # Follow this to add the custom genome
    # https://www.archrproject.com/bookdown/getting-set-up.html

    library(GenomicAlignments)
    library(GenomicFeatures)

    path_gff = "https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/annotation/chm13v2.0_RefSeq_Liftoff_v5.1.gff3.gz"
    tx <- GenomicFeatures::makeTxDbFromGFF(path_gff)
                 
    genomeAnnotation <- ArchR::createGenomeAnnotation(BSgenome.Hsapiens.NCBI.T2T.CHM13v2.0)
    geneAnnotation   <- ArchR::createGeneAnnotation(TxDb = tx, OrgDb = org.Hs.eg.db)
 
} else if (xargs$genome == "mm39") {
  
  library(BSgenome.Mmusculus.UCSC.mm39)
  library(org.Mm.eg.db)
  library(TxDb.Mmusculus.UCSC.mm39.refGene)
  
  genomeAnnotation <- ArchR::createGenomeAnnotation(BSgenome.Mmusculus.UCSC.mm39)
  geneAnnotation   <- ArchR::createGeneAnnotation(TxDb = TxDb.Mmusculus.UCSC.mm39.refGene, OrgDb = org.Mm.eg.db)
  
} else {
  stop("Unsupported genome: ", xargs$genome)
}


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

# Attempts to prevent the infamous "HDF5. File accessibility. Unable to open file" error
Sys.setenv(HDF5_USE_FILE_LOCKING = "FALSE")
Sys.setenv(RHDF5_USE_FILE_LOCKING = "FALSE")


# We here set the filter criteria to 0 so that ArchR does not fail for bad samples. It can then be filtered later by the user

ArrowFiles <- createArrowFiles(
    inputFiles = inputFiles,
    sampleNames = sampleNames,
    minTSS = 0, # Can be filtered more stringently later
    minFrags = xargs$minFrags,
    addTileMat = TRUE,
    geneAnnotation = geneAnnotation,
    genomeAnnotation = genomeAnnotation,
    logFile = xargs$log,
    addGeneScoreMat = FALSE,
    subThreading = FALSE,
    threads = 1, # avoid potential issues with HDF5 accessibility
    force = TRUE
)

ArchRProject <- ArchRProject(ArrowFiles = ArrowFiles,
                             outputDirectory = outdir,
                             copyArrows = TRUE, 
                             threads = 1)


saveRDS(ArchRProject, paste0(outdir, "/ArchRProject.minFrags", xargs$minFrags, ".rds"))# qs::qsave(ArchRProject, paste0(outdir, "/ArchRProject.minFrags", xargs$minFrags, ".qs"), nthreads = xargs$threads)
