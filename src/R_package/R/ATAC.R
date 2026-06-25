

run_ArchR <- function() {
    
    
    ## Define root dir
    dir <- '/scratch/marttine/macrophageNeuron/ATAC/' ## output dir from fragment file generation
    dir2 <- '/g/scb/zaugg/zaugg_shared/projects/midaseq/preprocessing/macrophageNeuron/macrophage/ATAC/' ## output dir for downstream analysis
    setwd(dir2)
    
    ## Set genome
    addArchRGenome("hg38")
    
    ## Set threads
    addArchRThreads(threads = 12)
    
    ################
    ## ArchR file ##
    ################
    
    ArrowFiles <- createArrowFiles(
        inputFiles = paste0(dir, "chromapCombined_Macrophages.sorted.bed.gz"),
        sampleNames = "chromap",
        minTSS = 4,
        minFrags = 500,
        addTileMat = TRUE,
        addGeneScoreMat = FALSE,
        force = T,
        threads = 1
    )
    
    ArchRProject <- ArchRProject(ArrowFiles = paste0(dir2,ArrowFiles),
                                 outputDirectory = paste0(dir2),
                                 copyArrows = F)
    
    saveRDS(ArchRProject,"ArchRProject.unfiltered.rds") # qsave(ArchRProject, "ArchRProject.unfiltered.qs")
    ArchRProject <- readRDS("ArchRProject.unfiltered.rds") # ArchRProject <- qread("ArchRProject.unfiltered.qs")
    
    df <- getCellColData(ArchRProject, select = c("nFrags", "TSSEnrichment", "PromoterRatio"))
    df$log10nFrags <- log10(df$nFrags)
    
    df <- data.frame(df)
    df <- df[df$nFrags > 1000,]
    
    png("preQCplots.comp.png", height = 400, width = 800)
    ggplot(data = df, mapping = aes(log10nFrags, PromoterRatio)) +
        geom_pointdensity(size = .2) +
        scale_color_viridis() +
        theme_minimal() + theme(legend.position = "none") +
        xlab("log10(fragments/cell)") + ylab("Fraction reads in promoter") +
        ggplot(data = df, mapping = aes(log10nFrags, TSSEnrichment)) +
        geom_pointdensity(size = .2) +
        scale_color_viridis() +
        theme_minimal() + theme(legend.position = "none") +
        xlab("log10(fragments/cell)") + ylab("TSS enrichment score")
    dev.off()
    
    nFrags <- 3000
    TSS <- 3
    Pr <- 0.08
    
    ArchRProject <- ArchRProject[ArchRProject$TSSEnrichment >= TSS & ArchRProject$nFrags >= nFrags & ArchRProject$PromoterRatio >= Pr]
    
    ## frag plot
    fragPlotDf <- plotFragmentSizes(ArchRProj = ArchRProject,
                                    groupBy = "Sample",
                                    maxSize = 750,
                                    returnDF = TRUE)
    saveRDS(fragPlotDf, "fragPlotDf.rds") # qsave(fragPlotDf, "fragPlotDf.qs")
    
    pdf("fragmentPlot.pdf")
    ggplot(data.frame(fragPlotDf), aes(fragmentSize, fragmentPercent)) + geom_line() + theme_minimal() + ylab("")
    dev.off()
    
    ## tss plot
    tssDf <- plotTSSEnrichment(ArchRProj = ArchRProject,
                               groupBy = "Sample",
                               returnDF = TRUE)
    saveRDS(tssDf, "tssDf.rds") # qsave(tssDf, "tssDf.qs")
    
    pdf("fragmentPlot.pdf")
    tssPlot <- ggplot(data.frame(tssDf), aes(x,smoothValue)) + geom_line() + theme_minimal() +
        ylab("TSS enrichment score") + xlab("Distance from center (bp)")
    dev.off()
    
    
    ################################
    ## Dim reduction / projection ##
    ################################
    
    ArchRProject <- addIterativeLSI(
        ArchRProj = ArchRProject,
        useMatrix = "TileMatrix",
        name = "IterativeLSI",
        iterations = 2,
        clusterParams = list(
            resolution = c(0.2),
            sampleCells = 10000,
            n.start = 10),
        varFeatures = 25000,
        dimsToUse = 2:30,
        force = T)
    
    
    ArchRProject <- addClusters(
        input = ArchRProject,
        reducedDims = "IterativeLSI",
        dimsToUse = 2:30,
        method = "Seurat",
        name = "Clusters",
        resolution = 0.9,
        maxClusters = 25,
        algorithm = 3,
        force = T)
    
    ArchRProject <- addUMAP(
        ArchRProj = ArchRProject,
        reducedDims = "IterativeLSI",
        name = "UMAP",
        dimsToUse = 2:30,
        nNeighbors = 30,
        minDist = 1,
        metric = "cosine",
        force = T)
    
    saveRDS(ArchRProject, "ArchRProject.rds") # qsave(ArchRProject, "ArchRProject.qs")
    ArchRProject <- readRDS("ArchRProject.rds") # ArchRProject <- qread("ArchRProject.qs")
    
    # add metadata
    ArchRProject$sampleID <- str_after_first(rownames(ArchRProject@cellColData), "_")
    
    ArchRProject$state <- str_before_first(ArchRProject$sampleID, "_")
    
    ArchRProject$timepoint <- str_before_first(str_after_first(ArchRProject$sampleID, "_"),"_")
    ArchRProject$timepoint[ArchRProject$timepoint == "unstim"] <- "0h"
    
    ArchRProject$replicate <- str_after_last(ArchRProject$sampleID, "_")
    
    saveRDS(ArchRProject, "ArchRProject.rds") # qsave(ArchRProject, "ArchRProject.qs")
    
    
    p <- plotEmbedding(ArchRProj = ArchRProject,
                       colorBy = "cellColData",
                       name = "Clusters",
                       embedding = "UMAP") +
        plotEmbedding(ArchRProj = ArchRProject,
                      colorBy = "cellColData",
                      name = "state",
                      embedding = "UMAP") +
        plotEmbedding(ArchRProj = ArchRProject,
                      colorBy = "cellColData",
                      name = "timepoint",
                      embedding = "UMAP")
    
    png("umap.pre.png", height = 1200, width = 2400)
    p
    dev.off()
    
    umapDims <- ArchRProject@embeddings$UMAP$df
    colnames(umapDims) <- c("umap1","umap2")
    
    ArchRProject$stateTime <- paste0(ArchRProject$state,"-",ArchRProject$timepoint)
    umapDims$id <- ArchRProject$stateTime
    umapDims$state <- ArchRProject$state
    
    png("umap.pre.png", height = 600, width = 700)
    ggplot(umapDims, aes(umap1,umap2,color=id)) + geom_point(size = .25) +
        scale_color_manual(values=as.vector(polychrome(length(unique(umapDims$id))))) +
        guides(color = guide_legend(override.aes = list(size=10))) +
        theme_classic()
    dev.off()
    
    png("umap.pre2.png", height = 600, width = 2100)
    ggplot(umapDims, aes(umap1,umap2,color=id)) + geom_point(size = .25) +
        facet_wrap(~state) +
        scale_color_manual(values=as.vector(polychrome(length(unique(umapDims$id))))) +
        guides(color = guide_legend(override.aes = list(size=10))) +
        theme_classic()
    dev.off()
    
    
    ##############################
    ## Pseudo-bulk peak calling ##
    ##############################
    
    ## Make pseudo-bulk grouping
    ArchRProject <- addGroupCoverages(ArchRProj = ArchRProject,
                                      groupBy = "stateTime",
                                      force = F)
    
    saveRDS(ArchRProject, "ArchRProject.peakCall.rds") # qsave(ArchRProject, "ArchRProject.peakCall.qs")
    
    pathToMacs2 <- findMacs2()
    
    ArchRProject <- addReproduciblePeakSet(
        ArchRProj = ArchRProject,
        groupBy = "stateTime",
        pathToMacs2 = pathToMacs2,
        reproducibility = "2",
        peaksPerCell = 500,
        maxPeaks = 100000,
        cutOff = 0.05,
        force = F)
    
    ArchRProject <- addPeakMatrix(ArchRProject)
    
    saveRDS(ArchRProject, "ArchRProject.peakCall.rds") # qsave(ArchRProject, "ArchRProject.peakCall.qs")
    ArchRProject <- readRDS("ArchRProject.peakCall.rds") # ArchRProject <- qread("ArchRProject.peakCall.qs")
    
    png("peakCallQC.png")
    ArchRProject$log10nFrags <- log10(ArchRProject$nFrags)
    ggplot(data = data.frame(ArchRProject@cellColData), mapping = aes(log10nFrags, FRIP)) +
        geom_pointdensity(size = .75) +
        scale_color_viridis() +
        theme_minimal() + theme(legend.position = "none") +
        xlab("log10(fragments/cell") + ylab("Fraction reads in peaks") +
        
        ggplot(data = data.frame(ArchRProject@cellColData), mapping = aes(log10nFrags, FRIP, color = state)) +
        geom_point(size = .2) +
        scale_color_viridis_d() +
        theme_minimal() +
        xlab("log10(fragments/cell") + ylab("Fraction reads in peaks") +
        
        ggplot(data = data.frame(ArchRProject@cellColData), mapping = aes(TSSEnrichment, FRIP)) +
        geom_pointdensity(size = .75) +
        scale_color_viridis() +
        theme_minimal() + theme(legend.position = "none") +
        xlab("TSS score") + ylab("Fraction reads in peaks") +
        
        ggplot(data = data.frame(ArchRProject@cellColData), mapping = aes(NucleosomeRatio, FRIP)) +
        geom_pointdensity(size = .75) +
        scale_color_viridis() +
        theme_minimal() + theme(legend.position = "none") +
        xlab("NR") + ylab("Fraction reads in peaks")
    
    dev.off()
    
    ## output peak matrix
    peakMatrix <- getMatrixFromProject(
        ArchRProj = ArchRProject,
        useMatrix = "PeakMatrix",
        verbose = TRUE,
        binarize = FALSE)
    
    
    peaks <- peakMatrix@assays@data$PeakMatrix
    rownames(peaks) <- paste0(peakMatrix@rowRanges@seqnames,"-",
                              peakMatrix@rowRanges@ranges@start,"-",
                              (peakMatrix@rowRanges@ranges@start + peakMatrix@rowRanges@ranges@width - 1))
    
    writeMM(peaks, "matrix.mtx")
    write.table(colnames(peaks), "barcodes.tsv", sep = "\t", row.names = F, quote = F)
    write.table(rownames(peaks), "features.tsv", sep = "\t", row.names = F, quote = F)
    
    #########################
    ## chromVAR deviations ##
    #########################
    
    ## Add background peaks
    ArchRProject <- addBgdPeaks(ArchRProject)
    
    ## Add motif annotations
    ArchRProject <- addMotifAnnotations(ArchRProj = ArchRProject,
                                        motifSet = "cisbp",
                                        name = "Motif")
    
    ## Add deviation matrix
    ArchRProject <- addDeviationsMatrix(
        ArchRProj = ArchRProject,
        peakAnnotation = "Motif",
        force = TRUE)
    
    saveRDS(ArchRProject, "ArchRProject.peakCall.rds") # qsave(ArchRProject, "ArchRProject.peakCall.qs")
    
    
}
