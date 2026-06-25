#       #
# TODOs #
#       #

# TODO: Convert to relative fraction of chrM reads
# TODO: Need to correct the one sample with a wrong name (t14 cond1 vs cond2) ?
# log counts for feature plots (in addition or as a replacement?)
# check RNA: Where do we lose most of the reads? Reads from cells vs non cells, highly expressed genes per conditon

createSeuratObject <- function() {
    
    
    ## INITIAL PREPROCESSING; 
    redoPreprocessing = FALSE
    if (redoPreprocessing) {
        
        outputDir = "/g/zaugg/carnold/Projects/misc/scifi_data_August23"
        file_seurat = "/g/scb/zaugg/marttine/BM_atlas/combined/seuratObj.rds"
        
        assayName_RNA = "RNA"
        assayName_ATAC = "ATAC"
        SCT_nDimensions = 50
        dimensionsToIgnore_LSI_ATAC = 1
        returnOnlyVarGenes = TRUE
        
        seu.s <- readRDS(file_seurat) # seu.s = qs::qread(file_seurat)
        
        futile.logger::flog.info(paste0("Preparing RNA and ATAC data (RNA: SCTransform, PCA, UMAP; ATAC: TFID, FindTopFeatures, SVD, UMAP; combined: FindMultiModalNeighbors, UMAP). This may take a while."))
        
        Seurat::DefaultAssay(seu.s) <- assayName_RNA
        
        dimToUseRNA = seq_len(SCT_nDimensions)
        
        # Please note that this matrix is non-sparse, and can therefore take up a lot of memory if stored for all genes. 
        # To save memory, we store these values only for variable genes, by setting the return.only.var.genes = TRUE by default in the SCTransform() function call.
        seu.s <- Seurat::SCTransform(seu.s, verbose = FALSE, return.only.var.genes = returnOnlyVarGenes) %>% 
            Seurat::RunPCA() %>% 
            Seurat::RunUMAP(dims = dimToUseRNA, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')
        
        
        Seurat::DefaultAssay(seu.s) <- assayName_ATAC
        seu.s <- Signac::RunTFIDF(seu.s)
        seu.s <- Signac::FindTopFeatures(seu.s, min.cutoff = 'q0')
        seu.s <- Signac::RunSVD(seu.s)
        
        
        dimToUse_ATAC = setdiff(1:SCT_nDimensions, dimensionsToIgnore_LSI_ATAC)
        
        seu.s <- Seurat::RunUMAP(seu.s, reduction = 'lsi', dims = dimToUse_ATAC, reduction.name = "umap.atac", reduction.key = "atacUMAP_")
        
        # We calculate a WNN graph, representing a weighted combination of RNA and ATAC-seq modalities. We use this graph for UMAP visualization and clustering
        seu.s <- Seurat::FindMultiModalNeighbors(seu.s, reduction.list = list("pca", "lsi"), dims.list = list(dimToUseRNA, dimToUse_ATAC),
                                                 weighted.nn.name = "weighted.nn",
                                                 knn.graph.name = "wknn",
                                                 snn.graph.name = "wsnn")
        
        seu.s <- Seurat::RunUMAP(seu.s, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
        
        metadata_cells.df = stringr::str_split_fixed(rownames(seu.s@meta.data), pattern = "-", n = 2)
        seu.s = Seurat::AddMetaData(seu.s, metadata_cells.df[,2], col.name = "condition_full")
        
        seu.s = addMetaDataFromCondition(seu.s)
        
        
        seu.s = Seurat::AddMetaData(seu.s, paste0(seu.s@meta.data$celltype, "_", seu.s@meta.data$condition, "_", seu.s@meta.data$timepoint), col.name = "condition2")
        
        
        metadata_ATAC = readr::read_delim("/g/scb/zaugg/marttine/BM_atlas/ATAC/metadata.csv", delim = ",") %>%
            dplyr::rename(cell_ID = "...1") %>%
            dplyr::mutate(cell_ID = stringr::str_remove(cell_ID, "chromap#"),
                          cell_ID = stringr::str_remove(cell_ID, "_S\\d+$"))
        
        seu.s@meta.data$cell_ID = rownames(seu.s@meta.data)
        
        seu.s@meta.data = dplyr::left_join(seu.s@meta.data, metadata_ATAC, by = "cell_ID")
        rownames(seu.s@meta.data) = seu.s@meta.data$cell_ID
        
        # Add mitochondrial ratios
        seu.s[["RNA.percent.mt"]] <- PercentageFeatureSet(seu.s, pattern = "^MT-", assay = "SCT")
        
        # Add # chrM reads for ATAC
        file_fragmentFile_chrM = "/g/scb/zaugg/zaugg_shared/data/BM_atlas/data/2023_08/ATAC/fragments_chrM.bed.gz"
        fragm.chrM.df = readr::read_tsv(file_fragmentFile_chrM)
        colnames(fragm.chrM.df) = c("chr", "start", "end", "cell_ID", "nReads")
        
        fragm.chrM.df = dplyr::mutate(fragm.chrM.df,
                                      cell_ID = stringr::str_remove(cell_ID, "_S\\d+$"))
        
        fragm.chrM.counts.df = fragm.chrM.df %>%
            dplyr::group_by(cell_ID) %>%
            dplyr::summarise(ATAC.nReads.mt = sum(nReads))
        
        seu.s@meta.data = dplyr::left_join(seu.s@meta.data, fragm.chrM.counts.df , by = "cell_ID")
        rownames(seu.s@meta.data) = seu.s@meta.data$cell_ID
        
        
        
        file_seurat = paste0(outputDir, "/seuratObject.rds")
        saveRDS(seu.s,  file_seurat) # qs::qsave(seu.s,  file_seurat)
        
    } else {
        
        file_seurat = paste0(outputDir, "/seuratObject.rds")
        seu.s <- readRDS(file_seurat) # seu.s = qs::qread(file_seurat)
        
    }
    
    
    # DIM PLOT
    pdfFile = paste0(outputDir, "/dimPlots.pdf")
    grDevices::pdf(pdfFile, width = 15, height = 10)
    
    
    for (varCur in c("condition_full", "condition", "buffer", "celltype", "timepoint", "is_PEG")) {
        .doDimPlots(seu.s, groupBy = varCur, pdfFile = NULL) 
    }
    
    
    p1 <- Seurat::FeaturePlot(seu.s, reduction = "umap.rna",  features = "nFeature_RNA")  + ggtitle("RNA: nFeatures")
    p2 <- Seurat::FeaturePlot(seu.s, reduction = "umap.rna",  features = "nCount_RNA")  + ggtitle("RNA: nCounts")
    plot(p1 | p2 & theme(plot.title = element_text(hjust = 0.5)))
    
    p1 <- Seurat::FeaturePlot(seu.s, reduction = "umap.rna",  features = "nFeature_SCT")  + ggtitle("SCT: nFeatures")
    p2 <- Seurat::FeaturePlot(seu.s, reduction = "umap.rna",  features = "nCount_SCT")  + ggtitle("SCT: nCounts")
    plot(p1 | p2 & theme(plot.title = element_text(hjust = 0.5)))
    
    p1 <- Seurat::FeaturePlot(seu.s, reduction = "umap.atac",  features = "nFeature_ATAC")  + ggtitle("ATAC: nFeatures")
    p2 <- Seurat::FeaturePlot(seu.s, reduction = "umap.atac",  features = "nCount_ATAC")  + ggtitle("ATAC: nCounts")
    plot(p1 | p2 & theme(plot.title = element_text(hjust = 0.5)))
    
    p3 <- Seurat::FeaturePlot(seu.s, reduction = "umap.rna",  features = "SCT.weight")  + ggtitle("SCT: Weight for WNN")
    p4 <- Seurat::FeaturePlot(seu.s, reduction = "umap.atac",  features = "ATAC.weight")  + ggtitle("ATAC: Weight for WNN")
    plot(p3 | p4 & theme(plot.title = element_text(hjust = 0.5)))
    
    for (varCur in c("nCount", "nFeature")) {
        
        p3 <- Seurat::FeaturePlot(seu.s, reduction = "wnn.umap",  features = paste0(varCur, "_ATAC"))  + ggtitle(paste0("Combined WNN:\n", varCur, " ATAC"))
        p4 <- Seurat::FeaturePlot(seu.s, reduction = "wnn.umap",  features = paste0(varCur, "_SCT"))   + ggtitle(paste0("Combined WNN:\n", varCur, " SCT"))
        plot(p3 | p4 & theme(plot.title = element_text(hjust = 0.5)))
        
    }
    
    dev.off()
    
    
    # Not needed, as the metadata already contains all
    # /scratch/pefstath/BM_Atlas/ATAC/230711_VH00558_371_AAAWKYHHV/chromapCombined.sorted.bed.gz fragment file
    # seu.s = Signac::TSSEnrichment(
    #   seu.s,
    #   tss.positions = NULL,
    #   n = NULL,
    #   fast = TRUE,
    #   assay = "ATAC",
    #   cells = NULL,
    #   process_n = 2000,
    #   verbose = TRUE
    # )
    
    pdfFile = paste0(outputDir, "/featurePlots.pdf")
    grDevices::pdf(pdfFile, width = 15, height = 10)
    # violin plots for UMI count, gene counts, fragment count, fraction of reads in peaks, tss score for cells grouped by sample
    metadata_test = setdiff(colnames(metadata_ATAC), c("cell_ID", "id", "Sample", "PassQC"))
    
    for (baseCur in c("condition_full", "condition", "buffer", "celltype", "timepoint", "is_PEG")) {
        
        for (varCur in c("RNA.percent.mt", "ATAC.nReads.mt", "nFeature_SCT", "nCount_SCT", "nFeature_RNA", "nCount_RNA", "nFeature_ATAC", "nCount_ATAC",  metadata_test)) {
            plot(Seurat::VlnPlot(seu.s, features = varCur, group.by = baseCur) + ggtitle(paste0("RNA + ATAC (all)\n", varCur, ", grouped by ", baseCur)))
            
        }
    }
    dev.off()
    
    for (i in 1:length(unique(seu.s@meta.data$condition2))) {
        table((seu.s@meta.data %>% dplyr::filter(condition2 == unique(seu.s@meta.data$condition2)[i]))$condition_full) %>% print()
    }
    
    # Subset Seurat object and focus on specific conditions for easier comparison
    for (condCur in unique(seu.s@meta.data$condition2)) {
        
        seu.subset.s = subset(seu.s, subset = condition2 == condCur)
        
        pdfFile = paste0(outputDir, "/featurePlots_", condCur, ".pdf")
        grDevices::pdf(pdfFile, width = 15, height = 10)
        # violin plots for UMI count, gene counts, fragment count, fraction of reads in peaks, tss score for cells grouped by sample
        metadata_test = setdiff(colnames(metadata_ATAC), c("cell_ID", "id", "Sample", "PassQC"))
        
        #for (baseCur in c("condition_full", "condition", "buffer", "celltype", "timepoint", "is_PEG")) {
        for (baseCur in c("condition_full", "buffer", "is_PEG")) {
            
            for (varCur in c("RNA.percent.mt", "ATAC.nReads.mt", "nFeature_SCT", "nCount_SCT", "nFeature_RNA", "nCount_RNA", "nFeature_ATAC", "nCount_ATAC", metadata_test)) {
                plot(Seurat::VlnPlot(seu.subset.s, features = varCur, group.by = baseCur) + ggtitle(paste0("RNA + ATAC (all)\n", varCur, ", grouped by ", baseCur)))
                
            }
        }
        dev.off()
    }
    
    
    
    
    
    #                             #
    # ANALYZE THE UNMATCHED CELLS #
    #                             #
    
    # Matrices for RNA after (lenient) cell calling: /g/scb/zaugg/marttine/BM_atlas/RNA/ files matrix.mtx,features.tsv,barcodes.tsv
    # Only cutoff for RNA so far is min. 100 features/cell
    file_counts_RNA = "/g/scb/zaugg/marttine/BM_atlas/RNA/matrix.mtx"
    file_metadata_RNA = "/g/scb/zaugg/marttine/BM_atlas/RNA/features.tsv"
    file_barcodes_RNA = "/g/scb/zaugg/marttine/BM_atlas/RNA/barcodes.tsv"
    
    expression_matrix <- ReadMtx(
        mtx = file_counts_RNA , features = file_metadata_RNA,
        cells = file_barcodes_RNA, feature.column = 1, skip.cell = 1, skip.feature = 1
    )
    
    colnames(expression_matrix) = stringr::str_remove(colnames(expression_matrix), pattern = "_[NACTG]+$")
    
    seu.RNA.s = CreateSeuratObject(counts =   expression_matrix,   project = "RNA_only", )
    
    head(seu.RNA.s@meta.data)
    
    seu.RNA.s = Seurat::AddMetaData(seu.RNA.s, metadata =  rownames(seu.RNA.s@meta.data) %in% rownames(seu.s@meta.data), col.name = "isMatchedATAC")
    
    table(seu.RNA.s@meta.data$isMatchedATAC)
    
    
    seu.RNA.s <- Seurat::SCTransform(seu.RNA.s, verbose = FALSE, return.only.var.genes = returnOnlyVarGenes) %>% 
        Seurat::RunPCA() %>% 
        Seurat::RunUMAP(dims = dimToUseRNA, reduction.name = 'umap.rna', reduction.key = 'rnaUMAP_')
    
    # Add other metadata (not needed, as this is only atac metadata)
    # seu.RNA.s@meta.data$cell_ID = rownames(seu.RNA.s@meta.data)
    # 
    # seu.RNA.s@meta.data = dplyr::left_join(seu.RNA.s@meta.data, metadata_ATAC, by = "cell_ID")
    # rownames(seu.RNA.s@meta.data) = seu.RNA.s@meta.data$cell_ID
    seu.RNA.s = Seurat::AddMetaData(seu.RNA.s, rownames(seu.RNA.s@meta.data), col.name = "condition_full")
    seu.RNA.s@meta.data$condition_full = stringr::str_remove(seu.RNA.s@meta.data$condition_full, pattern = "^[ACGTN]+-")
    
    seu.RNA.s = addMetaDataFromCondition(seu.RNA.s)
    
    
    seu.RNA.s[["RNA.percent.mt"]] <- PercentageFeatureSet(seu.RNA.s, pattern = "^MT-", assay = "SCT")
    
    file_seurat = paste0(outputDir, "/seuratObject_RNA.rds")
    saveRDS(seu.RNA.s,  file_seurat) # qs::qsave(seu.RNA.s,  file_seurat)
    
    
    pdfFile = paste0(outputDir, "/dimPlots_RNA.pdf")
    grDevices::pdf(pdfFile, width = 15, height = 10)
    
    
    for (varCur in c("condition_full", "condition", "buffer", "celltype", "timepoint", "is_PEG", "isMatchedATAC")) {
        p1 <- Seurat::DimPlot(seu.RNA.s, reduction = "umap.rna", group.by = varCur)  + ggtitle(paste0("RNA (all)\n", varCur)) 
        plot(p1)
    }
    
    dev.off()
    
    
    pdfFile = paste0(outputDir, "/featurePlots_RNA.pdf")
    grDevices::pdf(pdfFile, width = 15, height = 10)
    
    for (baseCur in c("condition_full", "condition", "buffer", "celltype", "timepoint", "is_PEG", "isMatchedATAC")) {
        
        for (varCur in c("percent.mt", "nFeature_SCT", "nCount_SCT", "nFeature_RNA", "nCount_RNA")) {
            plot(Seurat::VlnPlot(seu.RNA.s, features = varCur, group.by = baseCur) + ggtitle(paste0("RNA (all)\n", varCur, ", grouped by ", baseCur)) )
            
        }
    }
    dev.off()
    
    
    
    #      #
    # ATAC #
    #      #
    
    # Matrices for ATAC after cell calling: /g/scb/zaugg/marttine/BM_atlas/ATAC/ files matrix.mtx,features.tsv,barcodes.tsv,peakRanges.qs
    # Cutoffs for ATAC cell calling: >= 2500 fragments, TSS score >= 3, promoter ratio >= 0.08
    
    library(Signac)
    
    cells.df = read_tsv("/g/scb/zaugg/marttine/BM_atlas/ATAC/barcodes.tsv") %>%
        dplyr::mutate(x = stringr::str_remove(x, "chromap#"))
    
    write_tsv(cells.df, file = "/g/scb/zaugg/zaugg_shared/data/BM_atlas/data/2023_08/ATAC/barcodes.mod.tsv", col_names = FALSE)
    
    count_matrix <- ReadMtx(
        mtx = "/g/scb/zaugg/marttine/BM_atlas/ATAC/matrix.mtx" , features = "/g/scb/zaugg/marttine/BM_atlas/ATAC/features.tsv",
        cells = "/g/scb/zaugg/zaugg_shared/data/BM_atlas/data/2023_08/ATAC/barcodes.mod.tsv", feature.column = 1, skip.cell = 0, skip.feature = 1
    )
    
    
    chrom_assay <- CreateChromatinAssay(
        counts = count_matrix,
        sep = c(":", "-"),
        fragments = '/g/scb/zaugg/zaugg_shared/data/BM_atlas/data/2023_08/ATAC/fragments.bed.gz',
        min.cells = 0,
        min.features = 0
    )
    
    seu.ATAC.s <- CreateSeuratObject(
        counts = chrom_assay,
        assay = "ATAC"
    )
    
    # Rename cells and remove S_\d+ suffix
    seu.ATAC.s = SeuratObject::RenameCells(seu.ATAC.s, new.names = stringr::str_remove(rownames(seu.ATAC.s@meta.data), "_S\\d+$"))
    
    
    seu.ATAC.s = Seurat::AddMetaData(seu.ATAC.s, rownames(seu.ATAC.s@meta.data), col.name = "condition_full")
    seu.ATAC.s@meta.data$condition_full = stringr::str_remove(seu.ATAC.s@meta.data$condition_full, pattern = "^[ACGTN]+-")
    seu.ATAC.s = addMetaDataFromCondition(seu.ATAC.s)
    
    # Add chrM reads
    
    seu.ATAC.s@meta.data = dplyr::left_join(seu.ATAC.s@meta.data, fragm.chrM.counts.df , by = "cell_ID")
    rownames(seu.ATAC.s@meta.data) = seu.ATAC.s@meta.data$cell_ID
    
    
    seu.ATAC.s@meta.data$cell_ID = rownames(seu.ATAC.s@meta.data)
    
    seu.ATAC.s@meta.data = dplyr::left_join(seu.ATAC.s@meta.data, metadata_ATAC, by = "cell_ID")
    rownames(seu.ATAC.s@meta.data) = seu.ATAC.s@meta.data$cell_ID
    
    seu.ATAC.s = Seurat::AddMetaData(seu.ATAC.s, metadata =  rownames(seu.ATAC.s@meta.data) %in% rownames(seu.s@meta.data), col.name = "isMatchedRNA")
    
    seu.ATAC.s = Seurat::AddMetaData(seu.ATAC.s, paste0(seu.ATAC.s@meta.data$celltype, "_", 
                                                        seu.ATAC.s@meta.data$condition, "_", 
                                                        seu.ATAC.s@meta.data$timepoint), col.name = "condition2")
    
    
    ## DATA PROCESSING
    seu.ATAC.s <- Signac::RunTFIDF(seu.ATAC.s)
    seu.ATAC.s <- Signac::FindTopFeatures(seu.ATAC.s, min.cutoff = 'q0')
    seu.ATAC.s <- Signac::RunSVD(seu.ATAC.s)
    
    dimToUse_ATAC = setdiff(1:SCT_nDimensions, dimensionsToIgnore_LSI_ATAC)
    
    seu.ATAC.s <- Seurat::RunUMAP(seu.ATAC.s, reduction = 'lsi', dims = dimToUse_ATAC, reduction.name = "umap.atac", reduction.key = "atacUMAP_")
    
    
    
    
    file_seurat = paste0(outputDir, "/seuratObject_ATAC.rds")
    saveRDS(seu.ATAC.s,  file_seurat) # qs::qsave(seu.ATAC.s,  file_seurat)
    
    
    pdfFile = paste0(outputDir, "/dimPlots_ATAC.pdf")
    grDevices::pdf(pdfFile, width = 15, height = 10)
    
    
    for (varCur in c("condition_full", "condition", "condition2", "buffer", "celltype", "timepoint", "is_PEG", "isMatchedRNA")) {
        p1 <- Seurat::DimPlot(seu.ATAC.s, reduction = "umap.atac", group.by = varCur)  + ggtitle(paste0("ATAC (all)\n", varCur))
        plot(p1)
    }
    
    dev.off()
    
    
    pdfFile = paste0(outputDir, "/featurePlots_ATAC.pdf")
    grDevices::pdf(pdfFile, width = 15, height = 10)
    
    
    for (baseCur in c("condition_full", "condition", "condition2", "buffer", "celltype", "timepoint", "is_PEG", "isMatchedRNA")) {
        
        for (varCur in c("nFeature_ATAC", "nCount_ATAC", "ATAC.nReads.mt", metadata_test)) {
            plot(Seurat::VlnPlot(seu.ATAC.s, features = varCur, group.by = baseCur) + ggtitle(paste0("ATAC (all)\n", varCur, ", grouped by ", baseCur)))
            
        }
    }
    
    dev.off()
    
    
    # Subset Seurat object and focus on specific conditions for easier comparison
    for (condCur in unique(seu.ATAC.s@meta.data$condition2)) {
        
        seu.ATAC.subset.s = subset(seu.ATAC.s, subset = condition2 == condCur)
        
        pdfFile = paste0(outputDir, "/featurePlots_ATAC_", condCur, ".pdf")
        grDevices::pdf(pdfFile, width = 15, height = 10)
        # violin plots for UMI count, gene counts, fragment count, fraction of reads in peaks, tss score for cells grouped by sample
        metadata_test = setdiff(colnames(metadata_ATAC), c("cell_ID", "id", "Sample", "PassQC"))
        
        #for (baseCur in c("condition_full", "condition", "buffer", "celltype", "timepoint", "is_PEG")) {
        for (baseCur in c("condition_full", "buffer", "is_PEG")) {
            
            for (varCur in c("ATAC.nReads.mt", "nFeature_ATAC", "nCount_ATAC", metadata_test)) {
                plot(Seurat::VlnPlot(seu.ATAC.subset.s, features = varCur, group.by = baseCur) + ggtitle(paste0("ATAC (all)\n", varCur, ", grouped by ", baseCur)))
                
            }
        }
        dev.off()
    }
    
    
    ## Fragment length distribution
    
    pdfFile = paste0(outputDir, "/fragmentLengthDistribution_ATAC.pdf")
    grDevices::pdf(pdfFile, width = 15, height = 10)
    
    plot(Signac::FragmentHistogram(seu.ATAC.s, assay = "ATAC") + ggtitle(paste0("ATAC (all)\n")))
    for (baseCur in c("condition_full", "condition", "condition2", "buffer", "celltype", "timepoint", "is_PEG", "isMatchedRNA")) {
        
        plot(Signac::FragmentHistogram(seu.ATAC.s, assay = "ATAC", group.by = baseCur) + ggtitle(paste0("ATAC (all)\nGrouped by ", baseCur)))
    }
    
    dev.off()
    
    
    
    
}





#metadata_cells.df = stringr::str_split_fixed(seu.s@meta.data$condition, pattern = "_", n = 5)
addMetaDataFromCondition <- function(seu.s) {
  
  seu.s = Seurat::AddMetaData(seu.s, stringr::str_detect(seu.s@meta.data$condition_full, "HL"),  col.name = "is_HL")
  seu.s = Seurat::AddMetaData(seu.s, stringr::str_detect(seu.s@meta.data$condition_full, "DIG"),  col.name = "is_DIG")
  seu.s = Seurat::AddMetaData(seu.s, stringr::str_detect(seu.s@meta.data$condition_full, "CD34"),  col.name = "is_CD34")
  seu.s = Seurat::AddMetaData(seu.s, stringr::str_detect(seu.s@meta.data$condition_full, "hBM"),  col.name = "is_hBM_Tcell")
  seu.s = Seurat::AddMetaData(seu.s, stringr::str_detect(seu.s@meta.data$condition_full, "PEG"),  col.name = "is_PEG")
  seu.s = Seurat::AddMetaData(seu.s, stringr::str_detect(seu.s@meta.data$condition_full, "RTPC"),  col.name = "is_RTPC")
  seu.s = Seurat::AddMetaData(seu.s, stringr::str_detect(seu.s@meta.data$condition_full, "cond1"),  col.name = "is_cond1")
  seu.s = Seurat::AddMetaData(seu.s, stringr::str_detect(seu.s@meta.data$condition_full, "cond2"),  col.name = "is_cond2")
  
  seu.s@meta.data$condition = dplyr::case_when(seu.s@meta.data$is_cond1 ~ "cond1", seu.s@meta.data$is_cond2 ~ "cond2", TRUE ~ "NA(hbM)")
  
  seu.s@meta.data$buffer = dplyr::case_when(seu.s@meta.data$is_HL ~ "HL (I or II)", 
                                            seu.s@meta.data$is_DIG ~ "DIG (I or II)", 
                                            seu.s@meta.data$is_RTPC ~ "RTPC2x/4x (I or II)", 
                                            TRUE ~ NA)
  
  seu.s@meta.data$celltype = dplyr::case_when(seu.s@meta.data$is_CD34 ~ "CD34", 
                                              stringr::str_detect(seu.s@meta.data$condition_full, "hBM_rare") ~ "hBM-rare", 
                                              stringr::str_detect(seu.s@meta.data$condition_full, "hBM_Alive") ~ "hBM-Alive", 
                                              stringr::str_detect(seu.s@meta.data$condition_full, "hBM_Tcells") ~ "hBM-Tcells", 
                                              TRUE ~ NA)
  
  seu.s@meta.data$timepoint = dplyr::case_when(stringr::str_detect(seu.s@meta.data$condition_full, "_t0_") ~ "t0", 
                                               stringr::str_detect(seu.s@meta.data$condition_full, "_t7_") ~ "t7",
                                               stringr::str_detect(seu.s@meta.data$condition_full, "_t10_") ~ "t10",
                                               stringr::str_detect(seu.s@meta.data$condition_full, "_t14_") ~ "t14",
                                               TRUE ~ NA)
  
  seu.s
}


#' @import ggplot2
.doDimPlots <- function(seu.s, groupBy = "seurat_clusters", pdfFile) {
  
  
  if (!is.null(pdfFile)) {
    futile.logger::flog.info(paste0(" Writing DimPlot to file ", pdfFile))
    grDevices::pdf(pdfFile, width = 15, height = 10)
  }
  
  p1 <- Seurat::DimPlot(seu.s, reduction = "umap.rna", group.by = groupBy)  + ggtitle(paste0("RNA\n", groupBy))
  p2 <- Seurat::DimPlot(seu.s, reduction = "umap.atac", group.by = groupBy) + ggtitle(paste0("ATAC\n", groupBy))
  p3 <- Seurat::DimPlot(seu.s, reduction = "wnn.umap", group.by = groupBy)  + ggtitle(paste0("WNN\n", groupBy))
  plot(p1 + p2 + p3 + patchwork::plot_layout(guides = "collect") + theme(plot.title = element_text(hjust = 0.5))) 
  
  if (!is.null(pdfFile)) {
    grDevices::dev.off()
  }
  
  
}


#' @import ggplot2
.doFeaturePlots <- function(seu.s, groupBy = "seurat_clusters", pdfFile) {
  
  
  if (!is.null(pdfFile)) {
    futile.logger::flog.info(paste0(" Writing DimPlot to file ", pdfFile))
    grDevices::pdf(pdfFile, width = 15, height = 10)
  }
  
  p1 <- Seurat::FeaturePlot(seu.s, reduction = "umap.rna",  features = groupBy)  + ggtitle("RNA")
  p2 <- Seurat::FeaturePlot(seu.s, reduction = "umap.atac", group.by = groupBy, label = TRUE, label.size = 2.5, repel = TRUE) + ggtitle("ATAC")
  p3 <- Seurat::FeaturePlot(seu.s, reduction = "wnn.umap", group.by = groupBy, label = TRUE, label.size = 2.5, repel = TRUE)  + ggtitle("WNN")
  plot(p1 + p2 + p3 & Seurat::NoLegend() & theme(plot.title = element_text(hjust = 0.5)))
  
  if (!is.null(pdfFile)) {
    grDevices::dev.off()
  }
  
  
}
