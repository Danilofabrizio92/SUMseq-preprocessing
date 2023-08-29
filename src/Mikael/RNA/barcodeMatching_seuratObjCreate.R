# get overlapping barcodes between ATAC and RNA
library(data.table)
library(Matrix)
library(strex)
library(qs)

setwd("/g/scb/zaugg/zaugg_shared/projects/midaseq/preprocessing/macrophageNeuron/macrophage/")

atac <- fread("ATAC/barcodes.tsv", header = T)
atac$x <- sub("chromap#","",atac$x)

rna <- fread("RNA/barcodes.tsv", header = T)

bc <- atac[atac$x %in% rna$x,]

peaks <- readMM("ATAC/matrix.mtx")
colnames(peaks) <- fread("ATAC/barcodes.tsv", header = T)$x
rownames(peaks) <- fread("ATAC/features.tsv", header = T)$x

colnames(peaks) <- sub("chromap#","",colnames(peaks))

peaks <- peaks[,colnames(peaks) %in% bc$x]

writeMM(peaks, "combined/matrix.ATAC.matched.mtx")
write.table(colnames(peaks), "combined/barcodes.ATAC.matched.tsv", sep = "\t", row.names = F, quote = F)
write.table(rownames(peaks), "combined/features.ATAC.matched.tsv", sep = "\t", row.names = F, quote = F)


genes <- readMM("RNA/matrix.mtx")
colnames(genes) <- fread("RNA/barcodes.tsv", header = T)$x
rownames(genes) <- fread("RNA/features.tsv", header = T)$x

genes <- genes[,colnames(genes) %in% bc$x]

writeMM(genes, "combined/matrix.RNA.matched.mtx")
write.table(colnames(genes), "combined/barcodes.RNA.matched.tsv", sep = "\t", row.names = F, quote = F)
write.table(rownames(genes), "combined/features.RNA.matched.tsv", sep = "\t", row.names = F, quote = F)

# seurat obj
library(Seurat)
library(Signac)
library(ArchR)

seurat <- CreateSeuratObject(counts = genes)
archr <- qread("ATAC/ArchRProject.peakCall.qs")

seurat[['ATAC']] <- CreateChromatinAssay(counts = peaks, ranges = getPeakSet(archr))

qsave(seurat, "combined/seuratObj.qs")


# meta
seurat$cellbarcode <- sub("-.*","",rownames(seurat@meta.data))
seurat$sampleID <- sub("Macrophages_","",sub(".*-","",rownames(seurat@meta.data)))
seurat$state <- sub("_.*","",seurat$sampleID)
seurat$timepoint <- sub("_.*","",str_after_first(seurat$sampleID, "_"))
seurat$timepoint[seurat$timepoint == "unstim"] <- "0h"

seurat$stateAndTimepoint <- paste0(seurat$state,"-",seurat$timepoint)

# filter too high collision rate
freq <- data.frame(table(seurat$cellbarcode))
table(freq$Freq)

max <- 17

## metadata / cell
metrics <- seurat@meta.data

dupMetrics <- matrix(nrow = nrow(metrics), ncol = max,
                     dimnames = list(metrics$cellbarcode,
                                     paste0(1:max, " nuclei")))

library(plyr)
q <- "nCount_ATAC"
for(j in colnames(dupMetrics)) {
    n <- as.numeric(sub(" nuclei", "", j))

    bcX <- data.frame(bc = metrics$cellbarcode)
    bcX <- ddply(bcX, .(bc), nrow)
    bcX <- as.character(bcX$bc[bcX$V1 %in% n])

    sub <- metrics[metrics$cellbarcode %in% bcX,]
    dupMetrics[,j] <- unlist(sub[match(rownames(dupMetrics), sub$cellbarcode), q])
}

dupMetrics <- data.frame(dupMetrics)
colnames(dupMetrics) <- paste0(1:max, " nuclei")

dupMetricsMelt <- melt(dupMetrics)

pltdir <- "/g/scb/zaugg/zaugg_shared/projects/midaseq/interpretation/macrophages/"
png(paste0(pltdir,"dupMetrics_Frags.png"), width = 1200, height = 500, res = 100)
ggplot(dupMetricsMelt, aes(variable, log10(value))) +
    geom_boxplot(outlier.shape = NA, color = "black") +
    theme_minimal() +
    xlab("") + ylab("log10(UMI)") +
    theme(axis.title = element_text(color = "black", size = 16),
          axis.text = element_text(color = "black", size = 12),
          axis.text.x = element_text(angle = 45, vjust = .8, hjust = 1.2)) +
  ylim(2.25,4)
dev.off()

# RNA: dip after 5 nuclei
# ATAC: similar to RNA

# filter out > 5 nuclei in droplet
cbKeep <- freq$Var1[freq$Freq < 5]

seurat <- subset(seurat, subset = cellbarcode %in% cbKeep)

# basic normalisation and dim reduction
# RNA
normRNA <- Matrix::readMM("combined/matrix.RNA.matched.normalised.mtx.gz")
colnames(normRNA) <- fread("combined/barcodes.RNA.matched.tsv.gz", header = T)$x
rownames(normRNA) <- fread("combined/features.RNA.matched.tsv.gz", header = T)$x

seurat@assays$RNA@scale.data <- as.matrix(normRNA[,colnames(normRNA) %in% colnames(seurat)])
DefaultAssay(seurat) <- "RNA"
seurat <- FindVariableFeatures(seurat)
seurat <- RunPCA(seurat)

# ATAC
DefaultAssay(seurat) <- "ATAC"
seurat <- RunTFIDF(seurat)
seurat <- FindTopFeatures(seurat, min.cutoff = 'q0')
seurat <- RunSVD(seurat)
seurat <- RunUMAP(seurat, reduction = 'lsi', dims = 2:50, reduction.name = "umap.atac", reduction.key = "atacUMAP_")

# coembbed
seurat <- FindMultiModalNeighbors(seurat, reduction.list = list("pca", "lsi"), dims.list = list(1:50, 2:50))
seurat <- RunUMAP(seurat, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")

png(paste0(pltdir,"wnn_umap.png"), width = 1000, height = 900, res = 150)
DimPlot(seurat, reduction = "wnn.umap", group.by = "stateAndTimepoint",
label = TRUE, label.size = 4, label.box = T, repel = TRUE, cols = DiscretePalette(length(unique(seurat$stateAndTimepoint)), palette = "polychrome"),
pt.size=.2)
dev.off()

qsave(seurat, "combined/seuratObj.filtered.dimRed.qs")
