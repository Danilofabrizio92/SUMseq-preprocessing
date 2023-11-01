
library(ComplexHeatmap)
library(RColorBrewer)
library(draw)
library(reshape2)


## R Markdown
#This all produces a dir with mapping stats, per cell stats, and then needed file for reading into seurat. In case it help, here I parse the STAR output to pull key metrics:
## Parse STAR outputs
dir <- file.path("/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/")
samples=read.table("/g/scb/zaugg/pefstath/SUMseq/src/workflow/example/input/metadata/sampleSheet_RNA.tsv", header = FALSE)

#samples$uniqueID <- paste0(samples$V1,"_",samples$V2)

starLog <- list()
for(sample in samples$V1) {
  tryCatch({
    l <- read.table(paste0(dir,sample,"/Log.final.out"), sep = "\t", fill = TRUE)
    l <- data.frame(metric = sub(":", "",sub(" \\|", "", stringr::str_trim(stringr::str_trim(l$V1, "left"), "right"))),
                    value = l$V2)
    l <- l[c(5,8,9,10:21,23:26,28:33,35:36),]
    l$id <- sub("_NNN.*","",sample)
    starLog[[sample]] <- l
  }, error=function(e){})
}

starMetrics <- do.call(rbind, starLog)
starMetrics$value <- sub("%","",starMetrics$value)
starMetrics$value <- as.numeric(starMetrics$value)

mappingStats <- list()
for(sample in samples$V1) {
  tryCatch({
    m <- read.csv(paste0(dir,sample, "/Solo.out/GeneFull/Summary.csv"), header = F, row.names = 1)
    colnames(m) <- "pct"
    m$id <- sub("_NNN.*","",sample)
    mappingStats[[sample]] <- m
  }, error=function(e){})
}

mapStats <- data.frame(Pct.read.with.valid.barcodes = unlist(lapply(mappingStats, function(x) x["Reads With Valid Barcodes","pct"])),
                       Pct.Reads.uniquely.mapped.genome = unlist(lapply(mappingStats, function(x) x["Reads Mapped to Genome: Unique","pct"])),
                       Pct.Reads.mapped.to.transcritome = unlist(lapply(mappingStats, function(x) x["Reads Mapped to GeneFull: Unique GeneFull","pct"])),
                       Sequencing.saturation = unlist(lapply(mappingStats, function(x) x["Sequencing Saturation","pct"])),
                       id = unlist(lapply(mappingStats, function(x) x["Sequencing Saturation","id"])))
mapStats <- melt(mapStats)
mapStats <- mapStats[,c(2:3,1)]
colnames(mapStats) <- colnames(starMetrics)

starMetrics <- rbind(starMetrics,mapStats)

# what to plot?
toPlot <- c("Number of input reads","Uniquely mapped reads number","Pct.Reads.uniquely.mapped.genome",
            "Pct.Reads.mapped.to.transcritome","% of reads mapped to multiple loci","% of reads mapped to too many loci",
            "% of reads unmapped too short","Pct.read.with.valid.barcodes","Sequencing.saturation")

# reformat to matrix for heatmap
d <- matrix(nrow = length(unique(starMetrics$id)), ncol = length(toPlot),
            dimnames = list(unique(starMetrics$id),toPlot))
for(i in rownames(d)) {
  for(j in colnames(d)) {
    d[i,j] <- as.numeric(starMetrics[starMetrics$id == i & starMetrics$metric == j,"value"])
  }
}

d[,c(3:4,8:9)] <- d[,c(3:4,8:9)] * 100

colnames(d) <- c("Number of\ninput reads","Uniquely mapped\nreads number","% reads\nuniquely mapped",
                 "% reads mapped\nto transcriptome","% reads mapped\nto multiple loci","% reads mapped\nto too many loci",
                 "% reads unmapped\ntoo short","% reads with\nvalid cell barcodes","Sequencing\nsaturation")


 h2 = Heatmap(d[,c(3:4,8:9)], show_column_names = T,
              cluster_columns = F,
              #col = viridis(100),
              #col = circlize::colorRamp2(c(0, 100), c("white", "#9A4A06")),
              name = "% reads",
              column_names_rot = 45,
              rect_gp = gpar(col = "black", lwd = 1),
              border_gp = gpar(col = "black", lty = 1),
              cell_fun = function(j, i, x, y, w, h, col) {
                grid.text(d[,c(3:4,8:9)][i, j], x, y, gp = gpar(col = "white"))})
 
 h3 = Heatmap(d[,5:7], show_column_names = T,
              cluster_columns = F,
              # right_annotation = row_ha,
              #col = viridis(100),
              # col = circlize::colorRamp2(c(0, 100), c("white", "#9A4A06")),
              name = "% reads",
              column_names_rot = 45,
              rect_gp = gpar(col = "black", lwd = 1),
              border_gp = gpar(col = "black", lty = 1),
              cell_fun = function(j, i, x, y, w, h, col) {
                grid.text(d[,5:7][i, j], x, y, gp = gpar(col = "white"))})
 
 h1 = Heatmap(d[,1:2], show_column_names = T,
             cluster_columns = F,
             name = "# of reads",
             #col = viridis(100),
             column_names_rot = 45,
             rect_gp = gpar(col = "black", lwd = 1),
             border_gp = gpar(col = "black", lty = 1),
             cell_fun = function(j, i, x, y, w, h, col) {
               grid.text(round(d[,1:2][i, j],1), x, y, gp = gpar(col = "white"))})

pdf(file = "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/QC/heatmap_all.pdf",   # The directory you want to save the file in
    width = 10, # The width of the plot in inches
    height = 10)

draw( h1 + h2 + h3,
     # column_title = "Note, colnames may be misleading, see STAR manual for definitions",
     padding = unit(c(20, 10, 2, 10), "mm"))

dev.off()


