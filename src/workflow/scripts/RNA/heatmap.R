#!/usr/local/bin/Rscript

library(ComplexHeatmap)
library(RColorBrewer)
library(draw)
library(reshape2)
library(argparse)
library(qs)
library(rhdf5)


parser <- ArgumentParser(description= 'Heatmap creation')
parser$add_argument('--sampleNames', '-s', help= 'Samples names', nargs = "+",  required= TRUE)
parser$add_argument('--STARDir', '-sd', help= 'STARsolo output folder', nargs= 1, required= TRUE) 
parser$add_argument('--logfile', '-f', help= 'STARsolo output Log.final file', nargs = "+",  required= TRUE)
parser$add_argument('--summaryfile', '-sf', help= 'STARsolo output Summary file', nargs = "+",  required= TRUE) 
parser$add_argument('--output', '-p', help= 'Plot', nargs= 1, required= TRUE) 
parser$add_argument('--dataframe', '-d', help= 'Dataframe', nargs= 1, required= TRUE)
parser$add_argument('--quantType', '-q', help= 'Feature quantification type', nargs= 1, required= TRUE) 
parser$add_argument('--cores', '-c', help= 'Cores to use', nargs= 1, required= TRUE) 

xargs <- list()
xargs <- parser$parse_args()


## R Markdown
#This all produces a dir with mapping stats, per cell stats, and then needed file for reading into seurat. In case it help, here I parse the STAR output to pull key metrics:
## Parse STAR outputs

# xargs <- list()
# xargs$STARDir <- file.path("/scratch/pefstath/output_cluster_RNA_AAC3FLFHV/RNA/3.STAR/")
# xargs$sampleNames <- read.table("/g/scb/zaugg/pefstath/SUMseq_RNA_AAC3FLFHV_V2/src/workflow/example/input/metadata/sampleSheet_RNA.tsv", header = FALSE)
# xargs$sampleNames <- xargs$sampleNames$V1
# xargs$quantType <- "GeneFull"
# xargs$output <- "/g/scb/zaugg/pefstath/SUMseq_RNA_AAC3FLFHV_V2/src/workflow/example/output/heatmap.pdf"
# xargs$dataframe <- "/g/scb/zaugg/pefstath/SUMseq_RNA_AAC3FLFHV_V2/src/workflow/example/output/heatmap/dataframe_trial.qs"

starLog <- list()
for(sample in xargs$sampleNames) {
  tryCatch({
    l <- read.table(paste0(xargs$STARDir,sample,"/Log.final.out"), sep = "\t", fill = TRUE) ####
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
for(sample in xargs$sampleNames) {
  tryCatch({
    m <- read.csv(paste0(xargs$STARDir,sample, "/Solo.out/", xargs$quantType ,"/Summary.csv"), header = F, row.names = 1)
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
mapStats <- reshape2::melt(mapStats)
mapStats <- mapStats[,c(2:3,1)]
colnames(mapStats) <- colnames(starMetrics)

starMetrics <- rbind(starMetrics,mapStats)

# what to plot?
toPlot <- c("Number of input reads","Uniquely mapped reads number","Pct.Reads.uniquely.mapped.genome",
            "Pct.Reads.mapped.to.transcritome","% of reads mapped to multiple loci","% of reads mapped to too many loci",
            "% of reads unmapped too short","Pct.read.with.valid.barcodes","Sequencing.saturation","Average mapped length")

# reformat to matrix for heatmap
df <- matrix(nrow = length(unique(starMetrics$id)), ncol = length(toPlot),
             dimnames = list(unique(starMetrics$id),toPlot))
for(i in rownames(df)) {
  for(j in colnames(df)) {
    df[i,j] <- as.numeric(starMetrics[starMetrics$id == i & starMetrics$metric == j,"value"])
  }
} <- matrix(nrow = length(unique(starMetrics$id)), ncol = length(toPlot),
            dimnames = list(unique(starMetrics$id),toPlot))
for(i in rownames(df)) {
  for(j in colnames(df)) {
    df[i,j] <- as.numeric(starMetrics[starMetrics$id == i & starMetrics$metric == j,"value"])
  }
}

df[,c(3:4,8:9)] <- df[,c(3:4,8:9)] * 100

colnames(df) <- c("Number of\ninput reads","Uniquely mapped\nreads number","% reads\nuniquely mapped",
                  "% reads mapped\nto transcriptome","% reads mapped\nto multiple loci","% reads mapped\nto too many loci",
                  "% reads unmapped\ntoo short","% reads with\nvalid cell barcodes","Sequencing\nsaturation", "Average\nmapped length")


# Assuming df is a data frame with the same number of rows as df_order
df_order <- df[ order(row.names(df)), ]

h1 = Heatmap(df_order[,1:2], 
             show_column_names = T,
             cluster_columns = F,             
             name = "n reads",
             col = viridisLite::plasma(100),
             column_names_rot = 45,
             rect_gp = gpar(col = "black", lwd = 1),
             border_gp = gpar(col = "black", lty = 1),
             cluster_rows = FALSE,
             cell_fun = function(j, i, x, y, w, h, col) {
               formatted_number <- format(round(df_order[,1:2][i, j], 1), big.mark = ",")
               grid.text(formatted_number, x, y, gp = gpar(col = "white", fontface = "bold"))
                }
             )

h2 = Heatmap(df_order[,c(3:9)], 
             show_column_names = T,
             cluster_columns = F,
             col = viridisLite::cividis(100),
             name = "%_reads",
             column_names_rot = 45,
             rect_gp = gpar(col = "black", lwd = 1),
             border_gp = gpar(col = "black", lty = 1),
             cluster_rows = FALSE,
             cell_fun = function(j, i, x, y, w, h, col) {
               grid.text(round(df[, c(3:10)][i, j], 1), x, y, gp = gpar(col = "white", fontface = "bold"))
               }
             )
#plot
h3 = Heatmap(
            df_order[, 10],
            show_column_names = TRUE,
            cluster_columns = F,
            col = viridisLite::viridis(100),
            name = "Average\nmapped length",
            column_names_rot = 45,
            rect_gp = gpar(col = "black", lwd = 1),
            border_gp = gpar(col = "black", lty = 1),
            cluster_rows = FALSE,
            cell_fun = function(j, i, x, y, w, h, col) {
              grid.text(df[, 10], x, y, gp = gpar(col = "white", fontface = "bold"))
            }
          )


pdf(file = file.path(xargs$output),   # The directory you want to save the file in
    width = 14, # The width of the plot in inches
    height = 10)

draw( h1 + h2 + h3,
      # column_title = "Note, colnames may be misleading, see STAR manual for definitions",
      padding = unit(c(20, 10, 2, 10), "mm"))

dev.off()

qs::qsave(df_order, xargs$dataframe)

