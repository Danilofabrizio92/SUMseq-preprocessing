## Parse STAR outputs
library(ComplexHeatmap)
library(RColorBrewer)
library(draw)
library(reshape2)


dir <- file.path("/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR")
samples=read.table("/g/scb/zaugg/pefstath/SUMseq/src/workflow/example/input/metadata/RNA_samplesheet.txt", header = FALSE)


# create an empty list to store STAR logs
starLog <- list()

# iterate over the samples' unique IDs
for(sample in samples$uniqueID) {
  tryCatch({
    # read the STAR output file for the current sample
    l <- read.table(paste0(dir,sample,"/Log.final.out"), sep = "\t", fill = TRUE)
    # extract the relevant metrics and store them in a data frame
    l <- data.frame(metric = sub(":", "",sub(" \\|", "", stringr::str_trim(stringr::str_trim(l$V1, "left"), "right"))),
                    value = l$V2)
    # select the metrics we want to keep
    l <- l[c(5,8,9,10:21,23:26,28:33,35:36),]
    # add the sample ID to the data frame
    l$id <- sub("_NNN.*","",sample)
    # add the data frame to the list of STAR logs
    starLog[[sample]] <- l
  }, error=function(e){})
}

# convert the list of data frames to a single data frame
starMetrics <- do.call(rbind, starLog)
# clean up the value column by removing "%" symbols and converting to numeric
starMetrics$value <- sub("%","",starMetrics$value)
starMetrics$value <- as.numeric(starMetrics$value)

# create an empty list to store mapping statistics
mappingStats <- list()

# iterate over the samples' unique IDs
for(sample in samples$uniqueID) {
  tryCatch({
    # read the mapping statistics file for the current sample
    m <- read.csv(paste0(dir,sample, "/Solo.out/GeneFull/Summary.csv"), header = F, row.names = 1)
    # rename the column to "pct"
    colnames(m) <- "pct"
    # add the sample ID to the data frame
    m$id <- sub("_NNN.*","",sample)
    # add the data frame to the list of mapping statistics
    mappingStats[[sample]] <- m
  }, error=function(e){})
}

# convert the list of data frames to a single data frame
mapStats <- data.frame(Pct.read.with.valid.barcodes = unlist(lapply(mappingStats, function(x) x["Reads With Valid Barcodes","pct"])),
                       Pct.Reads.uniquely.mapped.genome = unlist(lapply(mappingStats, function(x) x["Reads Mapped to Genome: Unique","pct"])),
                       Pct.Reads.mapped.to.transcritome = unlist(lapply(mappingStats, function(x) x["Reads Mapped to GeneFull: Unique GeneFull","pct"])),
                       Sequencing.saturation = unlist(lapply(mappingStats, function(x) x["Sequencing Saturation","pct"])),
                       id = unlist(lapply(mappingStats, function(x) x["Sequencing Saturation","id"])))
# convert from wide to long format
mapStats <- melt(mapStats)
# reorder the columns
mapStats <- mapStats[,c(2:3,1)]
# rename the columns
colnames(mapStats) <- colnames(starMetrics)

# combine the STAR metrics and mapping statistics data frames
starMetrics <- rbind(starMetrics,mapStats)

# create a vector of the metrics to plot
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


# heatmap
draw(Heatmap(d[,1:2], show_column_names = T,
             cluster_columns = F,
             name = "# of reads",
             col = viridis(100),
             column_names_rot = 45,
             rect_gp = gpar(col = "black", lwd = 1),
             border_gp = gpar(col = "black", lty = 1),
             cell_fun = function(j, i, x, y, w, h, col) {
               grid.text(round(d[,1:2][i, j],1), x, y, gp = gpar(col = "white"))}),
     padding = unit(c(20, 10, 2, 10), "mm"))


h2 <- Heatmap(d[,c(3:4,8:9)], show_column_names = T,
              cluster_columns = F,
              col = viridis(100),
              # col = circlize::colorRamp2(c(0, 100), c("white", "#9A4A06")),
              name = "% reads",
              column_names_rot = 45,
              rect_gp = gpar(col = "black", lwd = 1),
              border_gp = gpar(col = "black", lty = 1),
              cell_fun = function(j, i, x, y, w, h, col) {
                grid.text(d[,c(3:4,8:9)][i, j], x, y, gp = gpar(col = "white"))})

h3 <- Heatmap(d[,5:7], show_column_names = T,
              cluster_columns = F,
              # right_annotation = row_ha,
              col = viridis(100),
              # col = circlize::colorRamp2(c(0, 100), c("white", "#9A4A06")),
              name = "% reads",
              column_names_rot = 45,
              rect_gp = gpar(col = "black", lwd = 1),
              border_gp = gpar(col = "black", lty = 1),
              cell_fun = function(j, i, x, y, w, h, col) {
                grid.text(d[,5:7][i, j], x, y, gp = gpar(col = "white"))})

draw(h2 + h3,
     # column_title = "Note, colnames may be misleading, see STAR manual for definitions",
     padding = unit(c(20, 10, 2, 10), "mm"))

----------------------- updated version ------------------------

# Load required libraries
library(tidyverse)
library(doParallel)
library(furrr)
library(stringr)

# Set up parallel processing
num_cores <- 4
cl <- makeCluster(num_cores)
registerDoParallel(cl)

# Define functions for processing log files and mapping stats
processLog <- function(file_path) {
  l <- read.table(file_path, sep = "\t", fill = TRUE)
  l <- data.frame(metric = sub(":", "", sub(" \\|", "", stringr::str_trim(stringr::str_trim(l$V1, "left"), "right"))),
                  value = l$V2)
  l <- l[c(5, 8, 9, 10:21, 23:26, 28:33, 35:36), ]
  l$id <- sub("_NNN.*", "", file_path)
  return(l)
}

processMappingStats <- function(sample, dir) {
  file_path <- file.path(dir, sample, "/Solo.out/GeneFull/Summary.csv")
  if (file.exists(file_path)) {
    m <- read.csv(file_path, header = FALSE, row.names = 1)
    colnames(m) <- "pct"
    m$id <- sub("_NNN.*", "", sample)
    return(m)
  } else {
    return(NULL)
  }
}

# Process log files in parallel
dir <- "/scratch/pefstath/BM_Atlas/STARsolo/230708_VH00558_369_AAAWL7GHV/"
samplesheet <- "/scratch/pefstath/BM_Atlas/fastq_dir/230708_VH00558_369_AAAWL7GHV/sampleSheet.txt"
samples <- read.table(samplesheet, header = FALSE)
samples$uniqueID <- paste0(samples$V1, "_", samples$V2)

plan(multisession, workers = num_cores)

starLog <- foreach(sample = samples$uniqueID, .combine = rbind) %dopar% {
  file_path <- file.path(dir, sample, "/Log.final.out")
  if (file.exists(file_path)) {
    processLog(file_path)
  } else {
    NULL
  }
}

# Process mapping stats in parallel
mappingStats <- foreach(sample = samples$uniqueID, .combine = list) %dopar% {
  processMappingStats(sample, dir)
}

stopCluster(cl)

# Combine and transform the data
starMetrics <- starLog %>%
  bind_rows() %>%
  mutate(value = as.numeric(sub("%", "", value)))