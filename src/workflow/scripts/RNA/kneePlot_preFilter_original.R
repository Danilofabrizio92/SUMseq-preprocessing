library(Matrix)
library(ggplot2)
library(DropletUtils)
library(BiocParallel)
library(pbmcapply)
library(patchwork)
library(argparse)
library(qs)
library(rhdf5)


parser <- ArgumentParser(description= 'ArchR object creation')
parser$add_argument('--sampleNames', '-s', help= 'Samples names', nargs = "+",  required= TRUE)
parser$add_argument('--inputDir', '-i', help= 'STARsolo output directory', nargs = 1,  required= TRUE) #"/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/"
parser$add_argument('--outputDir', '-o', help= 'Output directory, Plots are stored here', nargs= 1, required= TRUE)
parser$add_argument('--log', '-l', help= 'Log file', nargs= 1, required= TRUE)
parser$add_argument('--method', '-m', help= 'Inflection determination method', nargs= 1, required= TRUE) #barcodeRanks, emptyDrops
parser$cores('--method', '-c', help= 'Cores to ', nargs= 1, required= TRUE) #barcodeRanks, emptyDrops

xargs <- list()

xargs <- parser$parse_args()

outdir <-dirname(xargs$outputDir)

setwd(outdir)

# Function to read matrix and determine knee/inflection
processSample = function(i, dir) {
  # read matrix
  mtx = readMM(paste0(dir, i, "/Solo.out/GeneFull/raw/matrix.mtx"))
  
  # assign col/rownames
  rownames(mtx) = read.table(paste0(dir, i, "/Solo.out/GeneFull/raw/features.tsv"))$V2
  colnames(mtx) = read.table(paste0(dir, i, "/Solo.out/GeneFull/raw/barcodes.tsv"))$V1
  
  # determine knee/inflection
  brOut = barcodeRanks(mtx, BPPARAM = MulticoreParam(workers = 2))
  brOut_reduced = brOut[brOut$total > 0,]
  brOut_reduced$class = "not cell"
  infl = metadata(brOut_reduced)$inflection
  brOut_reduced$class[brOut_reduced$total > infl] = "cell"
  
  
  r = colSums(mtx != 0)
  brOut_reduced$feature = NA
  brOut_reduced$feature = r[match(rownames(brOut_reduced), names(r))]
  
  
  return(list(matrix = mtx, Ranks = brOut, Class = brOut_reduced ))
  
}

  
# Process samples using pbmapply
results = pbmclapply(samples, function(i) processSample(i, dir), mc.cores = length(samples))

# Extract matrices and barcodeRanks from results list
#matrixList = lapply(results, function(x) x$matrix)
#brOutList = lapply(results, function(x) x$Ranks)

brOutListReduced = lapply(results, function(x) x$Class)
# Convert matrix list to a single named list
names(matrixList) = samples
names(brOutList) = samples


# make ranked umi df
df = do.call(rbind,brOutListReduced)
df = df[order(df$total,decreasing = T),,drop = F]
df$rank <- 1:nrow(df)

inflection = mean(unlist(lapply(brOutListReduced, function(x) metadata(x)$inflection)))
## ------------ corrected up to here --------------


p1 = ggplot(data.frame(df), aes(rank,as.numeric(total), color = class)) + geom_point(size = .1) +
  theme_linedraw() +
  scale_color_manual(values = c("not cell" = "grey88", "cell" = "forestgreen"), name = "Classification") +
  geom_hline(yintercept = inflection, linetype = "dashed", color = "#7a1f23") +
  guides(colour = guide_legend(override.aes = list(size=3))) +
  scale_x_log10() + scale_y_log10() +
  xlab("log10(rank)") + ylab("log10(UMI/cell)") +
  theme(legend.position = c(0.2, 0.25),
        legend.background = element_rect(fill = "white", color = "black"))


df = df[order(df$feature,decreasing = T),,drop = F]
df$rank = 1:nrow(df)

p2 = ggplot(data.frame(df), aes(rank,feature, color = class)) + geom_point(size = .1) +
          theme_linedraw() +
          scale_color_manual(values = c("not cell" = "grey88", "cell" = "forestgreen"), name = "Classification") +
          guides(colour = guide_legend(override.aes = list(size=3))) +
          scale_x_log10() + scale_y_log10() +
          geom_hline(yintercept = 150, linetype = "dashed", color = "red") +
          xlab("log10(rank)") + ylab("log10(Features/cell)") +
          theme(legend.position = c(0.2, 0.25),
                legend.background = element_rect(fill = "white", color = "black"))

# plot knee plot with coloring by edrops
png(paste0(pltdir,"kneeplot.png"), width = 1160, height = 580)
p1 + p2
dev.off()

# filter
brOutFilt = lapply(brOut, function(x) {
  return(x[x$feature > 150,])
})

# add sample information to cell name
for(i in samples) {
  keep = rownames(brOutFilt[[i]])
  matrix[[i]] = matrix[[i]][,keep]
  colnames(matrix[[i]]) = paste0(colnames(matrix[[i]]),"-",i)
}

mergeSparseMatrices <- function(mat1, mat2) {
  all.mat <- c(list(mat1), mat2)
  all.colnames <- all.rownames <- vector(
    mode = 'list',
    length = length(x = all.mat)
  )
  for (i in seq_along(along.with = all.mat)) {
    all.rownames[[i]] <- rownames(x = all.mat[[i]])
    all.colnames[[i]] <- colnames(x = all.mat[[i]])
  }
  stopifnot(all(duplicated(x = all.rownames)[2:length(x = all.rownames)]))

  new.mat <- do.call(what = cbind, args = all.mat)
  rownames(x = new.mat) <- make.unique(names = all.rownames[[1]])

  colnames(x = new.mat) <- make.unique(names = unlist(x = all.colnames))
  return(new.mat)
}

# merge matrices
mergedMatrix = mergeSparseMatrices(matrix[[1]], matrix[2:length(matrix)])

featureFreq = data.frame(count = rowSums(mergedMatrix != 0), row.names = rownames(mergedMatrix))

png(paste0(pltdir,"/featureFreq.png"), width = 1160, height = 420)
(ggplot(featureFreq, aes(count)) +
geom_histogram(bins = 300, fill = "#00262a") + theme_bw() +
scale_x_log10() + geom_vline(xintercept = 10, linetype = "dashed", color = "red") +
geom_vline(xintercept = 20, linetype = "dashed", color = "forestgreen") +
geom_vline(xintercept = 50, linetype = "dashed", color = "steelblue") +
xlab("# of cells with feature"))
dev.off()

# set feature cutoff (feature in N cells)
featCut = 20

# filter
keep = rownames(featureFreq[featureFreq$count >= featCut,,drop = F])

# export filtered matrix
filteredMatrix = mergedMatrix[keep,]

writeMM(filteredMatrix, paste0(pltdir,"matrix.mtx"))
write.table(colnames(filteredMatrix), paste0(pltdir,"barcodes.tsv"), sep = "\t", row.names = F, quote = F)
write.table(rownames(filteredMatrix), paste0(pltdir,"features.tsv"), sep = "\t", row.names = F, quote = F)

