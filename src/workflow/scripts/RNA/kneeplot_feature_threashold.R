
# filter
brOutFilt = lapply(matrix_class, function(x) {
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
