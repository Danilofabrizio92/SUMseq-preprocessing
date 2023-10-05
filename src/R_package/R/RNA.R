
processRNA <- function() {
    
    
    dir = "/scratch/marttine/macrophageNeuron/RNA/"
    pltdir = "/g/scb/zaugg/zaugg_shared/projects/midaseq/preprocessing/macrophageNeuron/macrophage/RNA/"
    
    # samples
    samples = unique(read.table("/g/scb/zaugg/zaugg_shared/projects/midaseq/preprocessing/macrophageNeuron/demuxSampleSheet_RNA.txt")$V1)
    samples = samples[grepl("Macrophages", samples)]
    
    # read in matrix
    matrix = pbmclapply(samples, function(i) {
        # read matrix
        mtx = readMM(paste0(dir,i,"/Solo.out/GeneFull_Ex50pAS/raw/matrix.mtx.gz"))
        
        # assign col/rownames
        rownames(mtx) = read.table(paste0(dir,i,"/Solo.out/GeneFull_Ex50pAS/raw/features.tsv.gz"))$V2
        colnames(mtx) = read.table(paste0(dir,i,"/Solo.out/GeneFull_Ex50pAS/raw/barcodes.tsv.gz"))$V1
        
        #matrix[[i]] = mtx
        return(mtx)
    },mc.cores = length(samples))
    names(matrix) = samples
    
    
    # determine knee/inflection
    brOut = pbmclapply(matrix, function(x) {barcodeRanks(x, BPPARAM = MulticoreParam(workers = 2))}, mc.cores = 4)
    #brOut = pbmclapply(matrix, function(x) {emptyDrops(x, BPPARAM = MulticoreParam(workers = 2))}, mc.cores = 16)
    names(brOut) = samples
    
    # cell classification by inflection
    brOut = lapply(brOut, function(x) {
        # remove 0 count cases to make smaller df
        t = x[x$total > 0,]
        #t = x[x$Total > 0,]
        
        # classify cells by inflection point
        t$class = "not cell"
        infl = metadata(t)$inflection
        t$class[t$total > infl] = "cell"
        #t$class[t$FDR < 0.05] = "cell"
        
        return(t)
    })
    
    # feature counting
    for(i in samples){
        e = brOut[[i]]
        
        r = colSums(matrix[[i]] != 0)
        e$feauture = NA
        e$feature = r[match(rownames(e), names(r))]
        
        brOut[[i]] = e
    }
    
    # make ranked umi df
    df = do.call(rbind,brOut)
    df = df[order(df$total,decreasing = T),,drop = F]
    df$rank <- 1:nrow(df)
    
    inflection = mean(unlist(lapply(brOut, function(x) metadata(x)$inflection)))
    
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
    
}
