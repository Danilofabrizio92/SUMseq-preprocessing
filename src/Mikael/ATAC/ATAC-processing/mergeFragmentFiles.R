###########################
## chromap concatination ##
###########################

library(data.table)
library(parallel)

dir <- # bcl-convert output directory
    cores <- 12

## your sample sheet
samples <- read.csv(paste0(dir,"fastq/Reports/fastq_list.csv"), header = T)
samples <- as.character(samples$RGSM)

fragsAll <- mclapply(samples, function(x) {
    fragFile <- paste0(dir,x,'/fragments.chromap.bed') # note, i'm assuming the fragment files are in the same base dir as bcl-convert output
    frags <- fread(fragFile)
    frags$V4 <- paste0(frags$V4,"-",x)
    return(frags)
}, mc.cores = cores)
names(fragsAll) <- samples

fragsAll <- do.call(rbind, fragsAll)
fwrite(fragsAll, paste0(dir, "chromapCombined.bed"), quote = F, row.names = F, col.names = F, sep = "\t")