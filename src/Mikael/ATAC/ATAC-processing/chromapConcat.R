###########################
## chromap concatination ##
###########################

library(data.table)
library(parallel)

message_parallel <- function(...){
  system(sprintf('echo "%s"', paste0(..., collapse="")))
}

## dir with your snakemake output
dir <- "/scratch/marttine/macrophageNeuron/ATAC/"
cores <- 48

## your sample sheet
samplesAll <- read.csv(paste0(dir,"fastq/Reports/fastq_list.csv"), header = T)
samplesAll <- unique(as.character(samplesAll$RGSM))

## split by experiment
for(i in c("Macrophages","Neurons")){

  samples <- samplesAll[grepl(i, samplesAll)]

  fragsAll <- mclapply(samples, function(x) {
    fragFile <- paste0(dir,x,'/fragments.chromap.bed')
    frags <- fread(fragFile)
    message_parallel(print(x))
    message_parallel(print(head(frags,2)))
    frags$V4 <- paste0(frags$V4,"-",x)
    return(frags)}, mc.cores = cores)

  names(fragsAll) <- samples

  fragsAll <- do.call(rbind,fragsAll)
  fwrite(fragsAll, paste0(dir,"chromapCombined_",i,".bed"), quote = F, row.names = F, col.names = F, sep = "\t")
}


# bash
sort --parallel 8 -k 1,1 -k2,2n -o chromapCombined_Macrophages.sorted.bed chromapCombined_Macrophages.bed;
bgzip -@ 8 chromapCombined_Macrophages.sorted.bed;
tabix -p bed chromapCombined_Macrophages.sorted.bed.gz;
sort --parallel 8 -k 1,1 -k2,2n -o chromapCombined_Neurons.sorted.bed chromapCombined_Neurons.bed;
bgzip -@ 8 chromapCombined_Neurons.sorted.bed;
tabix -p bed chromapCombined_Neurons.sorted.bed.gz
