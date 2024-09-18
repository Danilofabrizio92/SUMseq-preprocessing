Bootstrap: docker
FROM: bioconductor/bioconductor_docker

%labels
  Version v1.4

%help
  Singularity image for the SUMseq pipeline (R + all packages)


%post
  
  # Stuff needed for ArchR
  R --slave -e "install.packages(c('devtools', 'Cairo', 'rhandsontable', 'shinythemes', 'harmony'))"
  
  R --slave -e "devtools::install_github('GreenleafLab/ArchR', ref='master', repos = BiocManager::repositories())"

  R --slave -e "install.packages(c('argparse', 'rhdf5', 'futile.logger', 'tidyverse', 'reshape2', 'scales', 'qs'))"  
  R --slave -e "BiocManager::install(c('GenomicAlignments', 'GenomicFeatures', 'org.Hs.eg.db', 'BSgenome.Hsapiens.NCBI.T2T.CHM13v2.0', 'BSgenome.Hsapiens.UCSC.hg38'))"
  R --slave -e "BiocManager::install(c('TxDb.Mmusculus.UCSC.mm39.refGene', 'TxDb.Mmusculus.UCSC.mm10.knownGene', 'org.Mm.eg.db', 'BSgenome.Mmusculus.UCSC.mm39', 'BSgenome.Mmusculus.UCSC.mm10'))"

  
  # Kneeplot script
  R --slave -e "BiocManager::install(c('DropletUtils', 'BiocParallel', 'ComplexHeatmap'))"
  R --slave -e "install.packages(c('Matrix', 'pbmcapply', 'patchwork', 'RColorBrewer', 'draw' ))"  

  # Create Seurat Object script
  #R --slave -e "remotes::install_version("Seurat", "4.4.0", repos = c("https://satijalab.r-universe.dev", getOption("repos")))"
  R --slave -e "remotes::install_version('Seurat', '4.4.0', repos = c('https://satijalab.r-universe.dev', getOption('repos')))"
  #R --slave -e "install.packages('Seurat', version = '4.0.4')"
  R --slave -e "install.packages('scCustomize')"


  # R --slave -e "BiocManager::install(c('DESeq2', 'GenomicRanges', 'DiffBind', 'ChIPseeker', 'org.Hs.eg.db', 'org.Mm.eg.db', 'TxDb.Hsapiens.UCSC.hg19.knownGene', 'TxDb.Hsapiens.UCSC.hg38.knownGene', 'BSgenome.Hsapiens.UCSC.hg19', 'BSgenome.Hsapiens.UCSC.hg38', 'TxDb.Mmusculus.UCSC.mm10.knownGene',
  #                                       'TxDb.Mmusculus.UCSC.mm9.knownGene', 'BSgenome.Mmusculus.UCSC.mm9', 'BSgenome.Mmusculus.UCSC.mm10'))"
