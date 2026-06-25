#!/usr/local/bin/Rscript

library(Seurat)
library(scCustomize)
library(qs)
library(argparse)

parser <- ArgumentParser(description= 'Seurat merged object generation')
parser$add_argument('--sampleNames', '-s', help= 'Samples names', nargs = "+",  required= TRUE)
parser$add_argument('--features', '-f', help= 'STARsolo output features file', nargs = "+",  required= TRUE) 
parser$add_argument('--barcode', '-b', help= 'STARsolo output barcodes file', nargs = "+",  required= TRUE) 
parser$add_argument('--matrix', '-m', help= 'STARsolo output matrix file', nargs = "+",  required= TRUE)
parser$add_argument('--STARDir', '-d', help= 'STARsolo directory', nargs = "+", required= TRUE)
parser$add_argument('--output', '-p', help= 'output', nargs= 1, required= TRUE) 
parser$add_argument('--cores', '-c', help= 'Cores to use', nargs= 1, required= TRUE)


xargs <- list()
xargs <- parser$parse_args()

# Save xargs object to disk for easier debugging in R
saveRDS(xargs, paste0(dirname(xargs$output), "/xargs.rds")) # qs::qsave(xargs, paste0(dirname(xargs$output), "/xargs.qs"))


results_list <- list()

ReadSTARsoloForDirectories <- function(xargs) {
  # Read the sample sheet
  
  # Loop through each directory in the list and call ReadSTARsolo
  for (sample_name in xargs$sampleNames) {
    STARDir <- file.path(xargs$STARDir, sample_name, "Solo.out/GeneFull/raw")
    result <- Seurat::ReadSTARsolo(STARDir)
    seurat_obj <- Seurat::CreateSeuratObject(counts = result)
    seurat_obj_rn <- Seurat::RenameCells(seurat_obj, add.cell.id = sample_name)
    results_list[[sample_name]] <- seurat_obj_rn
  }
  
  # Return the list of results
  return(results_list)
}


# Concatenate all dgCMatrix objects into one Seurat object


seurat_obj_list_rn <- ReadSTARsoloForDirectories(xargs)

seurat_obj_mrg <- scCustomize::Merge_Seurat_List(
  seurat_obj_list_rn, #seurat_obj_list
  add.cell.ids = NULL,
  merge.data = TRUE,
  project = "MegredSeuratProject"
)

saveRDS(seurat_obj_mrg, xargs$output) # qs::qsave(seurat_obj_mrg, xargs$output)



