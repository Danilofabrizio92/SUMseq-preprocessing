#!/usr/local/bin/Rscript

library(Matrix)
library(ggplot2)
library(dplyr)
library(DropletUtils)
library(BiocParallel)
library(pbmcapply)
library(patchwork)
library(argparse)
library(qs)
library(rhdf5)


parser <- ArgumentParser(description= 'Kneeplot creation')
parser$add_argument('--sampleNames', '-s', help= 'Samples names', nargs = "+",  required= TRUE)
parser$add_argument('--features', '-f', help= 'STARsolo output features file', nargs = "+",  required= TRUE) 
parser$add_argument('--barcode', '-b', help= 'STARsolo output barcodes file', nargs = "+",  required= TRUE) 
parser$add_argument('--matrix', '-m', help= 'STARsolo output matrix file', nargs = "+",  required= TRUE) 
parser$add_argument('--output', '-p', help= 'Plot', nargs= 1, required= TRUE) 
parser$add_argument('--dataframe', '-d', help= 'Dataframe', nargs= 1, required= TRUE) 
parser$add_argument('--cores', '-c', help= 'Cores to use', nargs= 1, required= TRUE)
parser$add_argument('--list', '-l', help= 'List of matrices for all samples', nargs= 1, required= TRUE) 


xargs <- list()
xargs <- parser$parse_args()


# xargs <- list()
# xargs$sampleNames <- c("CD34_cond1_t10_HLI",
#  "CD34_cond1_t10_HLII",
# "CD34_cond1_t14_HLI",
# "CD34_cond1_t14_HLII")

# xargs$features <-  c("/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t10_HLI/Solo.out/GeneFull/raw/features.tsv",  
#                      "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t10_HLII/Solo.out/GeneFull/raw/features.tsv", 
#                      "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t14_HLI/Solo.out/GeneFull/raw/features.tsv", 
#                      "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t14_HLII/Solo.out/GeneFull/raw/features.tsv")

# xargs$barcode <-  c("/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t10_HLI/Solo.out/GeneFull/raw/barcodes.tsv",  
#                      "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t10_HLII/Solo.out/GeneFull/raw/barcodes.tsv", 
#                      "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t14_HLI/Solo.out/GeneFull/raw/barcodes.tsv", 
#                      "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t14_HLII/Solo.out/GeneFull/raw/barcodes.tsv")

# xargs$matrix <-  c("/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t10_HLI/Solo.out/GeneFull/raw/matrix.mtx",  
#                     "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t10_HLII/Solo.out/GeneFull/raw/matrix.mtx", 
#                     "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t14_HLI/Solo.out/GeneFull/raw/matrix.mtx", 
#                     "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/3.STAR/CD34_cond1_t14_HLII/Solo.out/GeneFull/raw/matrix.mtx")
# xargs$output <- "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/QC/kneeplot/kneeplot.pdf"
# xargs$dataframe <- "/g/scb/zaugg/zaugg_shared/data/SUM-seq_example_dir/test_run/output/RNA/QC/kneeplot/merged_dataframe.qs"

# xargs$cores <- 5
  

# Function to read matrix and determine knee/inflection
processSample = function(i, xargs) {
  
  # Wrap the code in tryCatch to handle errors
  result <- tryCatch({
    # read matrix
    mtx = readMM(xargs$matrix[i])
    
    # assign col/rownames
    rownames(mtx) = read.table(xargs$features[i])$V2
    colnames(mtx) = read.table(xargs$barcode[i])$V1
    
    # determine knee/inflection with barcode ranks
    brd_ranks_mtx = barcodeRanks(mtx, BPPARAM = MulticoreParam(workers = xargs$cores))
    brd_ranks_mtx_rd = brd_ranks_mtx[brd_ranks_mtx$total > 0,]
    brd_ranks_mtx_rd$class_brd_ranks = "not cell"
    infl = metadata(brd_ranks_mtx_rd)$inflection
    brd_ranks_mtx_rd$class_brd_ranks[brd_ranks_mtx_rd$total > infl] = "cell"
    
    # determine knee/inflection with empty drops
    e_drops_mtx = emptyDrops(mtx, BPPARAM = MulticoreParam(workers = xargs$cores))
    e_drops_mtx_rd = e_drops_mtx[e_drops_mtx$Total > 0,]
    e_drops_mtx_rd$class_e_drop = "not cell"
    e_drops_mtx_rd$class_e_drop[e_drops_mtx_rd$FDR <= 0.01] = "cell"
    
    # Join both in one
    mtx_joint <- cbind(brd_ranks_mtx_rd, e_drops_mtx_rd)
    
    r = colSums(mtx != 0)
    mtx_joint$feature = NA
    mtx_joint$feature = r[match(rownames(mtx_joint), names(r))]
    
    return(list(matrix = mtx, cell_ranks = mtx_joint))
  }, error = function(e) {
    # Handle the error by returning NULL
    cat(paste("Error processing sample ", i, ": ", conditionMessage(e), "\n"))
    return(NULL)
  })
  
  return(result)
}

# Process samples using pbmclapply
processed_matrix = lapply(1:length(xargs$sampleNames), function(i) processSample(i, xargs))

modify_rownames <- function(matrix_list) {
  # Get the names of the matrices
  matrix_names <- names(matrix_list)
  
  # Check if the names are available
  if (is.null(matrix_names)) {
    stop("Matrix names are not provided. Please assign names to the list elements.")
  }
  
  # Iterate through the list of matrices
  for (i in seq_along(matrix_list)) {
    # Extract the current matrix and its name
    current_matrix <- matrix_list[[i]]
    current_name <- matrix_names[i]
    
    # Combine the matrix name with each row name
    new_rownames <- paste0( "_", current_name, "_", rownames(current_matrix))
    
    # Assign the new row names to the matrix
    rownames(current_matrix) <- new_rownames
    
    # Update the matrix in the list
    matrix_list[[i]] <- current_matrix
  }
  
  return(matrix_list)
}


# Convert matrix list to a single named list
matrix = lapply(processed_matrix, function(x) {
  if ("matrix" %in% names(x)) {
    return(x$matrix)
  } else {
    # Handle the case where 'matrix' field is not present
    return(NULL)  # You can choose an appropriate value or handle it differently
  }
})

# Name the matrices
names(matrix) = xargs$sampleNames

# Filter out NULL elements
matrix = matrix[!sapply(matrix, is.null)]

#Modify rownames
matrix_rn  <-  modify_rownames(matrix)


matrix_class = lapply(processed_matrix, function(x) {
  if ("cell_ranks" %in% names(x)) {
    return(x$cell_ranks)
  } else {
    # Handle the case where 'matrix' field is not present
    return(NULL)  # You can choose an appropriate value or handle it differently
  }
})

# Name the matrices
names(matrix_class) = xargs$sampleNames

qs::qsave(matrix_class, xargs$list)

# Save the unsuccesfull sample names and Filter out NULL elements
keep_names <- names(matrix_class[sapply(matrix_class, is.null)])

matrix_class = matrix_class[!sapply(matrix_class, is.null)]

#Modify rownames
matrix_class_rn  <-  modify_rownames(matrix_class)

# Create one dataframe from multiple dataframes
df = do.call(rbind,matrix_class_rn)

inflection = mean(unlist(lapply(matrix_class_rn, function(x) metadata(x)$inflection)))
knee <- mean(unlist(lapply(matrix_class_rn, function(x) metadata(x)$knee)))

create_plots <- function(df, inflection, knee) { 
  
  names_with_null <- names(processed_matrix[sapply(processed_matrix, is.null)])
  
  p1 <-
    data.frame(df) %>%
    dplyr::arrange(desc(total)) %>%
    dplyr::mutate(rank = 1:nrow(df)) %>%
    ggplot(aes(rank,as.numeric(total), color = class_brd_ranks)) + geom_point(size = .1) +
    theme_linedraw() +
    scale_color_manual(values = c("not cell" = "grey88", "cell" = "forestgreen"), name = "Classification") +
    geom_hline(yintercept = inflection, linetype = "dashed", color = "#7a1f23") +
    geom_hline(yintercept = knee , linetype = "dashed", color = "black") +
    guides(colour = guide_legend(override.aes = list(size=3))) +
    scale_x_log10() + scale_y_log10() +
    xlab("log10(rank)") + ylab("log10(UMI/cell)") +
    theme(legend.position = c(0.2, 0.25),
          legend.background = element_rect(fill = "white", color = "black")) +
    labs(title = "Barcode rank detection")
  
  p2 <- 
    data.frame(df) %>%
    dplyr::arrange(desc(feature)) %>%
    dplyr::mutate(rank = 1:nrow(df)) %>%
    ggplot(aes(rank,feature, color = class_e_drop)) + geom_point(size = .1) +
    theme_linedraw() +
    scale_color_manual(values = c("not cell" = "grey88", "cell" = "forestgreen"), name = "Classification") +
    guides(colour = guide_legend(override.aes = list(size=4))) +
    scale_x_log10() + scale_y_log10() +
    geom_hline(yintercept = inflection, linetype = "dashed", color = "#7a1f23") +
    geom_hline(yintercept = knee , linetype = "dashed", color = "black") +
    annotate("text", x = Inf, y = inflection, label = sprintf("Inflection: %.2f", inflection), hjust = 0, vjust = -0.5, color = "#7a1f23") +
    annotate("text", x = Inf, y = knee, label = sprintf("Knee: %.2f", knee), hjust = 0, vjust = -0.5, color = "black") +
    xlab("log10(rank)") + ylab("log10(Features/cell)") +
    theme(
      legend.position = c(0.2, 0.25),
      legend.background = element_rect(fill = "white", color = "black")) +
    labs(title = "Empty droplet detection")
  
  return(list(p1 = p1, p2 = p2))
  
}


plot_list <- create_plots(df, inflection, knee)


pdf(file = file.path(xargs$output), width = 8, height = 4)

# Page 1
plot(plot_list$p1 + plot_list$p2)

# Check if there are entries in keep_names
if (length(keep_names) > 0) {
  # Page 2
  plot(c(0, 1), c(0, 1), ann = FALSE, bty = 'n', type = 'n', xaxt = 'n', yaxt = 'n')

  # Initialize an empty message variable
  combined_message <- ""

  # Loop through each entry in keep_names and accumulate the messages
  for (n in 1:length(keep_names)) {
    message = paste0("Error: Unable to calculate inflection point for sample ", keep_names[n], "\n"
                   )#  ". Sample excluded from knee plots.\n"
    combined_message <- paste0(combined_message, message)
  }

  # Print the accumulated messages on the second page
  text(x = 0.5, y = 0.5, combined_message, cex = 0.3, col = "red")
}

# Close the PDF file
dev.off()

# Print the accumulated messages only if there are entries in keep_names
if (length(keep_names) > 0) {
  cat(combined_message)
}

qs::qsave(df, xargs$dataframe)