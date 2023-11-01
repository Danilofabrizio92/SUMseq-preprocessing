
library(Matrix)
library(ggplot2)
library(DropletUtils)
library(pbmcapply)
library(patchwork)
library(BiocParallel)


dir <-"/scratch/marttine/bmatlas_RNA/"
#dir <- "/scratch/carnold/BM_Atlas/STARsolo/230708_VH00558_369_AAAWL7GHV/" I don't have access here. 


# samples
samples=read.table("/scratch/pefstath/BM_Atlas/fastq_dir/230708_VH00558_369_AAAWL7GHV/sampleSheet.txt", header = FALSE)

samples$uniqueID <- paste0(samples$V1,"_",samples$V2)
samples<-samples$uniqueID
samples<- samples[-c(12,9,10,4,2,1)] 
#removed the samples for which an inflection point coudn't be calculated

#hBM_rare_HLI
#hBM_Alive_HLI
#hBM_Alive_HLII
#hBM_rare_DIGI
#hBM_Alive_DIGII
#hBM_Alive_DIGI


# read in matrix
matrix = pbmclapply(samples, function(i) {
  # read matrix
  mtx = readMM(paste0(dir,i,"/Solo.out/GeneFull/raw/matrix.mtx.gz"))

  # assign col/rownames
  rownames(mtx) = read.table(paste0(dir,i,"/Solo.out/GeneFull/raw/features.tsv.gz"))$V2
  colnames(mtx) = read.table(paste0(dir,i,"/Solo.out/GeneFull/raw/barcodes.tsv.gz"))$V1

  #matrix[[i]] = mtx
  return(mtx)
},mc.cores = length(samples))
names(matrix) = samples


# determine knee/inflection
brOut = pbmclapply(matrix, function(x) {barcodeRanks(x, BPPARAM = MulticoreParam(workers = 2))}, mc.cores = 32)
names(brOut) = samples

# cell classification by inflection
brOut = lapply(brOut, function(x) {
  # remove 0 count cases to make smaller df
  t = x[x$total > 0,]

  # classify cells by inflection point
  t$class = "not cell"
  infl = metadata(t)$inflection
  t$class[t$total > infl] = "cell"

  return(t)
})



# feature counting
for(i in samples){
 e = brOut[[i]]

 r = colSums(matrix[[i]] != 0)
 e$feature = NA
 e$feature = r[match(rownames(e), names(r))]

 brOut[[i]] = e
}

 # Define the output PDF file path

#pltdir = "~/Documents/EMBL-PhD/AML/Cell_plots/tests4"
#output_pdf <- "/Users/pefstath/Documents/EMBL-PhD/AML/Cell_plots/tests4/combined.pdf"

pltdir = "/g/scb/zaugg/zaugg_shared/data/BM_atlas/QC_cell_non_cell"
output_pdf <- "/g/scb/zaugg/zaugg_shared/data/BM_atlas/QC_cell_non_cell/combined.pdf"

create_violin_plot <- function(data_list, pltdir) {
    if (!dir.exists(pltdir)) {
        dir.create(pltdir)
    }
    plots <- list()
    
    for (i in names(data_list)) {
        
        subtitle <- gsub("_NN.*", "", i)
        
        data <- as.data.frame(data_list[[i]])
        total_sum <- sum(data$total)
        cells_sum <- sum(data$total[data$class == 'cell'])
        non_cells_sum <- sum(data$total[data$class == 'not cell'])
        percentage_sum <- round((cells_sum / total_sum) * 100, 1)
        percentage_cells_sum <- round((cells_sum / total_sum) * 100, 1)
        percentage_non_cells_sum <- round((non_cells_sum / total_sum) * 100, 1)
        
        total_cells <- length(data$class)
        cells <- length(data$class[data$class == 'cell'])
        non_cells <- length(data$class[data$class == 'not cell'])
        percentage_cells <- round((cells / total_cells) * 100, 1)
        percentage_non_cells <- round((non_cells / total_cells) * 100, 1)
        
        # Create a data frame with percentages
        plot_df <- data.frame(
            Class = c("cells", "not cells"),
            Cells = c(percentage_cells, percentage_non_cells),
            UMIs = c(percentage_cells_sum, percentage_non_cells_sum)
        )
        
        # Reshape data
        df_long <- pivot_longer(plot_df, cols = c(Cells, UMIs), names_to = "Variable", values_to = "Value")
        
        # Create a stacked bar plot
        plot_barplot <- ggplot(df_long, aes(x = Variable, y = Value, fill = Class)) +
            geom_bar(stat = "identity", alpha = 0.5) +
            labs(x = " ", y = "nReads", title = "Barplots of %UMIs and %Cells for RNA",
                 caption = paste("Total:", total_cells, ",", "Cells:", cells, ",", "Not Cells:", non_cells)) +
            labs(fill = " ") +
            ylab("%") +
            geom_text(aes(label = Value, y = Value), vjust = -0.2, size = 4) +
            theme_bw()
        
        plot_violin <- ggplot(data, aes(x = class, y = total, fill = class, color = class)) +
            geom_violin(alpha = 0.3) +
            geom_point(position = position_jitter(seed = 1, width = 0.2), size = 0.3) +
            labs(x = " ", y = "nUMIs", title = "Violin Plot of nUMIs for RNA",
                 caption = paste("Sample:", subtitle)) +
            annotate("text", x = 1.4, y = max(data$total),
                     label = paste("nUMIs =", total_sum), hjust = 0) +
            annotate("text", x = 1.4, y = 0.95 * max(data$total),
                     label = paste("nUMIs Cells =", cells_sum), hjust = 0) +
            annotate("text", x = 1.4, y = 0.90 * max(data$total),
                     label = paste("nUMIs Non-cells =", non_cells_sum), hjust = 0) +
            annotate("text", x = 1.4, y = 0.85 * max(data$total),
                     label = paste("% of cell UMIs =", percentage_sum), hjust = 0) + theme_bw()
        
        combined_plot <- grid.arrange(plot_violin, plot_barplot, ncol = 2)
        plots[[i]] <- combined_plot
        
        pdf_path <- file.path(pltdir, paste("plot_class_violin", i, ".pdf", sep = ""))
        
        ggsave(pdf_path, combined_plot, width = 12, height = 4)  # Adjust width as needed
        
        print(paste("Saved:", pdf_path))
    }
    
    return(plots)
}

# Save all the plots in a single PDF file
pdf(output_pdf, width = 14, height = 10)  # Set the dimensions as needed

plots <- create_violin_plot(brOut, pltdir)

for (i in seq_along(plots)) {
    print(plots[[i]])
}

dev.off()

print(paste("Saved combined plots:", output_pdf))



ggplot(data, aes( x = value, color = gene)) + geom_density()

######
pltdir = "/g/scb/zaugg/zaugg_shared/data/BM_atlas/QC_cell_non_cell/test02"

create_density_plot <- function(data_list) {
    if (!dir.exists(pltdir)) {
        dir.create(pltdir)
    }
   df_list <- list()
for (i in names(data_list)) {
        
        subtitle <- gsub("_NN.*", "", i)
        
data <- as.data.frame(data_list[[i]])
        total_sum <- sum(data$total)
        cells_sum <- sum(data$total[data$class == 'cell'])
        non_cells_sum <- sum(data$total[data$class == 'not cell'])
        percentage_cells_sum <- round((cells_sum / total_sum) * 100, 1)
        percentage_non_cells_sum <- round((non_cells_sum / total_sum) * 100, 1)
        
        total_cells <- length(data$class)
        cells <- length(data$class[data$class == 'cell'])
        non_cells <- length(data$class[data$class == 'not cell'])
        percentage_cells <- round((cells / total_cells) * 100, 1)
        percentage_non_cells <- round((non_cells / total_cells) * 100, 1)
        
        df_list[i] <- data.frame(
            Total_UMIs <- total_sum,
            Cell_UMIs <- cells_sum,
            Non_Cell_UMIs <- non_cells_sum)
        }
        
        
  }
  
  
  
  
create_density_plot <- function(data_list, pltdir) {
    if (!dir.exists(pltdir)) {
        dir.create(pltdir)
    }
    
    df_list <- list()
    
    for (i in names(data_list)) {
        subtitle <- gsub("_NN.*", "", i)
        
        data <- as.data.frame(data_list[[i]])
        total_sum <- sum(data$total)
        cells_sum <- sum(data$total[data$class == 'cell'])
        non_cells_sum <- sum(data$total[data$class == 'not cell'])
        
        percentage_cells_sum <- round((cells_sum / total_sum) * 100, 1)
        percentage_non_cells_sum <- round((non_cells_sum / total_sum) * 100, 1)
        
        total_cells <- length(data$class)
        cells <- length(data$class[data$class == 'cell'])
        non_cells <- length(data$class[data$class == 'not cell'])
        
        percentage_cells <- round((cells / total_cells) * 100, 1)
        percentage_non_cells <- round((non_cells / total_cells) * 100, 1)
        
        df_list[[subtitle]] <- data.frame(
            Sample = subtitle,
            Total_UMIs = total_sum,
            Cell_UMIs = cells_sum,
            Non_Cell_UMIs = non_cells_sum,
            Total = total_cells,
            Cells = cells,
            Non_Cells = non_cells
        )
        
        
    }
    
    # Assuming you want to return the list of dataframes
    return(df_list)
}

df <- create_density_plot(brOut, pltdir)

combined_df <- do.call(rbind, df)

# Create the density plot

# version 1 
grid.arrange(
  ggplot(combined_df, aes(x = Sample)) +
    geom_line(aes(y = Total_UMIs, group = 1, color = "Total UMI")) +
    geom_line(aes(y = Cell_UMIs, group = 1, color = "Cell UMI")) +
    geom_line(aes(y = Non_Cell_UMIs, group = 1, color = "Non-Cell UMI")) +
    labs(y = " ") +
    scale_color_manual(values = c("Total UMI" = "blue", "Cell UMI" = "green", "Non-Cell UMI" = "red")) +
    guides(color = guide_legend(title = "Legend")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), legend.position = "bottom") +
    ggtitle("UMIs of Cells and non Cells - RNA"),
    
  ggplot(combined_df, aes(x = Sample)) +
    geom_line(aes(y = Total, group = 1, color = "Total Events")) + 
    geom_line(aes(y = Cells, group = 1, color = "Cells")) +         
    geom_line(aes(y = Non_Cells, group = 1, color = "Non-Cells")) + 
    labs(y = " ") +
    scale_color_manual(values = c("Total Events" = "blue", "Cells" = "green", "Non-Cells" = "red")) +
    guides(color = guide_legend(title = "Legend")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), legend.position = "bottom") +
        ggtitle("Number of Cells and non Cells - RNA"),
    
    ncol=2
)

#version log 
grid.arrange(
  ggplot(combined_df, aes(x = Sample)) +
    geom_line(aes(y = log(Total_UMIs), group = 1, color = "Total UMI")) +
    geom_line(aes(y = log(Cell_UMIs), group = 1, color = "Cell UMI")) +
    geom_line(aes(y = log(Non_Cell_UMIs), group = 1, color = "Non-Cell UMI")) +
    labs(y = " ") +
    scale_color_manual(values = c("Total UMI" = "blue", "Cell UMI" = "green", "Non-Cell UMI" = "red")) +
    guides(color = guide_legend(title = "Legend")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), legend.position = "bottom") +
    ggtitle("UMIs of Cells and non Cells - RNA"),
    
  ggplot(combined_df, aes(x = Sample)) +
    geom_line(aes(y = log(Total), group = 1, color = "Total Events")) + 
    geom_line(aes(y = log(Cells), group = 1, color = "Cells")) +         
    geom_line(aes(y = log(Non_Cells), group = 1, color = "Non-Cells")) + 
    labs(y = " ") +
    scale_color_manual(values = c("Total Events" = "blue", "Cells" = "green", "Non-Cells" = "red")) +
    guides(color = guide_legend(title = "Legend")) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), legend.position = "bottom") +
        ggtitle("Number of Cells and non Cells - RNA"),

    
    ncol=2
)



