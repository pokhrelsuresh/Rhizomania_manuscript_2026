# set directory
#setwd("C:/Users/suresh.pokhrel/OneDrive - USDA/Documents/RNAseq_Rhizomania/New_analysis/summary/6_differential_expression/")
setwd("C:/Users/suresh.pokhrel/OneDrive - USDA/Documents/RNAseq_Rhizomania/New_analysis/summary/6_differential_expression/")
setwd("C:/Users/spokhrel/Downloads/Rhizomania_manuscripts/resubmission_tophytopathology/bmc_plant_biology_submission/6_differential_expression/6_differential_expression")


# Read gene lists from files
DE_LL_13_12 <- readLines("L_Lf_13VSL_Lf_12_transcript_DE.txt")
DE_EL_13_12 <- readLines("E_Lf_13VSE_Lf_12_transcript_DE.txt")
DE_LR_13_12 <- readLines("L_Rt_13VSL_Rt_12_transcript_DE.txt")
DE_ER_13_12 <- readLines("E_Rt_13VSE_Rt_12_transcript_DE.txt")

# Combine your gene lists
all_gene_lists <- list(
  DE_LL_13_12 = DE_LL_13_12,
  DE_EL_13_12 = DE_EL_13_12,
  DE_LR_13_12 = DE_LR_13_12,
  DE_ER_13_12 = DE_ER_13_12
)

# Find all possible combinations of conditions
combinations <- list()

# Two-way combinations
for (i in 1:(length(all_gene_lists) - 1)) {
  for (j in (i + 1):length(all_gene_lists)) {
    combination_name <- paste(names(all_gene_lists)[i], names(all_gene_lists)[j], sep = "_")
    combination_genes <- intersect(all_gene_lists[[i]], all_gene_lists[[j]])
    combinations[[combination_name]] <- combination_genes
    # Save the combination to a file
    write.table(combination_genes, file = paste0(combination_name, ".txt"))
  }
}

# Three-way combinations
for (i in 1:(length(all_gene_lists) - 2)) {
  for (j in (i + 1):(length(all_gene_lists) - 1)) {
    for (k in (j + 1):length(all_gene_lists)) {
      combination_name <- paste(names(all_gene_lists)[i], names(all_gene_lists)[j], names(all_gene_lists)[k], sep = "_")
      # Find the union of the gene lists using Reduce and union
      combination_genes <- Reduce(intersect, list(all_gene_lists[[i]], all_gene_lists[[j]], all_gene_lists[[k]]))
      
      # Store the combination in the list
      combinations[[combination_name]] <- combination_genes
      
      # Save the combination to a file
      write.table(combination_genes, file = paste0(combination_name, ".txt"))
      
      
    }
  }
}

# Four-way combination
combination_name <- paste(names(all_gene_lists), collapse = "_")
combination_genes <- Reduce(intersect, all_gene_lists)
combinations[[combination_name]] <- combination_genes

# Save the combination to a file
write.table(combination_genes, file = paste0(combination_name, ".txt"))

# Install and load the VennDiagram package if not already installed
if (!requireNamespace("VennDiagram", quietly = TRUE)) {
  install.packages("VennDiagram")
  install.packages("RColorBrewer")
}
library(VennDiagram)
library(RColorBrewer)


# Create labels for the sets
set_labels <- names(all_gene_lists)

myCol <- brewer.pal(4, "Pastel2")

# Create a Venn diagram
venn_result <- venn.diagram(
  x = all_gene_lists,
  category.names = set_labels,
  filename = NULL,
  output =TRUE,
  lwd =2,
  lty = 'blank',
  fill =myCol
  
)

# Save the Venn diagram as a PDF
pdf("all_combinations_13_12.pdf")
grid.draw(venn_result)
dev.off()  # Close the PDF device

