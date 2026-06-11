# set directory
#setwd("C:/Users/suresh.pokhrLL/OneDrive - USDA/Documents/RNAseq_Rhizomania/")
setwd("C:/Users/suresh.pokhrel/OneDrive - USDA/Documents/RNAseq_Rhizomania/New_analysis/summary/6_differential_expression/")

# Read gene lists from files
DE_EL_13 <- readLines("E_Lf_13_transcript_DE.txt")
DE_EL_12 <- readLines("E_Lf_12_transcript_DE.txt")
DE_EL_09 <- readLines("E_Lf_09_transcript_DE.txt")


# Combine your gene lists
all_gene_lists <- list(
  DE_EL_09 = DE_EL_09,
  DE_EL_13 = DE_EL_13,
  DE_EL_12 = DE_EL_12
)

# Find all possible combinations of conditions
combinations <- list()
# for (i in 1:(length(all_gene_lists) - 1)) {
#   for (j in (i + 1):length(all_gene_lists)) {
#     combination_name <- paste(names(all_gene_lists)[i], names(all_gene_lists)[j], sep = "_")
#     combination_genes <- intersect(all_gene_lists[[i]], all_gene_lists[[j]])
#     unique_genes_i <- setdiff(all_gene_lists[[i]], all_gene_lists[[j]])
#     unique_genes_j <- setdiff(all_gene_lists[[j]], all_gene_lists[[i]])
#     combinations[[combination_name]] <- list(combination_genes = combination_genes, unique_genes_i = unique_genes_i, unique_genes_j = unique_genes_j)
#     # Save the combination to a file
#     write.table(combination_genes, file = paste0(combination_name, "_combination.txt"))
#     write.table(unique_genes_i, file = paste0(names(all_gene_lists)[i], "_unique.txt"))
#     write.table(unique_genes_j, file = paste0(names(all_gene_lists)[j], "_unique.txt"))
#   }
# }

# Three-way combinations
for (i in 1:(length(all_gene_lists) - 2)) {
  for (j in (i + 1):(length(all_gene_lists) - 1)) {
    for (k in (j + 1):length(all_gene_lists)) {
      combination_name <- paste(names(all_gene_lists)[i], names(all_gene_lists)[j], names(all_gene_lists)[k], sep = "_")
      combination_genes <- Reduce(intersect, list(all_gene_lists[[i]], all_gene_lists[[j]], all_gene_lists[[k]]))
      
      # Find genes unique to each set in this combination
      unique_genes_i <- setdiff(setdiff(all_gene_lists[[i]], all_gene_lists[[j]]), all_gene_lists[[k]])
      unique_genes_j <- setdiff(setdiff(all_gene_lists[[j]], all_gene_lists[[i]]), all_gene_lists[[k]])
      unique_genes_k <- setdiff(setdiff(all_gene_lists[[k]], all_gene_lists[[i]]), all_gene_lists[[j]])
      
      # Find common genes between all sets
      common_all_genes <- Reduce(intersect, all_gene_lists)
      
      # Find common genes between each pair of sets
      common_ij <- intersect(all_gene_lists[[i]], all_gene_lists[[j]])
      common_ik <- intersect(all_gene_lists[[i]], all_gene_lists[[k]])
      common_jk <- intersect(all_gene_lists[[j]], all_gene_lists[[k]])
      
      # Find genes that are common between each pair of sets but not part of the common genes between all three sets
      unique_to_combination_ij <- setdiff(common_ij, common_all_genes)
      unique_to_combination_ik <- setdiff(common_ik, common_all_genes)
      unique_to_combination_jk <- setdiff(common_jk, common_all_genes)
      
      combinations[[combination_name]] <- list(combination_genes = combination_genes, 
                                               unique_genes_i = unique_genes_i,
                                               unique_genes_j = unique_genes_j,
                                               unique_genes_k = unique_genes_k,
                                               unique_to_combination_ij = unique_to_combination_ij,
                                               unique_to_combination_ik = unique_to_combination_ik,
                                               unique_to_combination_jk = unique_to_combination_jk)
      
      # Save the results to files
      write.table(combination_genes, file = paste0(combination_name, "_combination.txt"))
      write.table(unique_genes_i, file = paste0(names(all_gene_lists)[i], "_unique.txt"))
      write.table(unique_genes_j, file = paste0(names(all_gene_lists)[j], "_unique.txt"))
      write.table(unique_genes_k, file = paste0(names(all_gene_lists)[k], "_unique.txt"))
      write.table(unique_to_combination_ij, file = paste0(combination_name, "_unique_to_ij.txt"))
      write.table(unique_to_combination_ik, file = paste0(combination_name, "_unique_to_ik.txt"))
      write.table(unique_to_combination_jk, file = paste0(combination_name, "_unique_to_jk.txt"))
    }
  }
}
# Four-way combination
#combination_name <- paste(names(all_gene_lists), collapse = "_")
#combination_genes <- Reduce(intersect, all_gene_lists)
#combinations[[combination_name]] <- combination_genes

# Save the combination to a file
#write.table(combination_genes, file = paste0(combination_name, ".txt"))

# Install and load the VennDiagram package if not already installed
if (!requireNamespace("VennDiagram", quietly = TRUE)) {
  install.packages("VennDiagram")
  install.packages("RColorBrewer")
}
library(VennDiagram)
library(RColorBrewer)


# Create labels for the sets
set_labels <- names(all_gene_lists)

myCol <- brewer.pal(3, "Pastel2")

# Create a Venn diagram
venn_result <- venn.diagram(
  x = all_gene_lists,
  category.names = set_labels,
  filename = NULL,
  output =TRUE,
  lwd =2,
  lty = 'blank',
  fill =myCol,
  euler.d = TRUE,
  scaled = FALSE,
)

# Save the Venn diagram as a PDF
pdf("all_combinations_EL_new.pdf")
grid.draw(venn_result)
dev.off()  # Close the PDF device

