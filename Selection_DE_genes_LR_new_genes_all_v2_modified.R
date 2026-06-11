# set directory
#setwd("C:/Users/suresh.pokhrel/OneDrive - USDA/Documents/RNAseq_Rhizomania/")
setwd("C:/Users/suresh.pokhrel/OneDrive - USDA/Documents/RNAseq_Rhizomania/New_analysis/summary/6_differential_expression/")

#Step 1: Read the CSV file
data1 <- read.delim("L_Rt_All_transcript_DE_expression_v2.txt", header = TRUE)
data <- data1[, c(7,16,18:29)]

# Step 2: Calculate log2 fold change with pseudocount addition
# Assuming the columns are arranged like: TranscriptID, L_Rt_13_R1, L_Rt_13_R2, ..., L_Rt_13_R4, L_Rt_12_R1, L_Rt_12_R2, ..., L_Rt_12_R4, L_Rt_09_R1, L_Rt_09_R2, ..., L_Rt_09_R4

# Calculate mean FPKM for control and treatments
control_mean <- rowMeans(data[, grep("L_Rt_13_R", names(data))]) + 0.1 # Add pseudocount
treatment1_mean <- rowMeans(data[, grep("L_Rt_12_R", names(data))]) + 0.1 # Add pseudocount
control2_mean <- rowMeans(data[, grep("L_Rt_09_R", names(data))]) + 0.1 # Add pseudocount

control_replicates <- rowSums(data[grep("L_Rt_13_R", names(data))] > 1)  
treatment1_replicates <- rowSums(data[grep("L_Rt_12_R", names(data))] > 1 ) 
control2_replicates <- rowSums(data[grep("L_Rt_09_R", names(data))] > 1 ) 



# Calculate log2 fold change with pseudocount
logFC_treatment1_vs_control <- log2(treatment1_mean / control_mean)
logFC_treatment1_vs_control2 <- log2(treatment1_mean / control2_mean)

# Step 3: Combine log2 fold change data with all columns of data
fold_change_data <- data.frame(data,
                               LogFC_Treatment1_vs_Control = logFC_treatment1_vs_control,
                               logFC_treatment1_vs_control2 = logFC_treatment1_vs_control2,
                               control_mean = control_mean,
                               treatment1_mean = treatment1_mean,
                               control2_mean = control2_mean,
                               control_replicates = control_replicates,
                               treatment1_replicates = treatment1_replicates,
                               control2_replicates = control2_replicates)

# Step 4: Calculate overall absolute fold change 
fold_change_data$Overall_Abs_LogFC <- abs(fold_change_data$LogFC_Treatment1_vs_Control) + abs(fold_change_data$logFC_treatment1_vs_control2)
fold_change_data <- fold_change_data[order(fold_change_data$Overall_Abs_LogFC, decreasing = TRUE), ]

# Print all data sorted based on the overall absolute logFC
sorted_data <- fold_change_data[order(fold_change_data$Overall_Abs_LogFC, decreasing = TRUE), ]


# Step 2: Filter genes based on the criteria
filtered_genes <- which((sorted_data$control_replicates >= 3 | sorted_data$control_replicates == 0) & (sorted_data$treatment1_replicates >= 3 | sorted_data$treatment1_replicates == 0) & (sorted_data$control2_replicates >= 3 | sorted_data$control2_replicates == 0 ))
filtered_genes_data <- sorted_data[filtered_genes, ]
filtered_out_genes_data <- sorted_data[-filtered_genes, ]

write.csv(filtered_genes_data, "DE_LR_sorted_data_more_all_filtered.csv", row.names = FALSE)
# Select top 100 genes based on absolute fold change
#top_genes <- subset(sorted_data, control_mean >=2 | treatment1_mean >=2 | control2_mean >=2)
#top_genes <- subset(filtered_genes_data, control_mean >=3 | treatment1_mean >=3 | control2_mean >=3)
top_genes <- subset(filtered_genes_data, control_mean >=5 | treatment1_mean >=5 | control2_mean >=5)
#top_genes <- subset(filtered_genes_data, control_mean >=10 | treatment1_mean >=10 | control2_mean >=10)

top_genes <- head(top_genes, n = 100)
rownames(top_genes) <- top_genes[,1]
data_map <- top_genes [,c(3:14)]

# Save top 100 genes to a CSV file
write.csv(top_genes, "LR_top_100_genes_5cutoff_more_all_fil.csv", row.names = FALSE)

library(pheatmap)
library(RColorBrewer)

pdf ("DE_top_100_genes_LR_5_more_all_fil_new.pdf", width = 8, height = 12)

pheatmap(data_map, fontsize_number = 10, color = colorRampPalette(c("blue", "white", "red"))(50), show_rownames = TRUE, show_colnames = TRUE,cluster_cols = FALSE, scale = "row")

dev.off()

