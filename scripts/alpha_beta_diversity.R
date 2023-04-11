# Load required packages
library(phyloseq)
library(vegan)
library(dplyr)
library(ggplot2)

# Define command-line arguments
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3) {
  stop("Please provide two arguments: input matrix file path and output directory path")
}
matrix_file <- args[1] # Location of the relative abundance matrix file
output_dir <- args[2] # Code before is guaranteed to create the output directory, 
beta_diversity_metric <- args[3] # Distance metrix for phyloseq all possible metrics are checked for in the config file. 

# Load the TSV matrix file as a data frame
df <- read.table(matrix_file, header=TRUE, sep="\t", row.names="ID")
row_names <- c("ID", rownames(df))
sample_ids <- colnames(df)
rownames(df) <- NULL # Remove rownames to avoid issues later on

# Convert the data frame to a matrix
mat <- data.matrix(df)

# Create a phyloseq object from the matrix
ps <- phyloseq(otu_table(mat, taxa_are_rows=TRUE))

# Calculate alpha diversity (Shannon index) for each species
alpha_diversity <- as.matrix(apply(t(df), 1, function(x) diversity(x, index="shannon")))

# Calculate beta diversity between each pair of samples
beta_diversity <- distance(ps, method=beta_diversity_metric)                     

# Save alpha and beta diversity results to files
alpha_file <- file.path(output_dir, "alpha_diversity.tsv")
beta_file <- file.path(output_dir, sprintf("beta_diversity_%s.tsv", beta_diversity_metric))

write.table(alpha_diversity, file=alpha_file, sep="\t", quote=FALSE, col.names=NA)
write.table(as.matrix(beta_diversity), file=beta_file, sep="\t", quote=FALSE, col.names=NA, row.names=sample_ids)
                                                                            
heatmap_file <- file.path(output_dir, "clustered_beta_diversity_heatmap.pdf")

pdf(heatmap_file, width=20, height=20)
heatmap_object <- heatmap(as.matrix(beta_diversity), scale = "none", margins=c(20,20))
dev.off()

                                   
                                   