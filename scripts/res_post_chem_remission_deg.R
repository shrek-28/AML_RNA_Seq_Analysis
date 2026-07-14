# Beat AML data DESeq2
# Control: Remission (24 samples)
# Treated: Residual Disease|Post-Chemotherapy (42 samples)

library(DESeq2)
library(readr)

# reading in count matrices
aml <- read_csv("beataml_data/analysed/counts_data/filtered_counts_data_treated2.csv")
control <- read_csv("beataml_data/analysed/counts_data/filtered_counts_data_control.csv")

# ensure genes are in the same order 
if(!all(aml$stable_id == control$stable_id)){
  stop("Gene order differs between AML and Control files.")
}

# extracting count matrices (by removing metadata columns)
aml_counts <- aml[, 5:ncol(aml)]
control_counts <- control[, 5:ncol(control)]

# converting to matrices
aml_counts <- as.matrix(aml_counts)
control_counts <- as.matrix(control_counts)

rownames(aml_counts) <- aml$stable_id
rownames(control_counts) <- control$stable_id

storage.mode(aml_counts) <- "integer"
storage.mode(control_counts) <- "integer"

# combine count matrices
count_matrix <- cbind(aml_counts, control_counts)

# creating sample matrices
sampleTable <- data.frame(
  sample = colnames(count_matrix),
  condition = c(
    rep("AML", ncol(aml_counts)),
    rep("Control", ncol(control_counts))
  )
)

rownames(sampleTable) <- sampleTable$sample

# verification of sample order
stopifnot(all(colnames(count_matrix) == rownames(sampleTable)))

# construction of DESeq2 dataset 
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sampleTable,
  design = ~condition
)

# removing low count genes
dds <- dds[rowSums(counts(dds)) >=10, ]

# run deseq2 
dds <- DESeq(dds)
saveRDS(dds, file = "beataml_data/analysed/residual_post_chem/DESeq2_results.rds")
# extracting results 
res <- results(dds)

# ordering by significance
res <- res[order(res$padj), ]

# conversion to dataframe
res_df <- as.data.frame(res)

# removing genes with missing adjusted p-value
res_df <- res_df[!is.na(res_df$padj), ]

# add gene IDs
res_df$stable_id <- rownames(res_df)

# merge gene annotations
annotations <- aml[, 1:4]
final_results <- merge(annotations, res_df, by="stable_id")

# sort by adjusted p-value
final_results <- final_results[order(final_results$padj), ]

write.csv(final_results, "beataml_data/analysed/residual_post_chem/deseq2_results.csv")

cat("total genes tested:", nrow(final_results), "\n")