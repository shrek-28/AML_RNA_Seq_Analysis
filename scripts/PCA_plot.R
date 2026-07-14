library(DESeq2)
library(ggplot2)

plot_pca <- function(dds,
                     group_col,
                     output_file,
                     plot_title = "PCA Plot",
                     width = 18,
                     height = 8,
                     dpi = 300) {
  
  # Read dds if a file path is provided
  if (is.character(dds)) {
    dds <- readRDS(dds)
  }
  
  # Check grouping column
  if (!(group_col %in% colnames(colData(dds)))) {
    stop(paste0(
      "Column '", group_col,
      "' not found in colData(dds).\nAvailable columns: ",
      paste(colnames(colData(dds)), collapse = ", ")
    ))
  }
  
  # Variance stabilizing transformation
  vsd <- vst(dds, blind = FALSE)
  
  # PCA
  pca_data <- plotPCA(
    vsd,
    intgroup = group_col,
    returnData = TRUE
  )
  
  percentVar <- round(
    100 * attr(pca_data, "percentVar"),
    1
  )
  
  p <- ggplot(
    pca_data,
    aes(
      x = PC1,
      y = PC2,
      color = .data[[group_col]]
    )
  ) +
    geom_point(size = 4) +
    labs(
      title = plot_title,
      x = paste0("PC1 (", percentVar[1], "% Variance)"),
      y = paste0("PC2 (", percentVar[2], "% Variance)"),
      color = group_col
    ) +
    theme_bw(base_size = 14)
  
  ggsave(
    filename = output_file,
    plot = p,
    width = width,
    height = height,
    dpi = dpi
  )
  
  return(p)
}

dds_post_chem_residual <- readRDS("beataml_data/analysed/post_chem_residual/DESeq2_results.rds")
dds_res_post_chem <- readRDS("beataml_data/analysed/residual_post_chem/DESeq2_results.rds")

plot_pca(
  dds = dds_post_chem_residual,
  group_col = "condition",
  output_file = "plots/post_chem_res/PCA_plot.png",
  plot_title = "PCA of Post-Chemotherapy Residual Disease vs Remission Samples"
)

plot_pca(
  dds = dds_res_post_chem,
  group_col = "condition",
  output_file = "plots/res_post_chem/PCA_plot.png",
  plot_title = "PCA of Post-Chemotherapy Residual Disease vs Remission Samples"
)