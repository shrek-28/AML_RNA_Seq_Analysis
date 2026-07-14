library(DESeq2)
library(pheatmap)

plot_heatmap <- function(dds,
                         output_file,
                         top_n = 50,
                         annotation_col = "condition",
                         plot_title = "Top Differentially Expressed Genes",
                         width = 18,
                         height = 10) {

  vsd <- vst(dds, blind = FALSE)

  res <- results(dds)

    # Convert to data.frame
    res_df <- as.data.frame(res)

    # Preserve gene IDs
    res_df$gene_id <- rownames(res_df)

    # Remove NAs
    res_df <- res_df[!is.na(res_df$padj), ]

    # Keep significant genes
    res_df <- subset(res_df, padj < 0.05)

    # Order by significance
    res_df <- res_df[order(res_df$padj), ]

    # Top genes
    top_genes <- head(res_df$gene_id, top_n)

    # Expression matrix
    mat <- assay(vsd)[top_genes, , drop = FALSE]

  mat <- t(scale(t(mat)))

  annotation <- as.data.frame(colData(dds)[, annotation_col, drop = FALSE])

  png(
    output_file,
    width = width,
    height = height,
    units = "in",
    res = 300
  )

  pheatmap(
    mat,
    annotation_col = annotation,
    fontsize_row = 7,
    fontsize_col = 10,
    main = plot_title
  )

  dev.off()
}

dds_post_chem_residual <- readRDS("beataml_data/analysed/post_chem_residual/DESeq2_results.rds")
dds_res_post_chem <- readRDS("beataml_data/analysed/residual_post_chem/DESeq2_results.rds")

plot_heatmap(
  dds = dds_post_chem_residual,
  output_file = "plots/post_chem_res/heatmap_top_50_genes.png",
  top_n = 20,
  annotation_col = "condition",
  plot_title = "Top 50 Differentially Expressed Genes: Post-Chemotherapy Residual Disease vs Remission Samples"
)

plot_heatmap(
  dds = dds_res_post_chem,
  output_file = "plots/res_post_chem/heatmap_top_50_genes.png",
  top_n = 20,
  annotation_col = "condition",
  plot_title = "Top 50 Differentially Expressed Genes: Post-Chemotherapy Residual Disease vs Remission Samples"
)