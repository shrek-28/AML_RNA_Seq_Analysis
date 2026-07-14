library(DESeq2)

plot_ma <- function(dds,
                    output_file,
                    plot_title = "MA Plot",
                    alpha = 0.05,
                    lfc = 1,
                    width = 12,
                    height = 8,
                    dpi = 300) {

  res <- results(dds, alpha = alpha)

  png(output_file,
      width = width,
      height = height,
      units = "in",
      res = dpi)

  plotMA(
    res,
    ylim = c(-5, 5),
    main = plot_title
  )

  abline(h = c(-lfc, lfc),
         col = "blue",
         lty = 2)

  dev.off()

  invisible(res)
}

dds_post_chem_residual <- readRDS("beataml_data/analysed/post_chem_residual/DESeq2_results.rds")
dds_res_post_chem <- readRDS("beataml_data/analysed/residual_post_chem/DESeq2_results.rds")

plot_ma(
  dds = dds_post_chem_residual,
  output_file = "plots/post_chem_res/MA_plot.png",
  plot_title = "MA Plot of Post-Chemotherapy Residual Disease vs Remission Samples"
)

plot_ma(
  dds = dds_res_post_chem,
  output_file = "plots/res_post_chem/MA_plot.png",
  plot_title = "MA Plot of Post-Chemotherapy Residual Disease vs Remission Samples"
)