library(rtracklayer)
library(biomaRt)

# this script is meant for annotation of DEGs from GENCODE and ENSEMBL databases 

#----------------------------------------------------------
# Load GENCODE annotation ONCE
#----------------------------------------------------------
gencode_gtf <- import("gencode.v50.primary_assembly.annotation.gtf.gz")

genes <- gencode_gtf[gencode_gtf$type == "gene"]

gene_annotation_gencode <- unique(data.frame(
  GENEID      = genes$gene_id,
  SYMBOL      = genes$gene_name,
  GENE_NAME   = genes$gene_name,
  BIOTYPE     = genes$gene_type,
  CHROMOSOME  = as.character(seqnames(genes)),
  START       = start(genes),
  END         = end(genes),
  STRAND      = as.character(strand(genes)),
  stringsAsFactors = FALSE
))

#----------------------------------------------------------
# Connect to BioMart ONCE
#----------------------------------------------------------
ensembl <- useMart(
  biomart = "ENSEMBL_MART_ENSEMBL",
  host = "www.ensembl.org",
  path = "/biomart/martservice",
  dataset = "hsapiens_gene_ensembl"
)

#----------------------------------------------------------
# Annotation function
#----------------------------------------------------------
annotate_deseq <- function(input_csv, output_csv) {
  
  res_df <- read.csv(input_csv)
  
  res_df$GENEID <- res_df$X
  res_df$X <- NULL
  
  annotated_res <- merge(
    res_df,
    gene_annotation_gencode,
    by = "GENEID",
    all.x = TRUE
  )
  
  gene_ids <- sub("\\..*$", "", annotated_res$GENEID)
  
  annotation <- getBM(
    attributes = c(
      "ensembl_gene_id",
      "entrezgene_id",
      "description"
    ),
    filters = "ensembl_gene_id",
    values = unique(gene_ids),
    mart = ensembl
  )
  
  annotation$description <- sub(
    " \\[Source:.*\\]$",
    "",
    annotation$description
  )
  
  annotated_res$ENSEMBL_ID <- sub("\\..*$", "", annotated_res$GENEID)
  
  annotated_res <- merge(
    annotated_res,
    annotation,
    by.x = "ENSEMBL_ID",
    by.y = "ensembl_gene_id",
    all.x = TRUE
  )
  
  write.csv(
    annotated_res,
    output_csv,
    row.names = FALSE
  )
  
  return(annotated_res)
}

annotate_deseq(
  "beataml_data/analysed/post_chem_residual/deseq2_results.csv",
  "beataml_data/analysed/post_chem_residual/DEGs_annotated.csv"
)

annotate_deseq(
  "beataml_data/analysed/residual_post_chem/deseq2_results.csv",
  "beataml_data/analysed/residual_post_chem/DEGs_annotated.csv"
)