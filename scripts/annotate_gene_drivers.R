base <- "results/deseq2/enrichment"

annotation_file <- "resources/annotation/fbgn_annotation_ID_fb_2026_03.tsv.gz"

# Read FlyBase annotation
flybase <- read.delim(
  gzfile(annotation_file),
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Keep gene ID and symbol
gene_map <- flybase[, c("primary_FBgn#", "gene_symbol")]
colnames(gene_map) <- c("gene_id", "gene_symbol")

annotate_file <- function(file) {

  data <- read.csv(file, stringsAsFactors = FALSE)

  annotated <- merge(
    data,
    gene_map,
    by = "gene_id",
    all.x = TRUE
  )

  annotated <- annotated[order(annotated$padj), ]

  write.csv(
    annotated,
    sub(".csv", "_annotated.csv", file),
    row.names = FALSE
  )

  cat("\nFile:", file, "\n")
  cat("Mapped:", sum(!is.na(annotated$gene_symbol)),
      "/", nrow(annotated), "\n")

  print(head(
    annotated[, c("gene_id", "gene_symbol",
                  "log2FoldChange", "padj")],
    15
  ))
}

annotate_file(
  file.path(base, "downregulated_chitin_based_extracellular_matrix_genes.csv")
)

annotate_file(
  file.path(base, "upregulated_proteolysis_genes.csv")
)
