
.libPaths(c("~/R/library", .libPaths()))

library(gprofiler2)

# --------------------------------------------------
# 1. Load DESeq2 results
# --------------------------------------------------

input_file <- "results/deseq2/differential_expression.csv"

res <- read.csv(input_file)

# Define gene universe
tested <- unique(na.omit(res$gene_id))

# Significant DEGs
sig <- res[
  !is.na(res$padj) &
  res$padj < 0.05 &
  !is.na(res$log2FoldChange),
]

# Separate by direction
up <- unique(sig$gene_id[sig$log2FoldChange > 0])
down <- unique(sig$gene_id[sig$log2FoldChange < 0])
all_sig <- unique(sig$gene_id)

cat("Genes tested:", length(tested), "\n")
cat("Significant:", length(all_sig), "\n")
cat("Upregulated:", length(up), "\n")
cat("Downregulated:", length(down), "\n")

# --------------------------------------------------
# 2. Save gene lists permanently
# --------------------------------------------------

outdir <- "results/deseq2/enrichment"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

writeLines(tested, file.path(outdir, "tested_genes.txt"))
writeLines(all_sig, file.path(outdir, "significant_genes.txt"))
writeLines(up, file.path(outdir, "upregulated_29C.txt"))
writeLines(down, file.path(outdir, "downregulated_29C.txt"))

# --------------------------------------------------
# 3. Define enrichment sources
# --------------------------------------------------

sources <- c(
  "GO:BP",
  "GO:MF",
  "GO:CC",
  "KEGG",
  "REAC",
  "WP"
)

# --------------------------------------------------
# 4. Run functional enrichment
# --------------------------------------------------

run_enrichment <- function(genes, label) {

  cat("\nRunning enrichment:", label, "\n")
  cat("Query genes:", length(genes), "\n")

  result <- gost(
    query = genes,
    organism = "dmelanogaster",
    custom_bg = tested,
    domain_scope = "custom",
    sources = sources,
    correction_method = "g_SCS",
    user_threshold = 0.05,
    significant = TRUE,
    evcodes = TRUE
  )

  output_dir <- file.path(outdir, label)

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  if (!is.null(result) &&
      !is.null(result$result) &&
      nrow(result$result) > 0) {

    enrichment <- result$result

    enrichment <- enrichment[
      order(enrichment$p_value),
    ]
    
    # Convert list columns into semicolon-separated strings
    for (col in names(enrichment)) {
    if (is.list(enrichment[[col]])) {
      enrichment[[col]] <- vapply(
        enrichment[[col]],
         function(x) {
          paste(unlist(x, use.names = FALSE), collapse = ";")
         },
        character(1)
        )
       }
     }	
    write.csv(
      enrichment,
      file.path(output_dir, "enrichment_results.csv"),
      row.names = FALSE
    )

    cat("Significant enriched terms:",
        nrow(enrichment), "\n")

    print(
      head(
        enrichment[, c(
          "source",
          "term_name",
          "p_value",
          "intersection_size"
        )],
        10
      )
    )

  } else {

    cat("No significant enrichment terms returned.\n")
  }

  invisible(result)
}

# --------------------------------------------------
# 5. Execute all three analyses
# --------------------------------------------------

run_enrichment(all_sig, "all_significant")

run_enrichment(up, "upregulated_29C")

run_enrichment(down, "downregulated_29C")

cat("\nAll enrichment analyses completed.\n")
