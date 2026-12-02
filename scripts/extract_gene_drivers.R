
# Load DESeq2 results
res <- read.csv("results/deseq2/differential_expression.csv")

base <- "results/deseq2/enrichment"

# Read enrichment results
down <- read.csv(
  file.path(base, "downregulated_29C/enrichment_results.csv")
)

up <- read.csv(
  file.path(base, "upregulated_29C/enrichment_results.csv")
)

# Extract genes associated with a specific term
extract_drivers <- function(data, term, direction) {

  selected <- data[data$term_name == term, ]

  if (nrow(selected) == 0) {
    cat("Term not found:", term, "\n")
    return(NULL)
  }

  genes <- unique(unlist(
    strsplit(selected$intersection[1], ",")
  ))

  drivers <- res[res$gene_id %in% genes, ]

  drivers$direction <- ifelse(
    drivers$log2FoldChange > 0,
    "Upregulated",
    "Downregulated"
  )

  drivers <- drivers[
    order(drivers$padj),
  ]

  cat("\n", term, "\n")
  cat("Genes:", nrow(drivers), "\n")

  print(head(drivers, 15), row.names = FALSE)

  write.csv(
    drivers,
    paste0(
      base, "/",
      direction, "_",
      gsub("[^A-Za-z0-9]+", "_", term),
      "_genes.csv"
    ),
    row.names = FALSE
  )

  invisible(drivers)
}

# Investigate the two biological signals
extract_drivers(
  down,
  "chitin-based extracellular matrix",
  "downregulated"
)

extract_drivers(
  up,
  "proteolysis",
  "upregulated"
)
