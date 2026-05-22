# Install BiocManager 
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# CRAN packages
cran_packages <- c(
  "ggplot2",
  "dplyr",
  "stringr",
  "pheatmap",
  "readr"
)

# Bioconductor packages
bioc_packages <- c(
  "apeglm",
  "DESeq2",
  "tximport",
  "tximportData",
  "readr",
  "AnnotationHub",
  "clusterProfiler",
  "enrichplot",
  "AnnotationDbi"
)

# Install CRAN packages
for (pkg in cran_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

# Install Bioconductor packages
for (pkg in bioc_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, ask = FALSE, update = FALSE)
  }
}

# Load message
cat("All packages installed successfully")
