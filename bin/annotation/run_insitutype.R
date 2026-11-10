library(InSituType)
library(SingleR)
library(Seurat)
library(dplyr)
library(tibble)
library(ggplot2)
library(Matrix)
library(data.table)

average_expression_by_celltype <- function(seurat_object, prefix) { 
  # Calculate average expression for each cell type
  seu.aggregated <- AggregateExpression(seurat_object, return.seurat = TRUE, group.by = "CellType")
  # The 'data' layer is log1p(CP10k) of the summed counts; InSituType needs the linear scale
  avg_expr_df <- expm1(as.matrix(GetAssayData(seu.aggregated, assay='RNA', layer='data')))
  
  # Convert to data.frame and set the gene names as rownames
  # avg_expr_df <- as.data.frame(avg_expr)

  # Add prefix to the column names to indicate dataset source
  colnames(avg_expr_df) <- paste0(prefix, colnames(avg_expr_df))
  
  return(avg_expr_df)
}

clean_gene_names <- function(names_vec) {
  # Replace "-", "_", " ", ":", "/" with "."
  return(gsub("[-_:/ ]", ".", names_vec))
}

check_reference_scale <- function(ref, label = "reference", min_genes = 8000) {
  # InSituType requires linear-scale reference profiles; a log transform compresses their
  # dynamic range. Both statistics are scale-free (unchanged by any multiplier or log base) and
  # use only the nonzero values of each column. Calibrated on whole-transcriptome references
  # (2026-10-09): log-scale ones gave a median skewness of 1.3 to 7.4 and a median max/q99 of
  # 1.6 to 3.9; linear ones 16.5 to 110 and 12.0 to 102. Below min_genes expressed genes the
  # thresholds are not reliable (linear 1k-panel profiles and the demo reference fall below
  # them), so a log-looking result there only warns.
  ref <- as.matrix(ref)
  if (!all(is.finite(ref)) || any(ref < 0)) {
    stop(sprintf("Reference %s contains NA, infinite or negative values: InSituType needs finite, non-negative, linear-scale profiles.", label))
  }
  stats <- apply(ref, 2, function(v) {
    nz <- v[v > 0]
    if (length(nz) < 3) return(c(skew = NA_real_, max_q99 = NA_real_))
    c(skew = mean((nz - mean(nz))^3) / sd(nz)^3,
      max_q99 = unname(max(nz) / quantile(nz, 0.99)))
  })
  med_skew <- median(stats["skew", ], na.rm = TRUE)
  med_max_q99 <- median(stats["max_q99", ], na.rm = TRUE)
  n_expr <- sum(rowSums(ref) > 0)
  message(sprintf("Reference scale check (%s): %d expressed genes x %d types, median skewness %.1f, median max/q99 %.1f",
                  label, n_expr, ncol(ref), med_skew, med_max_q99))
  if (is.na(med_skew) || is.na(med_max_q99)) {
    stop(sprintf("Reference %s: no cell type has 3 or more nonzero genes; the profiles are empty or malformed.", label))
  }
  if (med_skew < 12 && med_max_q99 < 8) {
    if (n_expr < min_genes) {
      warning(sprintf(paste("Reference %s may be log-transformed (median skewness %.1f < 12, median max/q99 %.1f < 8),",
                            "but with %d expressed genes the check is not reliable (calibrated on %d or more).",
                            "Make sure the profiles are linear."),
                      label, med_skew, med_max_q99, n_expr, min_genes))
    } else {
      stop(sprintf(paste("Reference %s looks log-transformed (median skewness %.1f < 12, median max/q99 %.1f < 8).",
                         "InSituType requires linear-scale profiles, such as mean counts or mean CP10k per cell type."),
                   label, med_skew, med_max_q99))
    }
  }
  invisible(stats)
}

# Read terminal parameters
args <- commandArgs(trailingOnly = TRUE)
reference_dataset_path <- args[1]
count_matrix_path <- args[2]
metadata_matrix_path <- args[3]
hvg_csv_path <- args[4]
output_csv_path <- args[5]
norm_matrices_path <- args[6:length(args)]

# Load reference data
# Check if the reference dataset is an RDS file or a RData object
if (grepl("\\.rds$", reference_dataset_path, ignore.case = TRUE)) {
  ref.expr <- readRDS(reference_dataset_path)
  # Prepare the dataset used for annotation
  ref.avg <- average_expression_by_celltype(ref.expr, "Reference_")
} else {
  load(reference_dataset_path)
  ref.avg <- as.matrix(profile_matrix)
}

rownames(ref.avg) <- clean_gene_names(rownames(ref.avg))
check_reference_scale(ref.avg, label = basename(reference_dataset_path))

# Read data to be annotated
# count.expr <- t(read.csv(count_matrix_path, row.names = 1))
dt <- fread(count_matrix_path)
cellnames <- dt[[1]]
dt[[1]] <- NULL
count.expr <- Matrix(as.matrix(dt), sparse = TRUE)
rownames(count.expr) <- as.character(cellnames)
# count.expr <- t(count.expr)  # Transpose to genes x cells
rm(dt); gc()

meta <- fread(metadata_matrix_path)
cellnames_meta <- meta[[1]]
meta[[1]] <- NULL
norm.meta <- as.data.frame(meta)
rownames(norm.meta) <- as.character(cellnames_meta)
rm(meta); gc()

colnames(count.expr) <- clean_gene_names(colnames(count.expr))
# norm.meta <- read.csv(metadata_matrix_path, row.names = 1)

# Read hvg csv
hvg_df <- read.csv(hvg_csv_path, row.names = 1)
rownames(hvg_df) <- clean_gene_names(rownames(hvg_df))

top_ <- strsplit(hvg_csv_path, split = "/")[[1]][length(strsplit(hvg_csv_path, split = "/")[[1]])]
top_ <- strsplit(top_, split = "_")[[1]][2]

# unique_cell_types <- c()

# The panel and the reference must share genes at all; otherwise the gene names do not
# match (see clean_gene_names) and no fraction could be annotated.
panel_in_ref <- intersect(colnames(count.expr), rownames(ref.avg))
if (length(panel_in_ref) == 0) {
  stop("No common genes found between Reference and Counts after cleaning names!")
}
print(paste(length(panel_in_ref), "of", ncol(count.expr), "panel genes are in the reference profiles."))

for (norm_matrix_path in norm_matrices_path) {
  filename <- strsplit(norm_matrix_path, split = "/")[[1]][length(strsplit(norm_matrix_path, split = "/")[[1]])]
  filename <- strsplit(filename, split = "_")[[1]][length(strsplit(filename, split = "_")[[1]])]
  method <- substr(filename, start = 1, stop = nchar(filename)-4)

  print(method)
  print(filename)

  method <- gsub("-", ".", method)

  # Prepare CosMx for the annotation
  # Count matrix
  # count.expr.t <- t(count.expr)

  hvg_list <- rownames(hvg_df[as.logical(hvg_df[,method]), ])
  
  # Verify intersection to prevent crashes
  common_genes <- intersect(hvg_list, colnames(count.expr))
  common_genes <- intersect(common_genes, rownames(ref.avg))

  # InSituType (alignGenes) stops when the counts and the reference profiles share fewer
  # than 10 genes. With a small panel and a low HVG fraction (for example 30 HVGs of a
  # 300-gene panel, of which the reference covers only a part) this happens for some
  # normalizations and not for others, so the combination is skipped with a warning
  # instead of failing the whole fraction. A skipped combination writes no annotation
  # file; the colormap and the agreement metrics use the annotations that exist. A panel
  # that shares no gene at all with the reference is a naming problem and stops above.
  if (length(common_genes) < 10) {
    msg <- sprintf(paste("Skipping InSituType for %s at HVG fraction %s: only %d of its %d HVGs are in the",
                         "reference profiles and InSituType needs at least 10 shared genes."),
                   method, top_, length(common_genes), length(hvg_list))
    warning(msg, immediate. = TRUE)
    print(msg)
    next
  }

  # If special characters in gene names of count.expr, replace them with "."
  # if (any(grepl("\\.", colnames(count.expr)))) {
  # if (any(grepl("-", colnames(count.expr)))) {
  #   colnames(count.expr) <- gsub("-", ".", colnames(count.expr))
  # } else if (any(grepl('_', colnames(count.expr)))) {
  #   colnames(count.expr) <- gsub("_", ".", colnames(count.expr))
  # } else if (any(grepl(" ", colnames(count.expr)))) {
  #   colnames(count.expr) <- gsub(" ", ".", colnames(count.expr))
  # } else if (any(grepl(":", colnames(count.expr)))) {
  #   colnames(count.expr) <- gsub(":", ".", colnames(count.expr))
  # } else if (any(grepl("/", colnames(count.expr)))) {
  #   colnames(count.expr) <- gsub("/", ".", colnames(count.expr))
  # }

  # if (any(grepl("-", hvg_list))) {
  #   hvg_list <- gsub("-", ".", hvg_list)
  # } else if (any(grepl('_', hvg_list))) {
  #   hvg_list <- gsub("_", ".", hvg_list)
  # } else if (any(grepl(" ", hvg_list))) {
  #   hvg_list <- gsub(" ", ".", hvg_list)
  # } else if (any(grepl(":", hvg_list))) {
  #   hvg_list <- gsub(":", ".", hvg_list)
  # } else if (any(grepl("/", hvg_list))) {
  #   hvg_list <- gsub("/", ".", hvg_list)
  #  }
  
  print(hvg_list)
  print(colnames(count.expr))
  print(common_genes)
  
  print(paste("Using", length(common_genes), "genes for annotation."))

  count.expr.small <- count.expr[,common_genes]
  print('Matrix subsetted successfully')

  # Vector of mean neg probes per cell
  negmean <- norm.meta$total_counts_Negative/20
  names(negmean) <- rownames(norm.meta)

  sup <- insitutypeML(
    x = count.expr.small,
    neg = negmean, 
    reference_profiles = ref.avg[common_genes,]
  )

  # Annotate the CosMx dataset
  annotation <- data.frame(sup$clust)

  write.table(annotation, 
              paste0(output_csv_path, '/', top_, '_HVG_', method, '_annotation.csv'), 
              sep = ',', row.names = T, col.names = NA, quote = F)

  # unique_cell_types <- unique(c(unique_cell_types, unique(sup$clust)))
}

# unique_cell_types <- unique(unique_cell_types)
# color_list <- read.csv('/storage/homefs/jc23k573/~/cosmx-tma-data/code/cosmx-metastasis-tma/color_list.csv', sep = "\t", stringsAsFactors = FALSE, header = FALSE)
# integers <- seq(from=1, to=length(color_list[,1]), by=1)
# random_colors <- sample(integers, length(unique_cell_types))
# # random_colors <- sample(color_list[,1], length(unique_cell_types))

# color_palette <- data.frame(
#   cell_type = unique_cell_types,
#   color = random_colors
# )

# # Save the color palette to a CSV file
# write.csv(color_palette, 'color_palette.csv', row.names = FALSE)
