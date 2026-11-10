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

parse_arguments <- function(args) {
  # Positional arguments as before (reference, counts, metadata, HVG table, output folder,
  # normalization matrices); the options below may appear anywhere among them.
  opt <- list(negative_features = NULL, control_features = NULL, dataset = NULL,
              allow_no_background = FALSE, positional = character(0))
  i <- 1
  while (i <= length(args)) {
    a <- args[i]
    if (a %in% c("--negative_features", "--control_features", "--dataset")) {
      if (i == length(args)) stop(sprintf("Option %s needs a value.", a))
      opt[[substring(a, 3)]] <- args[i + 1]
      i <- i + 2
    } else if (a == "--allow_no_background") {
      opt$allow_no_background <- TRUE
      i <- i + 1
    } else if (startsWith(a, "--")) {
      stop(sprintf("Unknown option %s.", a))
    } else {
      opt$positional <- c(opt$positional, a)
      i <- i + 1
    }
  }
  opt
}

resolve_negative_features <- function(configured = NULL, control_features = NULL) {
  # Number of negative-control features of the panel (probes or blank barcodes): the divisor
  # that turns total_counts_Negative, a per-cell sum over those features, into the per-cell
  # mean InSituType expects. `configured` is params.negative_features (NULL or "" when unset);
  # `control_features` is the store's control-feature list (columns feature, class), or NULL.
  # Both sources must agree when both give a number. Returns n = 0 when neither does.
  n_config <- NA_integer_
  if (!is.null(configured) && nzchar(trimws(configured))) {
    value <- suppressWarnings(as.numeric(configured))
    if (is.na(value) || value < 1 || value > .Machine$integer.max || value != round(value)) {
      stop(sprintf("negative_features must be a positive whole number, got '%s'.", configured))
    }
    n_config <- as.integer(value)
  }
  n_store <- NA_integer_
  if (!is.null(control_features)) {
    n <- sum(control_features$class == "Negative")
    if (n > 0) n_store <- as.integer(n)
  }
  if (!is.na(n_config) && !is.na(n_store)) {
    if (n_config != n_store) {
      stop(sprintf(paste("negative_features = %d, but the store lists %d negative-control features.",
                         "Correct the config, or check which features were summed into total_counts_Negative."),
                   n_config, n_store))
    }
    return(list(n = n_config, source = "config and store"))
  }
  if (!is.na(n_config)) return(list(n = n_config, source = "config"))
  if (!is.na(n_store)) return(list(n = n_store, source = "store"))
  list(n = 0L, source = "none")
}

resolve_background <- function(neg_total, n_neg, n_cells, allow_no_background = FALSE, dataset = "dataset") {
  # Per-cell mean negative-control count for insitutypeML: the cell's total over the
  # negative-control features divided by their number. InSituType does not use it as the
  # cell's own background: it fits one slope through the origin of these means on each cell's
  # mean count over the genes used and adds the fitted value to every gene, so a wrong
  # divisor rescales the background of every cell by the same factor.
  # Without negative-control counts (no column, zero in every cell, or an unknown number of
  # features) there is nothing to fit: the run stops unless allow_no_background is set, and
  # then every mean is zero, which makes InSituType use its floor (1e-5 per gene) as the
  # background of every cell.
  if (!is.null(neg_total) && anyNA(neg_total)) {
    stop(sprintf("%s: total_counts_Negative is missing in %d cells.", dataset, sum(is.na(neg_total))))
  }
  has_counts <- !is.null(neg_total) && any(neg_total > 0)
  if (has_counts && n_neg > 0) {
    return(list(neg = neg_total / n_neg, mode = "regression"))
  }
  if (!has_counts) {
    reason <- if (is.null(neg_total)) "the metadata has no total_counts_Negative column" else "total_counts_Negative is zero in every cell"
    remedy <- "Set allow_no_background = true to run with InSituType's floor, without a background term."
  } else {
    reason <- "the number of negative-control features is unknown, so the per-cell mean cannot be computed"
    remedy <- paste("Set negative_features to the panel's number of negative-control features,",
                    "or allow_no_background = true to run with InSituType's floor, without a background term.")
  }
  if (!allow_no_background) {
    stop(sprintf("%s: no negative-control counts (%s); InSituType cannot estimate a background. %s", dataset, reason, remedy))
  }
  message(sprintf("background: none (floor), %s (%s)", dataset, reason))
  list(neg = rep(0, n_cells), mode = "none (floor)")
}

# Read terminal parameters
opt <- parse_arguments(commandArgs(trailingOnly = TRUE))
args <- opt$positional
if (length(args) < 6) {
  stop(paste("Usage: run_insitutype.R <reference> <counts.csv> <metadata.csv> <top_F_selected_hvg_per_method.csv>",
             "<output folder> <normalization matrix>... [--negative_features <n>] [--control_features <tsv>]",
             "[--allow_no_background] [--dataset <name>]"))
}
dataset_name <- if (is.null(opt$dataset)) "dataset" else opt$dataset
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
ref_scale <- check_reference_scale(ref.avg, label = basename(reference_dataset_path))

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

# InSituType matches the negative-control means to the rows of the count matrix by position,
# so the metadata is put in the order of the count matrix, by cell id.
cell_order <- match(rownames(count.expr), rownames(norm.meta))
if (anyNA(cell_order)) {
  stop(sprintf("%s: %d of the %d cells of the count matrix are not in the metadata.",
               dataset_name, sum(is.na(cell_order)), nrow(count.expr)))
}
norm.meta <- norm.meta[cell_order, , drop = FALSE]

# Per-cell mean negative-control count: the total divided by the panel's number of
# negative-control features (params.negative_features, or the store's control-feature list).
control_features <- NULL
if (!is.null(opt$control_features)) {
  control_features <- read.delim(opt$control_features, stringsAsFactors = FALSE)
}
n_neg <- resolve_negative_features(opt$negative_features, control_features)
background <- resolve_background(norm.meta[["total_counts_Negative"]], n_neg$n, nrow(count.expr),
                                 allow_no_background = opt$allow_no_background, dataset = dataset_name)
negmean <- background$neg
names(negmean) <- rownames(norm.meta)
message(sprintf("Negative-control features: %d (source: %s); background: %s",
                n_neg$n, n_neg$source, background$mode))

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

# One row per normalization in <fraction>_HVG_insitutype_inputs.tsv, beside the annotations:
# the divisor, the background and the reference each call used.
inputs_log <- list()
log_inputs <- function(method, status, n_hvg, n_genes, slope) {
  data.frame(dataset = dataset_name, hvg_fraction = top_, method = method, status = status,
             cells = nrow(count.expr), hvgs = n_hvg, genes_used = n_genes,
             negative_features = n_neg$n, negative_features_source = n_neg$source,
             background = background$mode, background_slope = slope,
             reference = basename(reference_dataset_path), reference_types = ncol(ref.avg),
             reference_expressed_genes = sum(rowSums(ref.avg) > 0),
             reference_median_skewness = median(ref_scale["skew", ], na.rm = TRUE),
             reference_median_max_q99 = median(ref_scale["max_q99", ], na.rm = TRUE),
             stringsAsFactors = FALSE)
}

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
    inputs_log[[length(inputs_log) + 1]] <- log_inputs(method, "skipped: fewer than 10 shared genes",
                                                       length(hvg_list), length(common_genes), NA_real_)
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

  # negmean: the per-cell mean negative-control count resolved above (zero in every cell in
  # the no-background mode). The slope is the one InSituType fits (estimateBackground).
  cell_mean <- Matrix::rowMeans(count.expr.small)
  slope <- if (background$mode == "regression") sum(negmean * cell_mean) / sum(cell_mean^2) else NA_real_

  sup <- insitutypeML(
    x = count.expr.small,
    neg = negmean, 
    reference_profiles = ref.avg[common_genes,]
  )
  inputs_log[[length(inputs_log) + 1]] <- log_inputs(method, "annotated", length(hvg_list),
                                                     length(common_genes), slope)

  # Annotate the CosMx dataset
  annotation <- data.frame(sup$clust)

  write.table(annotation, 
              paste0(output_csv_path, '/', top_, '_HVG_', method, '_annotation.csv'), 
              sep = ',', row.names = T, col.names = NA, quote = F)

  # unique_cell_types <- unique(c(unique_cell_types, unique(sup$clust)))
}

if (length(inputs_log) > 0) {
  write.table(do.call(rbind, inputs_log),
              paste0(output_csv_path, '/', top_, '_HVG_insitutype_inputs.tsv'),
              sep = '\t', row.names = FALSE, quote = FALSE)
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
