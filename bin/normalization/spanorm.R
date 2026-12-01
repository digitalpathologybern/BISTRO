library(SpaNorm)
library(SpatialExperiment)
library(ggplot2)
library(dplyr)
library(Matrix)
library(data.table)
library(BiocParallel)

set.seed(0)


# ============================================================================
# The 'fov' column of the metadata CSV, the field of view (FOV) of each cell,
# is written by the assignFOV process (bin/preprocessing/assign_fov.py), which
# runs before the normalizations.
# The rasterization of pseudo-FOVs lives in:
#   utils/helpers.py -> rasterize_fov_grid()
#   bin/preprocessing/assign_fov.py
# ============================================================================


# Read terminal parameters
# Args: count_matrix, metadata, output_dir, separate_fovs, technology, transformation
args <- commandArgs(trailingOnly = TRUE)
count_matrix_path <- args[1]
metadata_matrix_path <- args[2]
output_csv_path <- args[3]
separate_fovs <- args[4]
technology <- args[5]
transformation <- args[6]

# Load count matrix
dt <- fread(count_matrix_path, check.names = FALSE)
cellnames <- dt[[1]]
dt[[1]] <- NULL

# Convert to numeric in-place (no copy)
for (j in seq_len(ncol(dt))) set(dt, j = j, value = as.numeric(dt[[j]]))

# Create a sparse matrix directly without transposing yet
counts <- as(as.matrix(dt), "dgCMatrix")
rownames(counts) <- as.character(cellnames)
rm(dt); gc()

# Transpose lazily (avoid double memory)
counts <- Matrix::t(counts)
gc()
message("Counts loaded: ", nrow(counts), " genes x ", ncol(counts), " cells")

# Load metadata (FOV column is already present from assign_fov.py)
meta <- read.csv(metadata_matrix_path)
meta_rownames <- read.csv(
  metadata_matrix_path, 
  check.names = FALSE,
  stringsAsFactors = FALSE,
  colClasses = c("character")
)
rownames(meta) <- meta_rownames[,1]
meta <- meta[,-1, drop = FALSE]

# Verify FOV column exists
if (!"fov" %in% colnames(meta)) {
  stop("ERROR: 'fov' column not found in metadata. Ensure assignFOV process has run.")
}

message("FOV identifiers loaded from metadata: ", length(unique(meta$fov)), " unique FOVs")


# Get input name 
filename <- strsplit(count_matrix_path, split = "/")[[1]][length(strsplit(count_matrix_path, split = "/")[[1]])]
filename <- strsplit(toString(filename), split='.csv')

# Create SpatialExperiment object. The coordinates are in micrometers:
# x_global_um / y_global_um on CosMx, x_local_um / y_local_um on Xenium and
# MERSCOPE.
if (technology == 'CosMx') {
    spe <- SpatialExperiment(
        assay = list(counts = counts),
        colData = meta,
        spatialCoordsNames = c("x_global_um", "y_global_um")
    )
    sampling <- 0.3
} else if (technology == 'Xenium') {
    spe <- SpatialExperiment(
        assay = list(counts = counts),
        colData = meta,
        spatialCoordsNames = c("x_local_um", "y_local_um")
    )
    sampling <- 1
} else if (technology == 'MERSCOPE') {
    spe <- SpatialExperiment(
        assay = list(counts = counts),
        colData = meta,
        spatialCoordsNames = c("x_local_um", "y_local_um")
    )
    sampling <- 1
}

# Precompute size factors
spe <- fastSizeFactors(spe)

# ============================================================================
# SpaNorm-specific FOV merging: a new group opens only once the current one
# holds at least 300 cells, so small FOVs join the preceding group and a small
# first FOV joins the ones after it.
# This merging is NOT applied to the pipeline-wide FOV assignments
# (handled by assign_fov.py with no merging), only to SpaNorm's internal
# per-FOV processing.
# ============================================================================
if (separate_fovs == "1") {
    min_cells_spanorm <- 300
    fov_counts <- as.data.frame(table(meta$fov))
    colnames(fov_counts) <- c("fov_id", "cell_count")
    fov_counts$fov_id <- as.integer(as.character(fov_counts$fov_id))
    fov_counts <- fov_counts[order(fov_counts$fov_id), ]

    fov_remap <- list()
    current_group <- -1
    group_cells <- 0

    for (i in seq_len(nrow(fov_counts))) {
        fov_id <- fov_counts$fov_id[i]
        count <- fov_counts$cell_count[i]
        if (current_group < 0 ||
            (count >= min_cells_spanorm && group_cells >= min_cells_spanorm)) {
            current_group <- current_group + 1
            group_cells <- 0
        }
        fov_remap[[as.character(fov_id)]] <- current_group
        group_cells <- group_cells + count
    }

    original_n_fovs <- length(unique(spe$fov))
    spe$fov <- sapply(as.character(spe$fov), function(x) fov_remap[[x]])
    merged_n_fovs <- length(unique(spe$fov))
    message("SpaNorm FOV merging: ", original_n_fovs, " -> ", merged_n_fovs,
            " FOVs (min_cells=", min_cells_spanorm, ")")

    assay(spe, 'logcounts') <- counts(spe)

    # Get unique FOVs (from the merged fov column)
    fov_list <- sort(unique(spe$fov))
    message("Processing ", length(fov_list), " FOVs separately")

    # 1. Prepare: Get the full list of column indices sorted by FOV
    all_cell_indices <- seq_len(ncol(spe))
    cell_order_map <- order(spe$fov) 
    original_col_indices <- all_cell_indices[cell_order_map]
    combined_logcounts_matrix <- matrix(NA, nrow=nrow(spe), ncol=ncol(spe)) 

    # 2. Process the FOVs one by one, with a checkpoint per FOV
    pub_dir <- Sys.getenv("SPANORM_CHECKPOINT_DIR", output_csv_path)

    # The checkpoint directory is keyed by the transformation. spaNormLog and
    # spaNormPearson run at the same time and receive the same
    # SPANORM_CHECKPOINT_DIR from the workflow. Each process names its
    # checkpoints fov_<N>.rds, reads back the ones it finds and removes its
    # directory when it finishes, so each transformation has a directory of
    # its own.
    ckpt_dir <- file.path(pub_dir, paste0("spanorm_checkpoints_", transformation))
    dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)
    cat(sprintf("Checkpoint directory: %s\n", ckpt_dir))
    flush.console()

    logcounts_list <- list()

    for (i in seq_along(fov_list)) {
        fov <- fov_list[i]
        ckpt_file <- file.path(ckpt_dir, paste0("fov_", fov, ".rds"))

        # A FOV whose checkpoint reads back is not refitted; an unreadable
        # checkpoint is removed and the FOV is refitted.
        ckpt_ok <- FALSE
        if (file.exists(ckpt_file)) {
            restored <- tryCatch(readRDS(ckpt_file), error = function(e) NULL)
            if (is.null(restored)) {
                cat(sprintf("  [%d/%d] FOV %s: checkpoint unreadable, refitting\n",
                            i, length(fov_list), fov))
                unlink(ckpt_file)
            } else {
                cat(sprintf("  [%d/%d] FOV %s: loading from checkpoint\n",
                            i, length(fov_list), fov))
                logcounts_list[[as.character(fov)]] <- restored
                ckpt_ok <- TRUE
            }
        }
        if (ckpt_ok) {
            next
        }

        cat(sprintf("[%d/%d] FOV %s: processing (%d cells) ...\n",
                    i, length(fov_list), fov, sum(spe$fov == fov)))
        flush.console()

        fov_cols <- spe$fov == fov
        current_counts <- spe[, fov_cols]

        if (sum(fov_cols) < 1000) {
            current_counts <- SpaNorm(current_counts, sample.p = sampling,
                                      df.tps = 3, adj.method = transformation)
        } else {
            current_counts <- tryCatch({
                SpaNorm(current_counts, sample.p = sampling,
                        adj.method = transformation)
            }, error = function(e) {
                cat(sprintf("  Retrying FOV %s with df.tps = 3\n", fov))
                flush.console()
                SpaNorm(current_counts, sample.p = sampling,
                        df.tps = 3, adj.method = transformation)
            })
        }

        normalized_logcounts <- assay(current_counts, "logcounts")

        # Save checkpoint
        saveRDS(normalized_logcounts, ckpt_file)
        cat(sprintf("  Checkpoint saved: %s\n", basename(ckpt_file)))
        flush.console()

        logcounts_list[[as.character(fov)]] <- normalized_logcounts
        rm(current_counts, normalized_logcounts); gc()
    }

    # Remove the checkpoint directory of this transformation once every FOV
    # is done.
    unlink(ckpt_dir, recursive = TRUE)
    cat(sprintf("All FOVs complete, checkpoints cleaned up (%s)\n",
                basename(ckpt_dir)))
    flush.console()

    # 3. Merge the per-FOV matrices and assign them to the object once
    combined_matrix <- do.call(cbind, logcounts_list[as.character(unique(spe$fov))])

    original_colnames <- colnames(spe)
    combined_colnames <- colnames(combined_matrix)

    match_indices <- match(original_colnames, combined_colnames)
    final_logcounts_matrix <- combined_matrix[, match_indices]

    # Assign to the main object
    assay(spe, 'logcounts') <- final_logcounts_matrix 
    print("Completed assignment of all logcounts to spe object.")
    
} else {

spe <- SpaNorm(spe, sample.p = 0.35, adj.method = transformation)

}

# Save data matrix
write.table(t(as.matrix(logcounts(spe))), 
            paste0(output_csv_path, '/', filename, '_spanorm-', transformation ,'.csv'),
            sep = ',', 
            row.names = TRUE,
            col.names = NA,
            quote = FALSE)