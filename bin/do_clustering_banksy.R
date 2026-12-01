library(Banksy) # Banksy must be loaded before Seurat
library(Seurat)
library(SpatialPCA)
library(clustree)
library(SeuratWrappers)
library(dplyr)
library(tidyr)
library(ggplot2)
library(RColorBrewer)
library(scatterpie)

# System libraries needed at load time: libxml2, GLPK, ImageMagick.

npcs <- 25
npcs_small <- 25

# Read terminal parameters
args <- commandArgs(trailingOnly = TRUE)
count_matrix_path <- args[1]
metadata_matrix_path <- args[2]
hvg_csv_path <- args[3]
output_csv_path <- args[4]
output_plot_path <- args[5]
use_global <- args[6]

# All remaining arguments are the normalized matrices or annotations
remaining_paths <- args[7:length(args)]

# Separate norm matrices and annotation files by recognizing naming patterns
norm_matrices_path <- remaining_paths[grepl("_filtered_filtered_counts_", remaining_paths)]  # Norm matrices have 'counts' in the name
annotation_files_path <- remaining_paths[grepl("_annotation", remaining_paths)]  # Annotation files have 'annotation' in the name

for (norm_matrix_path in norm_matrices_path) {

    filename <- strsplit(norm_matrix_path, split = "/")[[1]][length(strsplit(norm_matrix_path, split = "/")[[1]])]
    filename <- strsplit(filename, split = "_")[[1]][length(strsplit(filename, split = "_")[[1]])]
    method <- substr(filename, start = 1, stop = nchar(filename)-4)

    top_ <- strsplit(hvg_csv_path, split = "/")[[1]][length(strsplit(hvg_csv_path, split = "/")[[1]])]
    top_ <- strsplit(top_, split = "_")[[1]][2]

    # Load matrices
    count_matrix <- read.csv(count_matrix_path, header = TRUE, row.names = 1)
    norm_matrix <- read.csv(norm_matrix_path, header = TRUE, row.names = 1)
    norm_matrix <- na.omit(norm_matrix)
    hvg_csv <- read.csv(hvg_csv_path, header = TRUE, row.names = 1)
    meta <- read.csv(metadata_matrix_path, header = TRUE, row.names = 1)
    # Read the correct annotations
    for (annotations_path in annotation_files_path) {
        if (grepl(paste0(top_, '_HVG_', method), annotations_path)) {
            annotations <- read.csv(annotations_path, row.names = 1)
            break
        }
    }

    hvg <- rownames(hvg_csv[as.logical(hvg_csv[,method]),])

    # Create Seurat object
    seu <- CreateSeuratObject(counts = t(count_matrix), project = "cosmx", assay = "RNA")
    LayerData(seu, 'data') <- t(norm_matrix)
    VariableFeatures(seu) <- hvg
    if (use_global == '1'){
        seu[['x']] <- meta['CenterX_global_px']  + meta['fov_centerX'] / (0.12e-3)
        seu[['y']] <- meta['CenterY_global_px'] + meta['fov_centerY'] / (0.12e-3)
    } else {
        seu[['x']] <- meta['CenterX_global_px']
        seu[['y']] <- meta['CenterY_global_px']
    }
    seu[['CellType']] <- annotations['sup.clust']

    seu <- RunBanksy(seu, lambda = 0.2, verbose = TRUE, assay = "RNA", slot = "data", features = 'variable', k_geom = 15, dimx = 'x', dimy = 'y')
    seu <- RunPCA(seu, assay="BANKSY", npcs = npcs, features = hvg)
    seu <- FindNeighbors(seu, dims = 1:npcs)

    for (res in c(0.1, 0.25, 0.5, 0.75, 1, 1.2)) {

        seu <- FindClusters(seu, resolution = res)
        seu[[paste0('banksy_', res)]] <- seu[['seurat_clusters']]

    }

    # Save metadata with clustering results
    write.table(seu[[]], 
                paste0(output_csv_path, '/', 'top', top_, '_HVG_', method, '_', npcs,'pcs', '_clusters_banksy.csv'), 
                sep = ',', row.names = T, col.names = NA, quote = F)


}
