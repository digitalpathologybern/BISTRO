library(GOfuncR)
library(ggplot2)
library(dplyr)
library(tidyr)
library(msigdbr)
library(xml2)
library(XML)

# Read terminal parameters
args <- commandArgs(trailingOnly = TRUE)
genes_csv <- args[1]
output_plot_path <- args[2]
output_csv_path <- args[3]

# Read genes csv
filename <- strsplit(genes_csv, split = "/")[[1]][length(strsplit(genes_csv, split = "/")[[1]])]
filename <- strsplit(filename, split = "_")[[1]][2]
genes <- read.csv(genes_csv, row.names = 1)

# Bring the colnames to a column
genes <- data.frame(genes)
genes$gene_ids <- rownames(genes)

# ---- MSigDB hallmark gene sets (collection H) ----
hallmarks <- msigdbr(species="Homo sapiens", collection = "H")

# Gene symbols in the form used by the HVG (highly variable gene) tables, one
# row per gene and gene set
hallmarks <- hallmarks %>%
    mutate(gene_symbol = gsub("[-/ :_]", ".", gene_symbol)) %>%
    distinct(gs_name, gene_symbol, .keep_all = TRUE) %>%
    group_by(gs_name) %>%
    mutate(total_n_genes = n()) %>%
    ungroup()

results <- list()
for (i in 1:(ncol(genes)-1)){
    method <- colnames(genes)[i]
    input_genes <- genes$gene_ids[as.logical(genes[,i])]
    
    # Create a dataframe for this method
    method_data <- hallmarks %>%
      filter(gene_symbol %in% input_genes) %>%  # Filter for input genes
      distinct(gs_name, gene_symbol, .keep_all = TRUE) %>%
      group_by(gs_name, total_n_genes) %>%
      summarise(
        total_genes_overlap = n(),
        .groups = 'drop'
      ) %>%
      mutate(
        percentage_overlap = (total_genes_overlap / total_n_genes) * 100,
        method = method
      ) %>%
      arrange(desc(percentage_overlap))
  
    # Add this method's data to the results list
    results[[method]] <- method_data
}

combined_stats <- bind_rows(results)

write.table(combined_stats, paste0(output_csv_path, '/pathway_analysis_top_', filename, '_HVG_Hallmarks.csv'), sep = ",", row.names = FALSE)

# Plot the data with ontologies on the y-axis and methods on the x-axis
ggplot(combined_stats, aes(x = method, y = gs_name, color = method, size = percentage_overlap)) +
  geom_point(alpha = 0.7) +
  scale_size_continuous(name = "Percentage of Overlap", range = c(2, 10)) + 
  scale_x_discrete(expand = expansion(mult = c(0.01, 0.01))) +  # Adjust spacing if needed
  coord_cartesian(clip = "off") +  # Allow plot elements to extend beyond plot area
  labs(
    x = "Normalization Method",
    y = "Hallmark",
    title = "Percentage of detected HVGs in Hallmarks"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),  # Rotate x-axis labels
    plot.title = element_text(hjust = 0.5),             # Center the plot title
    plot.margin = margin(t = 20, r = 20, b = 50, l = 20),  # Adjust margins for space
    panel.background = element_rect(fill = "white", color = NA),  # White panel background
    plot.background = element_rect(fill = "white", color = NA),   # White plot background
    legend.background = element_rect(fill = "white", color = NA)  # White legend background
  )

ggsave(paste0(output_plot_path, '/Pathway_analysis_top_', filename, 'HVG_Hallmarks.png'), width = 15, height = 25, limitsize = FALSE)


# ---- MSigDB collection C4, subcollection 3CA ----
hallmarks <- msigdbr(species = "Homo sapiens", collection = "C4", subcollection = "3CA")

# Gene symbols in the form used by the HVG tables, one row per gene and gene set
hallmarks <- hallmarks %>%
    mutate(gene_symbol = gsub("[-/ :_]", ".", gene_symbol)) %>%
    distinct(gs_name, gene_symbol, .keep_all = TRUE) %>%
    group_by(gs_name) %>%
    mutate(total_n_genes = n()) %>%
    ungroup()

results <- list()
for (i in 1:(ncol(genes)-1)){
    method <- colnames(genes)[i]
    input_genes <- genes$gene_ids[as.logical(genes[,i])]
    
    # Create a dataframe for this method
    method_data <- hallmarks %>%
      filter(gene_symbol %in% input_genes) %>%
      distinct(gs_name, gene_symbol, .keep_all = TRUE) %>%
      group_by(gs_name, total_n_genes) %>%
      summarise(
        total_genes_overlap = n(),
        .groups = 'drop'
      ) %>%
      mutate(
        percentage_overlap = (total_genes_overlap / total_n_genes) * 100,
        method = method
      ) %>%
      arrange(desc(percentage_overlap))
  
    # Add this method's data to the results list
    results[[method]] <- method_data
}


combined_stats <- bind_rows(results)

write.table(combined_stats, paste0(output_csv_path, '/pathway_analysis_top_', filename, '_HVG_CellAtlas.csv'), sep = ",", row.names = FALSE)

# Plot the data with ontologies on the y-axis and methods on the x-axis
ggplot(combined_stats, aes(x = method, y = gs_name, color = method, size = percentage_overlap)) +
  geom_point(alpha = 0.7) +
  scale_size_continuous(name = "Percentage of Overlap", range = c(2, 10)) + 
  scale_x_discrete(expand = expansion(mult = c(0.01, 0.01))) +  # Adjust spacing if needed
  coord_cartesian(clip = "off") +  # Allow plot elements to extend beyond plot area
  labs(
    x = "Normalization Method",
    y = "Cell type pathway",
    title = "Percentage of detected HVGs in Cell types pathways"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),  # Rotate x-axis labels
    plot.title = element_text(hjust = 0.5),             # Center the plot title
    plot.margin = margin(t = 20, r = 20, b = 50, l = 20),  # Adjust margins for space
    panel.background = element_rect(fill = "white", color = NA),  # White panel background
    plot.background = element_rect(fill = "white", color = NA),   # White plot background
    legend.background = element_rect(fill = "white", color = NA)  # White legend background
  )

ggsave(paste0(output_plot_path, '/Pathway_analysis_top_', filename, 'HVG_CellAtlas.png'), width = 15, height = 25, limitsize = FALSE)
