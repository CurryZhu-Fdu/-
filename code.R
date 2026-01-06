# Single-cell RNA-seq Analysis: Young vs Aged Dental Pulp
# Preprocessing pipeline with quality control, batch correction, and doublet filtering

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(harmony)

# Configuration
data_dir <- "path/to/data"
output_dir <- "path/to/output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Sample information
sample_ids <- c("GSM8452929_Control2", "GSM8452930_Control1", "GSM8452931_Control3",  # Young
                "GSM8452932_Control6", "GSM8452933_Control5", "GSM8452934_Control7")   # Aged

group_info <- data.frame(
  sample_id = sample_ids,
  group = c(rep("Young", 3), rep("Aged", 3)),
  stringsAsFactors = FALSE
)

# Load data
seurat_list <- list()
for (sample_id in sample_ids) {
  file_paths <- list(
    barcodes = file.path(data_dir, sample_id, "barcodes.tsv.gz"),
    features = file.path(data_dir, sample_id, "features.tsv.gz"),
    matrix = file.path(data_dir, sample_id, "matrix.mtx.gz")
  )
  
  if (!all(file.exists(unlist(file_paths)))) {
    stop("Missing files for: ", sample_id)
  }
  
  counts <- ReadMtx(
    mtx = file_paths$matrix,
    cells = file_paths$barcodes,
    features = file_paths$features,
    feature.column = 2,
    cell.column = 1
  )
  
  seurat_obj <- CreateSeuratObject(
    counts = counts,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )
  
  seurat_obj$group <- group_info$group[group_info$sample_id == sample_id]
  seurat_list[[sample_id]] <- seurat_obj
}

# Merge samples
merged_seurat <- merge(
  x = seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "dental_pulp"
)

# Quality control
merged_seurat[["percent.mt"]] <- PercentageFeatureSet(merged_seurat, pattern = "^MT-|^mt-")
merged_seurat[["percent.rb"]] <- PercentageFeatureSet(merged_seurat, pattern = "^RPS|^RPL|^RpS|^RpL")

merged_seurat <- subset(
  merged_seurat,
  subset = nFeature_RNA > 500 & nFeature_RNA < 6000 & percent.mt < 20 & percent.rb > 10
)

# Normalization and scaling
merged_seurat <- NormalizeData(merged_seurat, normalization.method = "LogNormalize", scale.factor = 10000)
merged_seurat <- FindVariableFeatures(merged_seurat, selection.method = "vst", nfeatures = 2000)
merged_seurat <- ScaleData(merged_seurat, features = VariableFeatures(merged_seurat))

# PCA and Harmony batch correction
merged_seurat <- RunPCA(merged_seurat, features = VariableFeatures(merged_seurat), npcs = 30)
merged_seurat$orig.ident <- as.factor(merged_seurat$orig.ident)

merged_seurat <- RunHarmony(
  object = merged_seurat,
  group.by.vars = "orig.ident",
  dims.use = 1:15,
  max.iter.harmony = 30
)

# UMAP and clustering
merged_seurat <- RunUMAP(merged_seurat, reduction = "harmony", dims = 1:15, seed.use = 1234)
merged_seurat <- FindNeighbors(merged_seurat, reduction = "harmony", dims = 1:15)
merged_seurat <- FindClusters(merged_seurat, resolution = 0.5, random.seed = 1234)

# Doublet detection
if (packageVersion("Seurat") >= "5.0.0") {
  if (length(Layers(merged_seurat, assay = "RNA")) > 1) {
    merged_seurat <- JoinLayers(object = merged_seurat, assay = "RNA")
  }
}

merged_seurat$log10GenesPerUMI <- log10(merged_seurat$nFeature_RNA) / log10(merged_seurat$nCount_RNA)

# Calculate max gene percentage
n_cells <- ncol(merged_seurat)
batch_size <- 3000
percent_largest_gene <- numeric(n_cells)
names(percent_largest_gene) <- colnames(merged_seurat)

for (i in seq(1, n_cells, batch_size)) {
  start_idx <- i
  end_idx <- min(i + batch_size - 1, n_cells)
  cells_batch <- colnames(merged_seurat)[start_idx:end_idx]
  
  if (packageVersion("Seurat") >= "5.0.0") {
    counts_batch <- LayerData(merged_seurat, assay = "RNA", layer = "counts")[, cells_batch, drop = FALSE]
  } else {
    counts_batch <- GetAssayData(merged_seurat, assay = "RNA", slot = "counts")[, cells_batch, drop = FALSE]
  }
  
  max_expr_per_cell <- apply(counts_batch, 2, max)
  percent_largest_gene[start_idx:end_idx] <- (max_expr_per_cell / merged_seurat$nCount_RNA[start_idx:end_idx]) * 100
}

merged_seurat$percent.largest.gene <- percent_largest_gene

# Doublet classification
scale_safe <- function(x) {
  rng <- diff(range(x, na.rm = TRUE))
  if (rng == 0 || is.na(rng)) return(rep(0, length(x)))
  (x - min(x, na.rm = TRUE)) / rng
}

samples <- unique(merged_seurat$orig.ident)
doublet_calls <- rep("Singlet", n_cells)
doublet_scores <- rep(0, n_cells)
names(doublet_calls) <- names(doublet_scores) <- colnames(merged_seurat)

for (s in samples) {
  cells_s <- colnames(merged_seurat)[merged_seurat$orig.ident == s]
  meta_s <- merged_seurat@meta.data[cells_s, , drop = FALSE]
  n_s <- length(cells_s)
  
  doublet_rate <- ifelse(n_s < 3000, 0.05, ifelse(n_s < 8000, 0.075, 0.1))
  
  doublet_score <- 0.4 * scale_safe(meta_s$nFeature_RNA) +
    0.4 * scale_safe(meta_s$nCount_RNA) +
    0.2 * (1 - scale_safe(meta_s$log10GenesPerUMI))
  
  score_thr <- quantile(doublet_score, 1 - doublet_rate, na.rm = TRUE)
  is_doublet <- doublet_score > score_thr
  
  doublet_calls[cells_s[is_doublet]] <- "Doublet"
  doublet_scores[cells_s] <- doublet_score
}

merged_seurat$doublet_classification <- doublet_calls
merged_seurat$doublet_score <- doublet_scores

# Filter singlets
singlet_cells <- colnames(merged_seurat)[merged_seurat$doublet_classification == "Singlet"]

# Create final object
if (packageVersion("Seurat") >= "5.0.0") {
  singlet_counts <- LayerData(merged_seurat, assay = "RNA", layer = "counts")[, singlet_cells, drop = FALSE]
} else {
  singlet_counts <- GetAssayData(merged_seurat, assay = "RNA", slot = "counts")[, singlet_cells, drop = FALSE]
}

seurat_final <- CreateSeuratObject(
  counts = singlet_counts,
  meta.data = merged_seurat@meta.data[singlet_cells, , drop = FALSE],
  project = "dental_pulp_filtered"
)

# Final processing
seurat_final <- NormalizeData(seurat_final)
seurat_final <- FindVariableFeatures(seurat_final, selection.method = "vst", nfeatures = 2000)
seurat_final <- ScaleData(seurat_final, features = VariableFeatures(seurat_final))
seurat_final <- RunPCA(seurat_final, features = VariableFeatures(seurat_final), npcs = 30)
seurat_final$orig.ident <- as.factor(seurat_final$orig.ident)

seurat_final <- RunHarmony(seurat_final, group.by.vars = "orig.ident", dims.use = 1:15, max.iter.harmony = 30)
seurat_final <- RunUMAP(seurat_final, reduction = "harmony", dims = 1:15, seed.use = 1234)
seurat_final <- FindNeighbors(seurat_final, reduction = "harmony", dims = 1:15)
seurat_final <- FindClusters(seurat_final, resolution = 0.5, random.seed = 1234)

# Save results
saveRDS(seurat_final, file.path(output_dir, "seurat_final.rds"))

# Generate plots
p1 <- DimPlot(seurat_final, reduction = "umap", label = TRUE, pt.size = 0.6)
p2 <- DimPlot(seurat_final, reduction = "umap", group.by = "group", pt.size = 0.6)
p3 <- DimPlot(seurat_final, reduction = "umap", group.by = "orig.ident", pt.size = 0.6)

final_plot <- (p1 | p2) / p3
ggsave(file.path(output_dir, "final_umap.png"), final_plot, width = 16, height = 12, dpi = 300)



# Differential Gene Analysis for Dental Pulp Single-cell Data
# Comparison between young and aged groups

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)
library(tidyr)
library(tibble)
library(ggrepel)

# Configuration
input_file <- "path/to/seurat_object.rds"
output_dir <- "path/to/output/"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Load Seurat object
seurat_obj <- readRDS(input_file)

# Set identity to clusters
Idents(seurat_obj) <- "seurat_clusters"

# Find all cluster markers
all_markers <- FindAllMarkers(
  seurat_obj,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

# Save all markers
write.csv(all_markers, file.path(output_dir, "all_cluster_markers.csv"), row.names = FALSE)

# Significant markers
significant_markers <- all_markers %>%
  filter(p_val_adj < 0.05, avg_log2FC > 0.5)

# Top markers per cluster
top10_markers <- all_markers %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE) %>%
  arrange(cluster, desc(avg_log2FC))

# Group comparison: young vs aged
Idents(seurat_obj) <- "group"
group_deg <- FindMarkers(
  seurat_obj,
  ident.1 = "Young",
  ident.2 = "Aged",
  min.pct = 0.1,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

# Add gene names
group_deg <- group_deg %>%
  rownames_to_column("gene") %>%
  arrange(p_val_adj)

# Significant DEGs
sig_group_deg <- group_deg %>%
  filter(p_val_adj < 0.05, abs(avg_log2FC) > 0.5)

# Volcano plot
volcano_data <- group_deg %>%
  mutate(
    significance = case_when(
      p_val_adj < 0.05 & avg_log2FC > 0.5 ~ "Up",
      p_val_adj < 0.05 & avg_log2FC < -0.5 ~ "Down",
      TRUE ~ "NS"
    ),
    neg_log10_padj = -log10(p_val_adj)
  )

# Top genes for labeling
top_up <- volcano_data %>%
  filter(significance == "Up") %>%
  slice_max(order_by = avg_log2FC, n = 10)

top_down <- volcano_data %>%
  filter(significance == "Down") %>%
  slice_min(order_by = avg_log2FC, n = 10)

top_genes_volcano <- c(top_up$gene, top_down$gene)

p_volcano <- ggplot(volcano_data, aes(x = avg_log2FC, y = neg_log10_padj, color = significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "gray50") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
  scale_color_manual(values = c("Up" = "#E74C3C", "Down" = "#3498DB", "NS" = "gray70")) +
  labs(
    title = "Volcano Plot: Young vs Aged",
    x = "Log2 Fold Change",
    y = "-Log10 (adj P-value)",
    color = "Significance"
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))

if (length(top_genes_volcano) > 0) {
  p_volcano <- p_volcano +
    geom_text_repel(
      data = volcano_data %>% filter(gene %in% top_genes_volcano),
      aes(label = gene),
      size = 3,
      max.overlaps = 20
    )
}

ggsave(file.path(output_dir, "volcano_plot.png"), p_volcano, width = 12, height = 10, dpi = 300)

# Heatmap for top DEGs
top_up_genes <- sig_group_deg %>%
  filter(avg_log2FC > 0) %>%
  slice_max(order_by = avg_log2FC, n = 25) %>%
  pull(gene)

top_down_genes <- sig_group_deg %>%
  filter(avg_log2FC < 0) %>%
  slice_min(order_by = avg_log2FC, n = 25) %>%
  pull(gene)

top_deg_genes <- c(top_up_genes, top_down_genes)

if (length(top_deg_genes) > 0) {
  Idents(seurat_obj) <- "group"
  p_heatmap <- DoHeatmap(
    seurat_obj,
    features = top_deg_genes,
    group.by = "group",
    label = TRUE
  ) + scale_fill_gradientn(colors = c("blue", "white", "red"))
  
  ggsave(file.path(output_dir, "top_DEGs_heatmap.png"), p_heatmap, width = 12, height = 15, dpi = 300)
}

# Save results
write.csv(group_deg, file.path(output_dir, "all_DEGs.csv"), row.names = FALSE)
write.csv(sig_group_deg, file.path(output_dir, "significant_DEGs.csv"), row.names = FALSE)

cat("Analysis completed. Results saved to:", output_dir, "\n")



# Dental Pulp Single-cell Data Annotation and Visualization

library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(stringr)

# Configuration
input_path <- "path/to/seurat_object.rds"
output_dir <- "path/to/output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Load Seurat object
seurat_obj <- readRDS(input_path)

# Cell type annotation
cluster_annotation <- data.frame(
  cluster = as.character(0:13),
  cell_type = c(
    "Activated DPSCs",
    "Odontoblast Progenitors", 
    "T Lymphocytes",
    "Endothelial Cells",
    "Osteoblast Progenitors",
    "Neural Support/Glial Progenitors",
    "Endothelial Cells",
    "Core Dental Pulp Stem Cells (DPSCs)",
    "Smooth Muscle Cells",
    "Schwann Cells",
    "NK/Cytotoxic T Cells",
    "B Lymphocytes",
    "Neural Progenitor Cells",
    "Macrophages"
  ),
  marker_genes = c(
    "PDGFC, CYR61, ADAM12, FBN1",
    "GAP43, SYT1, WIF1, PTN",
    "TRAC, CD3D, CD8A, IL7R",
    "VWF, CD34, PECAM1, KDR, FLT1",
    "COL3A1, COL5A3, LOX, NOTCH3, TNC",
    "COCH, GPR37, CLDN10, SPON1",
    "VWF, CD34, PECAM1, TEK, FLT1",
    "DCN, IGFBP5, IGFBP6, TNC, MRC2",
    "ACTA2, MYH11, TAGLN, RGS5",
    "MBP, PLP1, MAG, MPZ, SOX8",
    "GZMB, PRF1, NKG7, KLRD1",
    "MS4A1, CD19, CD79A, PAX5",
    "SOX10, S100B, NGFR, ERBB3",
    "CD68, CD163, MRC1, IL1B"
  ),
  stringsAsFactors = FALSE
)

# Add cell type annotation
seurat_obj$seurat_clusters <- as.character(seurat_obj$seurat_clusters)
seurat_obj$cell_type <- NA

for (i in 1:nrow(cluster_annotation)) {
  cluster_id <- cluster_annotation$cluster[i]
  cell_type_name <- cluster_annotation$cell_type[i]
  cells_in_cluster <- colnames(seurat_obj)[seurat_obj$seurat_clusters == cluster_id]
  
  if (length(cells_in_cluster) > 0) {
    seurat_obj$cell_type[cells_in_cluster] <- cell_type_name
  }
}

# UMAP plots
p1 <- DimPlot(seurat_obj, group.by = "seurat_clusters", label = TRUE) +
  ggtitle("Original Clusters")

p2 <- DimPlot(seurat_obj, group.by = "cell_type", label = TRUE) +
  ggtitle("Annotated Cell Types")

p3 <- DimPlot(seurat_obj, group.by = "group") +
  ggtitle("Experimental Groups")

combined_plot <- (p1 | p2) / p3
ggsave(file.path(output_dir, "combined_umap.pdf"), combined_plot, width = 12, height = 10)

# Cell proportion plot
prop_data <- as.data.frame(table(seurat_obj$cell_type, seurat_obj$group))
colnames(prop_data) <- c("cell_type", "group", "count")

prop_plot <- prop_data %>%
  group_by(group) %>%
  mutate(percent = count / sum(count) * 100) %>%
  ggplot(aes(x = group, y = percent, fill = cell_type)) +
  geom_bar(stat = "identity", position = "stack") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Cell Type Proportion by Group", x = "Group", y = "Percentage")

ggsave(file.path(output_dir, "cell_proportion.pdf"), prop_plot, width = 10, height = 6)

# Marker visualization
all_markers <- unlist(strsplit(cluster_annotation$marker_genes, ", "))
all_markers <- gsub(" ", "", all_markers)
markers_to_plot <- intersect(unique(all_markers), rownames(seurat_obj))

# DotPlot
p_dot <- DotPlot(seurat_obj, features = markers_to_plot, group.by = "cell_type") +
  RotatedAxis() +
  ggtitle("Marker Gene Expression")

ggsave(file.path(output_dir, "marker_dotplot.pdf"), p_dot, width = 14, height = 7)

# Save annotated object
saveRDS(seurat_obj, file.path(output_dir, "annotated_seurat.rds"))

cat("Analysis completed. Results saved to:", output_dir, "\n")




# CytoTRACE2 Analysis for Dental Pulp Single-cell Data
# Young vs Aged Group Comparison

library(plyr)
library(dplyr)
library(Seurat)
library(CytoTRACE2)
library(parallel)
library(data.table)
library(ggplot2)
library(viridis)
library(ggrepel)
library(tibble)
library(reshape2)

# Configuration
params <- list(
  seurat_path = "path/to/seurat_object.rds",
  species = "human",
  n_hvgs = 2000,
  batch_size = 500,
  smooth_batch_size = 500,
  ncores = 4,
  parallelize_models = TRUE,
  parallelize_smoothing = TRUE,
  seed = 123,
  slot_type = "counts"
)

# Load Seurat object
seurat_obj <- readRDS(params$seurat_path)

# Extract highly variable genes
hvgs <- VariableFeatures(seurat_obj)
if (length(hvgs) >= params$n_hvgs) {
  hvgs <- head(hvgs, params$n_hvgs)
} else {
  warning("Using all available HVGs: ", length(hvgs))
}

# Prepare expression matrix
expr_matrix <- GetAssayData(seurat_obj, assay = "RNA", layer = params$slot_type)[hvgs, ]
expr_matrix <- as.data.frame(expr_matrix)

# Validate data
if (any(duplicated(rownames(expr_matrix)))) stop("Duplicated gene names!")
if (any(duplicated(colnames(expr_matrix)))) stop("Duplicated cell names!")

init_order <- colnames(expr_matrix)

# Generate subsamples
n_cells <- ncol(expr_matrix)
chunk <- ceiling(n_cells / params$batch_size)
if (chunk > 1) {
  subsamples <- split(seq_len(n_cells), sample(factor(seq_len(n_cells) %% chunk)))
} else {
  subsamples <- list(seq_len(n_cells))
}

# Adjust cores for Windows
if (params$parallelize_smoothing || params$parallelize_models) {
  if (Sys.info()["sysname"] == "Windows") {
    params$ncores <- 1
  }
}
nc <- params$ncores

# Load parameter dictionary
parameter_dict <- readRDS(system.file("extdata", "parameter_dict_19.rds", package = "CytoTRACE2"))

# Subsample processing function
subsample_processing_f <- function(subsample) {
  dt <- expr_matrix[, subsample]
  input_data <- preprocessData(dt, params$species)
  ranked_data <- input_data[[1]]
  log2_data <- input_data[[2]]
  count_cells_few_genes <- input_data[[3]]
  
  gene_names <- colnames(ranked_data)
  cell_names <- rownames(ranked_data)
  
  predicted_df <- predictData(parameter_dict, ranked_data, log2_data, params$parallelize_models, ncores = nc)
  predicted_df <- predicted_df[cell_names, ]
  
  num_genes <- ncol(log2_data)
  dispersion_index <- sapply(1:num_genes, function(i) CytoTRACE2:::disp_fn(log2_data[, i]))
  top_genes <- gene_names[order(dispersion_index, decreasing = TRUE)[1:min(1000, num_genes)]]
  
  smoothScore <- smoothData(
    log2_data, predicted_df, top_genes, ncores = nc,
    smooth_batch_size = params$smooth_batch_size,
    parallelize_smoothing = params$parallelize_smoothing,
    seed = params$seed
  )
  
  smoothScore <- smoothScore[cell_names]
  predicted_df$preKNN_CytoTRACE2_Score <- smoothScore
  
  if (nrow(log2_data) <= 10) {
    predicted_df$CytoTRACE2_Potency <- predicted_df$preKNN_CytoTRACE2_Potency
    predicted_df$CytoTRACE2_Score <- predicted_df$preKNN_CytoTRACE2_Score
  } else {
    predicted_df <- binData(predicted_df)
    predicted_df <- predicted_df[cell_names, ]
    
    if (nrow(log2_data) <= 100 || sd(log2_data) == 0) {
      predicted_df$CytoTRACE2_Potency <- predicted_df$preKNN_CytoTRACE2_Potency
      predicted_df$CytoTRACE2_Score <- predicted_df$preKNN_CytoTRACE2_Score
    } else {
      predicted_df <- smoothDatakNN(log2_data, predicted_df, params$seed, nc)
      predicted_df <- predicted_df[cell_names, ]
    }
  }
  
  list(
    predicted_df = predicted_df,
    count_cells_few_genes = count_cells_few_genes
  )
}

# Run analysis
if (params$ncores == 1 || Sys.info()["sysname"] == "Windows") {
  batch_results <- lapply(subsamples, subsample_processing_f)
} else {
  cl <- makeCluster(params$ncores)
  clusterEvalQ(cl, {
    library(CytoTRACE2)
    library(data.table)
    library(dplyr)
    library(plyr)
  })
  clusterExport(cl, varlist = c("expr_matrix", "params", "parameter_dict", "nc"), envir = environment())
  batch_results <- parLapply(cl, subsamples, subsample_processing_f)
  stopCluster(cl)
}

# Merge results
all_counts <- sapply(batch_results, `[[`, "count_cells_few_genes")
all_count_cells_few_genes <- sum(all_counts)
frac_cells_few_genes <- all_count_cells_few_genes / n_cells
if (frac_cells_few_genes >= 0.2) {
  warning("High fraction of cells with few genes")
}

predicted_dfs <- lapply(batch_results, `[[`, "predicted_df")
predicted_df <- do.call(rbind, predicted_dfs)
rownames(predicted_df) <- unlist(lapply(subsamples, function(x) colnames(expr_matrix)[x]))
predicted_df <- predicted_df[init_order, ]

predicted_df$CytoTRACE2_Relative <- (predicted_df$CytoTRACE2_Score - min(predicted_df$CytoTRACE2_Score)) / 
  (max(predicted_df$CytoTRACE2_Score) - min(predicted_df$CytoTRACE2_Score))

predicted_df <- predicted_df[c("CytoTRACE2_Score", "CytoTRACE2_Potency", "CytoTRACE2_Relative", 
                               "preKNN_CytoTRACE2_Score", "preKNN_CytoTRACE2_Potency")]

# Add to Seurat object
predicted_df <- predicted_df[colnames(seurat_obj), ]
seurat_obj <- AddMetaData(object = seurat_obj, metadata = predicted_df)

# Group comparison
young_obj <- subset(seurat_obj, group == "Young")
old_obj <- subset(seurat_obj, group == "Aged")

# Statistics
calc_potency_ratio <- function(obj, group_name) {
  meta <- obj@meta.data
  total <- nrow(meta)
  high <- sum(meta$CytoTRACE2_Relative >= 0.5, na.rm = TRUE)
  low <- sum(meta$CytoTRACE2_Relative <= 0.3, na.rm = TRUE)
  
  data.frame(
    Group = group_name,
    Total_Cells = total,
    High_Potency_Count = high,
    High_Potency_Percent = round(high/total*100, 2),
    Low_Potency_Count = low,
    Low_Potency_Percent = round(low/total*100, 2)
  )
}

young_ratio <- calc_potency_ratio(young_obj, "Young")
old_ratio <- calc_potency_ratio(old_obj, "Aged")
ratio_stats <- rbind(young_ratio, old_ratio)

# Visualization
# UMAP
p_umap_young <- DimPlot(young_obj, reduction = "umap", color.by = "CytoTRACE2_Score", 
                        cols = viridis(100), pt.size = 0.5) +
  ggtitle("Young Group - CytoTRACE2 Score")

p_umap_old <- DimPlot(old_obj, reduction = "umap", color.by = "CytoTRACE2_Score", 
                      cols = viridis(100), pt.size = 0.5) +
  ggtitle("Aged Group - CytoTRACE2 Score")

# Density plot
young_data <- data.frame(Score = young_obj$CytoTRACE2_Score, Group = "Young")
old_data <- data.frame(Score = old_obj$CytoTRACE2_Score, Group = "Aged")
density_data <- rbind(young_data, old_data)

p_density <- ggplot(density_data, aes(x = Score, color = Group, fill = Group)) +
  geom_density(alpha = 0.3) +
  scale_color_manual(values = c("Young" = "#FF6B6B", "Aged" = "#45B7D1")) +
  scale_fill_manual(values = c("Young" = "#FF6B6B", "Aged" = "#45B7D1")) +
  labs(title = "Young vs Aged - Potency Score Distribution", 
       x = "CytoTRACE Score", y = "Density") +
  theme_minimal()

# Save results
output_dir <- "path/to/output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(seurat_obj, file.path(output_dir, "cytotrace2_results.rds"))
ggsave(file.path(output_dir, "umap_young.pdf"), p_umap_young, width = 10, height = 8)
ggsave(file.path(output_dir, "umap_old.pdf"), p_umap_old, width = 10, height = 8)
ggsave(file.path(output_dir, "density_comparison.pdf"), p_density, width = 10, height = 6)

write.csv(ratio_stats, file.path(output_dir, "potency_ratio_stats.csv"), row.names = FALSE)

cat("Analysis completed. Results saved to:", output_dir, "\n")



# Per-Sample CytoTRACE2 Analysis and Differential Gene Analysis

library(plyr)
library(dplyr)
library(Seurat)
library(CytoTRACE2)
library(parallel)
library(data.table)
library(ggplot2)
library(viridis)
library(ggrepel)
library(tibble)
library(reshape2)

# Configuration
base_dir <- "path/to/data"
out_dir <- file.path(base_dir, "cytotrace2_analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Load Seurat object
seurat_obj_all <- readRDS(file.path(base_dir, "seurat_object.rds"))

# Per-sample visualization
sample_stats <- seurat_obj_all@meta.data %>%
  mutate(
    Potency_Level = case_when(
      CytoTRACE2_Score >= 0.5 ~ "High Potency",
      CytoTRACE2_Score <= 0.3 ~ "Low Potency",
      TRUE ~ "Medium Potency"
    ),
    Sample_Group = paste0(group, "_", sample_short)
  ) %>%
  group_by(Sample_Group, Potency_Level) %>%
  summarise(Cell_Count = n(), .groups = "drop") %>%
  mutate(Percentage = round(Cell_Count / sum(Cell_Count) * 100, 1))

p_sample_ratio <- ggplot(sample_stats, aes(x = Sample_Group, y = Percentage, fill = Potency_Level)) +
  geom_col(alpha = 0.8, width = 0.7) +
  scale_fill_manual(values = c("#FF6B6B", "#4ECDC4", "#45B7D1")) +
  facet_wrap(~group, scales = "free_x", nrow = 1) +
  labs(title = "Per Sample - Potency Level Distribution", 
       x = "Sample", y = "Cell Percentage (%)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(out_dir, "sample_potency_distribution.pdf"), p_sample_ratio, width = 14, height = 6)

# Differential gene analysis
# Define high-potency cells
auto_threshold <- quantile(seurat_obj_all$CytoTRACE2_Score, 0.8)  # Top 20% as high potency

young_hp <- subset(seurat_obj_all, group == "Young" & CytoTRACE2_Score >= auto_threshold)
old_hp <- subset(seurat_obj_all, group == "Aged" & CytoTRACE2_Score >= auto_threshold)

if (ncol(young_hp) < 3 || ncol(old_hp) < 3) {
  warning("Insufficient high-potency cells. Using median threshold.")
  auto_threshold <- median(seurat_obj_all$CytoTRACE2_Score)
  young_hp <- subset(seurat_obj_all, group == "Young" & CytoTRACE2_Score >= auto_threshold)
  old_hp <- subset(seurat_obj_all, group == "Aged" & CytoTRACE2_Score >= auto_threshold)
}

# Merge and process
hp_combined <- merge(x = young_hp, y = old_hp, add.cell.ids = c("Young_HP", "Old_HP"))
hp_combined <- JoinLayers(hp_combined, assay = "RNA")
hp_combined <- NormalizeData(hp_combined)
hp_combined <- FindVariableFeatures(hp_combined, selection.method = "vst", nfeatures = 2000)
hp_combined <- ScaleData(hp_combined, features = rownames(hp_combined))

hp_combined$group <- ifelse(startsWith(colnames(hp_combined), "Young_HP"), "Young_HP", "Old_HP")
Idents(hp_combined) <- hp_combined$group

# Find markers
diff_genes <- FindMarkers(
  object = hp_combined,
  ident.1 = "Young_HP",
  ident.2 = "Old_HP",
  min.pct = 0.1,
  logfc.threshold = 0.25,
  test.use = "wilcox"
)

# Add gene names
diff_genes <- diff_genes %>%
  rownames_to_column("Gene") %>%
  mutate(
    log2FC = avg_log2FC,
    Significance = case_when(
      abs(log2FC) >= 0.5 & p_val_adj <= 0.01 ~ "Highly Significant",
      abs(log2FC) >= 0.25 & p_val_adj <= 0.05 ~ "Significant",
      TRUE ~ "Not Significant"
    )
  ) %>%
  arrange(p_val_adj)

# Volcano plot
volcano_data <- diff_genes %>%
  mutate(
    log2FC_clipped = pmax(pmin(log2FC, 5), -5),
    neg_log10_padj = -log10(p_val_adj),
    neg_log10_padj_clipped = pmin(neg_log10_padj, 30),
    Label = ifelse(Significance == "Highly Significant", Gene, ""),
    Color = case_when(
      Significance == "Highly Significant" & log2FC > 0 ~ "#E74C3C",
      Significance == "Highly Significant" & log2FC < 0 ~ "#3498DB",
      TRUE ~ "#BDC3C7"
    )
  )

p_volcano <- ggplot(volcano_data, aes(x = log2FC_clipped, y = neg_log10_padj_clipped, color = Color, label = Label)) +
  geom_point(alpha = 0.7, size = 1.5) +
  geom_text_repel(size = 3, max.overlaps = 20) +
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  scale_color_identity() +
  labs(title = "Volcano Plot: Young_HP vs Old_HP", 
       x = "log2(Fold Change)", y = "-log10(Adjusted P-value)") +
  theme_minimal()

ggsave(file.path(out_dir, "volcano_plot.pdf"), p_volcano, width = 10, height = 7)

# Save results
diff_out_dir <- file.path(out_dir, "differential_genes")
dir.create(diff_out_dir, showWarnings = FALSE)
write.csv(diff_genes, file.path(diff_out_dir, "differential_genes.csv"), row.names = FALSE)

cat("Analysis completed. Results saved to:", out_dir, "\n")



# Monocle2 Pseudotime Analysis for Dental Pulp Stem Cells
# Young vs Aged Group Comparison

library(Seurat)
library(monocle)
library(Biobase)
library(VGAM)
library(dplyr)
library(ggplot2)
library(patchwork)
library(scales)

# Load Seurat object
seurat_obj <- readRDS("path/to/seurat_annotated.rds")

# Filter target cell types
target_cell_types <- c(
  "Core Dental Pulp Stem Cells (DPSCs)",
  "Osteoblast Progenitors", 
  "Activated DPSCs",
  "Neural Support/Glial Progenitors",
  "Odontoblast Progenitors"
)

seurat_subset <- subset(seurat_obj, cell_type %in% target_cell_types)

# Define groups
young_samples <- c("GSM8452929_Control2", "GSM8452930_Control1", "GSM8452931_Control3")
old_samples <- c("GSM8452932_Control6", "GSM8452933_Control5", "GSM8452934_Control7")

seurat_subset@meta.data <- seurat_subset@meta.data %>%
  mutate(group = case_when(
    orig.ident %in% young_samples ~ "Young",
    orig.ident %in% old_samples ~ "Old",
    TRUE ~ "Unknown"
  ))

# Convert to Monocle CDS
expression_data <- as.matrix(GetAssayData(seurat_subset, assay = "RNA", slot = "counts"))
sample_data <- seurat_subset@meta.data
gene_annotation <- data.frame(gene_id = row.names(expression_data), 
                              gene_short_name = row.names(expression_data))
row.names(gene_annotation) <- row.names(expression_data)

sample_data <- sample_data[colnames(expression_data), ]
gene_annotation <- gene_annotation[row.names(expression_data), , drop = FALSE]

pd <- new("AnnotatedDataFrame", data = sample_data)
fd <- new("AnnotatedDataFrame", data = gene_annotation)

cds <- newCellDataSet(
  expression_data,
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size()
)

cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

# Select genes for ordering
cds <- detectGenes(cds, min_expr = 0.1)
expressed_genes <- row.names(subset(fData(cds), num_cells_expressed >= 10))

clustering_DEG_genes <- differentialGeneTest(
  cds[expressed_genes,],
  fullModelFormulaStr = '~cell_type',
  cores = 1
)

ordering_genes <- row.names(clustering_DEG_genes)[
  order(clustering_DEG_genes$qval)
][1:1000]

cds <- setOrderingFilter(cds, ordering_genes)

# Split by group
cells_young <- row.names(subset(pData(cds), group == "Young"))
cds_young <- cds[, cells_young]

cells_old <- row.names(subset(pData(cds), group == "Old"))
cds_old <- cds[, cells_old]

# Remove global CDS
rm(cds)
gc()

# Young group analysis
cds_young <- reduceDimension(cds_young, max_components = 2, method = 'DDRTree', cores = 1)
cds_young <- orderCells(cds_young)

# Old group analysis
cds_old <- reduceDimension(cds_old, max_components = 2, method = 'DDRTree', cores = 1)
cds_old <- orderCells(cds_old)

# Visualization
p1_young <- plot_cell_trajectory(cds_young, color_by = "cell_type") + 
  ggtitle("Young Group Trajectory")
p2_old <- plot_cell_trajectory(cds_old, color_by = "cell_type") + 
  ggtitle("Old Group Trajectory")

combined_plot <- p1_young | p2_old
print(combined_plot)

# Save results
saveRDS(cds_young, "monocle_cds_young.rds")
saveRDS(cds_old, "monocle_cds_old.rds")

cat("Analysis completed. Results saved.\n")



# Monocle2 Pseudotime Differential Gene Analysis
# Young vs Aged Group Comparison

library(monocle)
library(dplyr)
library(ggplot2)
library(openxlsx)
library(ggVennDiagram)

# Load CDS objects
cds_young <- readRDS("path/to/young_cds.rds")
cds_old <- readRDS("path/to/old_cds.rds")

# Young group analysis
detectGenes(cds_young, min_expr = 0.1)
expressed_genes_young <- row.names(subset(fData(cds_young), num_cells_expressed >= 50))

diff_test_young <- differentialGeneTest(
  cds_young[expressed_genes_young,],
  fullModelFormulaStr = "~sm.ns(Pseudotime)",
  cores = 1
)

diff_test_young$gene_id <- row.names(diff_test_young)
diff_test_young <- diff_test_young[order(diff_test_young$qval), ]

sig_genes_young <- subset(diff_test_young, qval < 0.05)

# Old group analysis
detectGenes(cds_old, min_expr = 0.1)
expressed_genes_old <- row.names(subset(fData(cds_old), num_cells_expressed >= 20))

diff_test_old <- differentialGeneTest(
  cds_old[expressed_genes_old,],
  fullModelFormulaStr = "~sm.ns(Pseudotime)",
  cores = 1
)

diff_test_old$gene_id <- row.names(diff_test_old)
diff_test_old <- diff_test_old[order(diff_test_old$qval), ]

sig_genes_old <- subset(diff_test_old, qval < 0.05)

# Compare results
young_sig <- sig_genes_young$gene_short_name
old_sig <- sig_genes_old$gene_short_name

common_sig <- intersect(young_sig, old_sig)
young_specific <- setdiff(young_sig, old_sig)
old_specific <- setdiff(old_sig, young_sig)

# Create comparison table
comparison_df <- data.frame(
  gene_short_name = union(young_sig, old_sig),
  Young_qval = NA,
  Old_qval = NA
)

young_idx <- match(sig_genes_young$gene_short_name, comparison_df$gene_short_name)
comparison_df$Young_qval[young_idx] <- sig_genes_young$qval

old_idx <- match(sig_genes_old$gene_short_name, comparison_df$gene_short_name)
comparison_df$Old_qval[old_idx] <- sig_genes_old$qval

comparison_df$Category <- case_when(
  comparison_df$gene_short_name %in% common_sig ~ "Common",
  comparison_df$gene_short_name %in% young_specific ~ "Young-Specific",
  comparison_df$gene_short_name %in% old_specific ~ "Old-Specific",
  TRUE ~ "Other"
)

# Save results
write.csv(diff_test_young, "young_pseudotime_deg.csv", row.names = FALSE)
write.csv(diff_test_old, "old_pseudotime_deg.csv", row.names = FALSE)
write.csv(comparison_df, "deg_comparison.csv", row.names = FALSE)

# Create Excel workbook
wb <- createWorkbook()
addWorksheet(wb, "All_Comparison")
writeData(wb, "All_Comparison", comparison_df)

addWorksheet(wb, "Common_Genes")
writeData(wb, "Common_Genes", comparison_df[comparison_df$Category == "Common", ])

addWorksheet(wb, "Young_Specific")
writeData(wb, "Young_Specific", comparison_df[comparison_df$Category == "Young-Specific", ])

addWorksheet(wb, "Old_Specific")
writeData(wb, "Old_Specific", comparison_df[comparison_df$Category == "Old-Specific", ])

saveWorkbook(wb, "pseudotime_deg_comparison.xlsx", overwrite = TRUE)

# Venn diagram
venn_data <- list(Young = young_sig, Old = old_sig)
p_venn <- ggVennDiagram(venn_data, label = "count") +
  labs(title = "Young vs Old Pseudotime DEGs")

ggsave("deg_venn.png", plot = p_venn, width = 8, height = 6, dpi = 300)

cat("Analysis completed. Results saved.\n")



# Pseudotime Pathway Enrichment Analysis
# Young vs Aged Group Comparison

library(Seurat)
library(monocle)
library(dplyr)
library(ggplot2)
library(patchwork)
library(pheatmap)
library(viridis)
library(RColorBrewer)
library(tidyr)
library(reshape2)
library(clusterProfiler)
library(org.Hs.eg.db)

# Load CDS objects
cds_young <- readRDS("path/to/young_cds.rds")
cds_old <- readRDS("path/to/old_cds.rds")

# Extract expression data
exprs_young <- as.matrix(exprs(cds_young))
exprs_old <- as.matrix(exprs(cds_old))

# Define key pathways
key_pathways <- list(
  "Cell_Differentiation" = c("BMP2", "BMP4", "RUNX2", "OSX", "DLX5", "MSX2"),
  "Extracellular_Matrix" = c("COL1A1", "COL1A2", "COL3A1", "FN1", "SPARC", "DCN"),
  "Cell_Cycle" = c("CCND1", "CCNA2", "CCNB1", "CDK1", "CDK2", "MKI67"),
  "Stem_Cell_Maintenance" = c("NANOG", "SOX2", "POU5F1", "KLF4", "MYC", "LIN28A"),
  "PI3K_AKT_Signaling" = c("AKT1", "PIK3CA", "MTOR", "GSK3B", "PTEN", "FOXO1"),
  "MAPK_Signaling" = c("MAPK1", "MAPK3", "MAP2K1", "RAF1", "JUN", "FOS"),
  "TGF_Beta_Signaling" = c("TGFB1", "SMAD2", "SMAD3", "SMAD4", "TGFBR1", "TGFBR2"),
  "Wnt_Signaling" = c("WNT3A", "CTNNB1", "LEF1", "TCF7", "AXIN1", "GSK3B"),
  "Hippo_Signaling" = c("YAP1", "TAZ", "LATS1", "LATS2", "STK3", "MOB1A")
)

# Create Seurat objects
seurat_young <- CreateSeuratObject(counts = exprs_young, meta.data = as.data.frame(pData(cds_young)))
seurat_young <- NormalizeData(seurat_young, verbose = FALSE)

seurat_old <- CreateSeuratObject(counts = exprs_old, meta.data = as.data.frame(pData(cds_old)))
seurat_old <- NormalizeData(seurat_old, verbose = FALSE)

# Calculate pathway scores
for (pathway_name in names(key_pathways)) {
  genes <- key_pathways[[pathway_name]]
  genes_available <- genes[genes %in% rownames(seurat_young)]
  
  if (length(genes_available) >= 3) {
    seurat_young <- AddModuleScore(
      seurat_young,
      features = list(genes_available),
      name = pathway_name,
      ctrl = 50,
      seed = 42
    )
  }
}

for (pathway_name in names(key_pathways)) {
  genes <- key_pathways[[pathway_name]]
  genes_available <- genes[genes %in% rownames(seurat_old)]
  
  if (length(genes_available) >= 3) {
    seurat_old <- AddModuleScore(
      seurat_old,
      features = list(genes_available),
      name = pathway_name,
      ctrl = 50,
      seed = 42
    )
  }
}

# Extract pathway scores
pathway_scores_young <- seurat_young@meta.data[, grep("^\\w+1$", colnames(seurat_young@meta.data), value = TRUE)]
colnames(pathway_scores_young) <- names(key_pathways)[1:ncol(pathway_scores_young)]

pathway_scores_old <- seurat_old@meta.data[, grep("^\\w+1$", colnames(seurat_old@meta.data), value = TRUE)]
colnames(pathway_scores_old) <- names(key_pathways)[1:ncol(pathway_scores_old)]

# Add pseudotime info
pathway_scores_young$Pseudotime <- pData(cds_young)$Pseudotime
pathway_scores_old$Pseudotime <- pData(cds_old)$Pseudotime

# Plot pathway expression
plot_pathway_expression <- function(pathway_scores, group_name) {
  plot_data <- pathway_scores %>%
    select(-Pseudotime) %>%
    pivot_longer(everything(), names_to = "Pathway", values_to = "Score") %>%
    mutate(Pseudotime = rep(pathway_scores$Pseudotime, ncol(pathway_scores)-1))
  
  ggplot(plot_data, aes(x = Pseudotime, y = Score, color = Pathway)) +
    geom_smooth(method = "loess", se = TRUE) +
    labs(title = paste0(group_name, " Pathway Expression"), 
         x = "Pseudotime", y = "Pathway Score") +
    theme_minimal() +
    theme(legend.position = "right")
}

p_young <- plot_pathway_expression(pathway_scores_young, "Young")
p_old <- plot_pathway_expression(pathway_scores_old, "Old")

combined_plot <- p_young | p_old
print(combined_plot)

# Save results
write.csv(pathway_scores_young, "young_pathway_scores.csv", row.names = FALSE)
write.csv(pathway_scores_old, "old_pathway_scores.csv", row.names = FALSE)

cat("Analysis completed. Results saved.\n")



# Pseudotime Pathway Heatmap Analysis
# Young vs Aged Group Comparison

library(monocle)
library(Seurat)
library(dplyr)
library(ggplot2)
library(pheatmap)
library(viridis)

# Load CDS objects
cds_young <- readRDS("path/to/young_cds.rds")
cds_old <- readRDS("path/to/old_cds.rds")

# Load enrichment results
go_young <- read.csv("path/to/young_go_results.csv", stringsAsFactors = FALSE)
go_old <- read.csv("path/to/old_go_results.csv", stringsAsFactors = FALSE)
kegg_young <- read.csv("path/to/young_kegg_results.csv", stringsAsFactors = FALSE)
kegg_old <- read.csv("path/to/old_kegg_results.csv", stringsAsFactors = FALSE)

# Extract top pathways
extract_top_pathways <- function(enrichment_result, n = 20) {
  if (nrow(enrichment_result) == 0) return(list())
  
  top_pathways <- enrichment_result %>%
    arrange(p.adjust) %>%
    head(n)
  
  pathway_list <- list()
  
  for (i in 1:nrow(top_pathways)) {
    pathway_desc <- top_pathways$Description[i]
    genes <- unlist(strsplit(top_pathways$geneID[i], "/"))
    
    if (nchar(pathway_desc) > 50) {
      pathway_desc <- paste0(substr(pathway_desc, 1, 47), "...")
    }
    
    pathway_list[[pathway_desc]] <- genes
  }
  
  return(pathway_list)
}

pathways_young <- extract_top_pathways(go_young, n = 15)
pathways_old <- extract_top_pathways(go_old, n = 15)

# Calculate pathway scores by pseudotime
calculate_pathway_scores <- function(cds_obj, pathways, n_bins = 50) {
  exprs_matrix <- as.matrix(exprs(cds_obj))
  pd_data <- as.data.frame(pData(cds_obj))
  
  pd_data$Pseudotime_bin <- cut(pd_data$Pseudotime, breaks = n_bins, labels = FALSE)
  
  pathway_scores <- matrix(0, nrow = length(pathways), ncol = n_bins)
  rownames(pathway_scores) <- names(pathways)
  colnames(pathway_scores) <- paste0("Bin_", 1:n_bins)
  
  for (pathway_name in names(pathways)) {
    genes <- pathways[[pathway_name]]
    genes_available <- genes[genes %in% rownames(exprs_matrix)]
    
    if (length(genes_available) >= 3) {
      pathway_exprs <- exprs_matrix[genes_available, , drop = FALSE]
      
      for (bin_id in 1:n_bins) {
        cells_in_bin <- rownames(pd_data)[pd_data$Pseudotime_bin == bin_id]
        if (length(cells_in_bin) > 0) {
          pathway_scores[pathway_name, bin_id] <- mean(rowMeans(pathway_exprs[, cells_in_bin, drop = FALSE]))
        }
      }
    }
  }
  
  return(pathway_scores)
}

# Calculate scores
pathway_scores_young <- calculate_pathway_scores(cds_young, pathways_young, n_bins = 50)
pathway_scores_old <- calculate_pathway_scores(cds_old, pathways_old, n_bins = 50)

# Plot heatmaps
plot_pathway_heatmap <- function(pathway_scores, group_name, output_dir) {
  pathway_scores <- pathway_scores[rowSums(pathway_scores) > 0, ]
  
  if (nrow(pathway_scores) == 0) return(NULL)
  
  pathway_scores_scaled <- t(scale(t(pathway_scores)))
  pathway_scores_scaled[is.na(pathway_scores_scaled)] <- 0
  
  colors <- colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)
  
  p <- pheatmap(
    pathway_scores_scaled,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    show_colnames = FALSE,
    show_rownames = TRUE,
    color = colors,
    main = paste0(group_name, " Pathway Pseudotime Heatmap"),
    fontsize = 9
  )
  
  png(file.path(output_dir, paste0(group_name, "_pathway_heatmap.png")),
      width = 14, height = max(10, nrow(pathway_scores_scaled) * 0.25), units = "in", res = 300)
  print(p)
  dev.off()
  
  return(p)
}

# Generate heatmaps
p_young <- plot_pathway_heatmap(pathway_scores_young, "Young", "output_dir")
p_old <- plot_pathway_heatmap(pathway_scores_old, "Old", "output_dir")

# Compare common pathways
common_pathways <- intersect(rownames(pathway_scores_young), rownames(pathway_scores_old))

if (length(common_pathways) >= 5) {
  young_common <- pathway_scores_young[common_pathways, ]
  old_common <- pathway_scores_old[common_pathways, ]
  
  combined_scores <- rbind(young_common, old_common)
  rownames(combined_scores) <- c(
    paste0("Young_", rownames(young_common)),
    paste0("Old_", rownames(old_common))
  )
  
  combined_scores_scaled <- t(scale(t(combined_scores)))
  combined_scores_scaled[is.na(combined_scores_scaled)] <- 0
  
  p_compare <- pheatmap(
    combined_scores_scaled,
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    show_rownames = TRUE,
    color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
    main = "Young vs Old Pathway Comparison"
  )
  
  png("Young_vs_Old_pathway_comparison.png", width = 14, height = 12, units = "in", res = 300)
  print(p_compare)
  dev.off()
}

# Save results
write.csv(pathway_scores_young, "young_pathway_scores.csv", row.names = TRUE)
write.csv(pathway_scores_old, "old_pathway_scores.csv", row.names = TRUE)

cat("Analysis completed. Results saved.\n")