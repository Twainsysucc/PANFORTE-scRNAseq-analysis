# 05_T_cell_analysis.R

# ------------------------------------------------------------
# T cells Ro/e plots
# ------------------------------------------------------------

library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)
library(speckle)
library(ComplexHeatmap)
library(circlize)

seu <- readRDS("data/processed_seurat.rds")
meta <- seu[[]] %>%
  transmute(
    patient_id = as.character(sample_id),
    response = factor(response, levels = c("CR", "non-CR")),
    cell_type = as.character(cell_type),
    cell_state = as.character(cell_state)
  ) %>%
  filter(!is.na(patient_id), !is.na(response))
state_map <- tibble(
  cell_state = c(
    "CD8 Tn", "CD4 Tn", "CD4 Tfh", "CD4 Tm",
    "CD8 Tem", "CD4 Treg", "CD8 Temra/eff"
  ),
  cell_type = c("CD8", "CD4", "CD4", "CD4", "CD8", "CD4", "CD8")
)
patient_info <- distinct(meta, patient_id, response)
t_meta <- meta %>%
  filter(cell_type %in% c("CD4", "CD8")) %>%
  inner_join(state_map, by = c("cell_state", "cell_type"))

observed <- table(
  factor(t_meta$cell_state, levels = state_map$cell_state),
  factor(t_meta$response, levels = c("CR", "non-CR"))
)
expected <- outer(rowSums(observed), colSums(observed)) / sum(observed)
roe <- observed / expected
chi_sq <- suppressWarnings(chisq.test(observed, correct = FALSE))
p_values <- 2 * pnorm(-abs(chi_sq$stdres))
fdr_roe <- matrix(
  p.adjust(as.vector(p_values), method = "BH"),
  nrow = nrow(roe),
  dimnames = dimnames(roe)
)
sig_roe <- ifelse(
  fdr_roe < 0.001, "***",
  ifelse(fdr_roe < 0.01, "**", ifelse(fdr_roe < 0.05, "*", ""))
)
p_roe <- ComplexHeatmap::Heatmap(
  as.matrix(roe),
  name = "Ro/e Index",
  col = circlize::colorRamp2(
    c(min(roe), 1, max(roe)),
    c("#5bacdb", "white", "#ea7fa3")
  ),
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  row_names_side = "right",
  cell_fun = function(j, i, x, y, width, height, fill) {
    grid::grid.text(sprintf("%.2f", roe[i, j]), x, y + grid::unit(1.5, "mm"))
    grid::grid.text(sig_roe[i, j], x, y - grid::unit(2, "mm"))
  }
)
print(p_roe)



# ------------------------------------------------------------
# Monocle 2 trajectory plots
# ------------------------------------------------------------

library(monocle)
library(ggplot2)

cell_state_colors <- c(
  "CD8 Tn"        = "#f3afaa",
  "CD8 Tem"       = "#c7e2c0",
  "CD8 Temra/eff" = "#afc8dd"
)
cd8_meta <- seu[[]]
cd8_meta <- cd8_meta[
  cd8_meta$cell_type %in% "CD8" &
    cd8_meta$cell_state %in% names(cell_state_colors) &
    cd8_meta$response %in% c("CR", "non-CR"),
  c("cell_state", "response"),
  drop = FALSE
]
cd8 <- subset(seu, cells = rownames(cd8_meta))
rna <- cd8[["RNA"]]
if (inherits(rna, "Assay5")) {
  rna <- SeuratObject::JoinLayers(rna, layers = "counts", new = "counts")
}
counts <- SeuratObject::LayerData(rna, layer = "counts")
counts <- methods::as(counts, "dgCMatrix")
cd8_meta <- cd8_meta[colnames(counts), , drop = FALSE]
gene_meta <- data.frame(
  gene_short_name = rownames(counts),
  row.names = rownames(counts)
)
trajectory_cds <- monocle::newCellDataSet(
  counts,
  phenoData = methods::new("AnnotatedDataFrame", data = cd8_meta),
  featureData = methods::new("AnnotatedDataFrame", data = gene_meta),
  expressionFamily = VGAM::negbinomial.size(),
  lowerDetectionLimit = 0.5
)
trajectory_cds <- estimateSizeFactors(trajectory_cds)
trajectory_cds <- estimateDispersions(trajectory_cds)
trajectory_cds <- monocle::detectGenes(trajectory_cds, min_expr = 0.1)
disp <- monocle::dispersionTable(trajectory_cds)
ordering_genes <- with(
  disp,
  gene_id[which(mean_expression >= 0.1 & dispersion_empirical >= dispersion_fit)]
)
expressed <- Biobase::fData(trajectory_cds)$num_cells_expressed >= 10
trajectory_cds <- trajectory_cds[expressed, ]
trajectory_cds <- monocle::setOrderingFilter(
  trajectory_cds,
  intersect(rownames(trajectory_cds), ordering_genes)
)
trajectory_cds <- monocle::reduceDimension(
  trajectory_cds,
  max_components = 2,
  reduction_method = "DDRTree"
)
trajectory_cds <- monocle::orderCells(trajectory_cds)
coords <- t(monocle::reducedDimS(trajectory_cds))
cell_info <- Biobase::pData(trajectory_cds)[rownames(coords), , drop = FALSE]

trajectory_df <- data.frame(
  cell_id    = rownames(coords),
  x          = coords[, 1],
  y          = coords[, 2],
  cell_state = cell_info$cell_state,
  response   = cell_info$response,
  pseudotime = cell_info$Pseudotime
)

base_trajectory <- monocle::plot_cell_trajectory(
  trajectory_cds,
  show_branch_points = TRUE,
  color_by = "cell_state",
  cell_size = 0
)

plot_trajectory_group <- function(response_group) {
  group_data <- trajectory_df[
    !is.na(trajectory_df$response) &
      trajectory_df$response == response_group,
    ,
    drop = FALSE
  ]

  base_trajectory +
    geom_point(
      data = group_data,
      aes(x = x, y = y, color = cell_state),
      size = 2.5,
      alpha = 0.9,
      inherit.aes = FALSE
    ) +
    scale_color_manual(
      values = cell_state_colors,
      name = "Cell state",
      drop = FALSE
    ) +
    labs(title = paste("Trajectory –", response_group)) +
    theme(
      panel.border = element_rect(
        color = "black", fill = NA, linewidth = 1
      ),
      plot.background = element_rect(
        color = "black", fill = NA, linewidth = 1
      )
    )
}

p_trajectory_cr <- plot_trajectory_group("CR")
p_trajectory_noncr <- plot_trajectory_group("non-CR")

print(p_trajectory_cr)
print(p_trajectory_noncr)



# ------------------------------------------------------------
# CellChat: outgoing signaling information flow
# ------------------------------------------------------------

library(CellChat)

cc_meta <- seu[[]][, c("cell_type", "cell_state", "response"), drop = FALSE]
keep <- cc_meta$response %in% c("CR", "non-CR") &
  !is.na(cc_meta$cell_type) &
  (cc_meta$cell_type != "CD4" | cc_meta$cell_state %in% "CD4 Tn")
cc_meta <- cc_meta[keep, , drop = FALSE]
cc_meta$cellchat_group <- as.character(cc_meta$cell_type)
cc_meta$cellchat_group[cc_meta$cell_type == "CD4"] <- "CD4 Tn"

cc_seu <- subset(seu, cells = rownames(cc_meta))
rna <- cc_seu[["RNA"]]
cc_counts <- SeuratObject::LayerData(rna, layer = "counts")
cc_expression <- Seurat::NormalizeData(
  cc_counts,
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)
cc_meta <- cc_meta[colnames(cc_expression), , drop = FALSE]

fit_cellchat_group <- function(response_group) {
  md <- cc_meta[cc_meta$response == response_group, , drop = FALSE]
  md$cellchat_group <- factor(md$cellchat_group)
  expr <- cc_expression[, rownames(md), drop = FALSE]
  cc <- CellChat::createCellChat(
    object = expr,
    meta = md,
    group.by = "cellchat_group"
  )
  cc@DB <- CellChat::CellChatDB.human
  cc <- CellChat::subsetData(cc)
  cc <- CellChat::identifyOverExpressedGenes(cc)
  cc <- CellChat::identifyOverExpressedInteractions(cc)
  cc <- CellChat::computeCommunProb(cc, population.size = FALSE)
  cc <- CellChat::filterCommunication(cc, min.cells = 10)
  cc <- CellChat::computeCommunProbPathway(cc)
  cc <- CellChat::aggregateNet(cc)
  cc
}

cellchat_models <- list(
  CR       = fit_cellchat_group("CR"),
  `non-CR` = fit_cellchat_group("non-CR")
)

cellchat_comparison <- CellChat::mergeCellChat(
  cellchat_models,
  add.names = names(cellchat_models),
  cell.prefix = TRUE
)

response_colors <- c(
  "CR" = "#2d83aa",
  "non-CR" = "#bc3a45"
)

pathways_to_plot <- c(
  "MIF", "CD45", "ADGRE5", "MHC-II", "ITGB2"
)

source_cell <- "CD4 Tn"

p_signaling_flow <- CellChat::rankNet(
  cellchat_comparison,
  mode = "comparison",
  sources.use = source_cell,
  signaling = pathways_to_plot,
  color.use = unname(response_colors),
  stacked = TRUE,
  do.stat = TRUE,
  comparison = c(1, 2)
)

print(p_signaling_flow)



# ------------------------------------------------------------
# CellChat: outgoing network from CD4 Tn cells
# ------------------------------------------------------------

network_meta <- cc_meta[
  colnames(cc_expression),
  c("cellchat_group", "response"),
  drop = FALSE
]
network_meta$cellchat_group <- factor(network_meta$cellchat_group)
cellchat_network <- CellChat::createCellChat(
  object = cc_expression,
  meta = network_meta,
  group.by = "cellchat_group"
)

cellchat_network@DB <- CellChat::CellChatDB.human
cellchat_network <- CellChat::subsetData(cellchat_network)
cellchat_network <- CellChat::identifyOverExpressedGenes(cellchat_network)
cellchat_network <- CellChat::identifyOverExpressedInteractions(cellchat_network)
cellchat_network <- CellChat::computeCommunProb(
  cellchat_network,
  population.size = FALSE
)
cellchat_network <- CellChat::computeCommunProbPathway(cellchat_network)
cellchat_network <- CellChat::filterCommunication(
  cellchat_network,
  min.cells = 10
)
cellchat_network <- CellChat::aggregateNet(cellchat_network)

cell_type_colors <- c(
  "Epithelial"      = "#ed7c6f",
  "Endothelial"     = "#3767a4",
  "CD4 Tn"          = "#219673",
  "CD8"             = "#f5bb83",
  "Innate lymphoid" = "#6f6ba9",
  "B cells"         = "#d985b4",
  "DC"              = "#e6716a",
  "Macrophage"      = "#8e4b98",
  "Mono"            = "#666666",
  "Fibroblast"      = "#acd16a",
  "Mast cells"      = "#d52f80"
)
cell_order <- names(cell_type_colors)

source_cell <- "CD4 Tn"
network_title <- "CD4 Tn outgoing signaling"

interaction_matrix <- cellchat_network@net$weight
interaction_matrix <- interaction_matrix[
  cell_order,
  cell_order,
  drop = FALSE
]

outgoing_matrix <- matrix(
  0,
  nrow = nrow(interaction_matrix),
  ncol = ncol(interaction_matrix),
  dimnames = dimnames(interaction_matrix)
)

outgoing_matrix[source_cell, ] <-
  interaction_matrix[source_cell, ]

cell_numbers <- table(cellchat_network@idents)

node_sizes <- as.numeric(
  cell_numbers[rownames(interaction_matrix)]
)
node_colors <- unname(
  cell_type_colors[rownames(interaction_matrix)]
)

par(
  mfrow = c(1, 1),
  xpd = TRUE,
  mar = c(1, 1, 1, 1)
)

CellChat::netVisual_circle(
  outgoing_matrix,
  vertex.weight = node_sizes,
  weight.scale = TRUE,
  arrow.size = 0.05,
  arrow.width = 1,
  edge.weight.max = max(interaction_matrix),
  title.name = network_title,
  color.use = node_colors
)



# ------------------------------------------------------------
# ssGSEA signature scoring and heatmap
# ------------------------------------------------------------

library(GSVA)
library(ComplexHeatmap)
library(circlize)

meta <- seu[[]]
if ("celltype" %in% colnames(meta)) {
  scoring_cells <- rownames(meta)[meta$celltype %in% "T/I/NK"]
} else {
  scoring_cells <- rownames(meta)[
    meta$cell_type %in% c("CD4", "CD8")
  ]
}
t_seu <- subset(seu, cells = scoring_cells)
rna <- t_seu[["RNA"]]
rna <- SeuratObject::JoinLayers(rna, layers = "counts", new = "counts")
counts <- SeuratObject::LayerData(rna, layer = "counts")

# CD4 T-cell functional gene signatures used for ssGSEA were derived from
# "Pan-cancer T cell atlas links a cellular stress response state to immunotherapy resistance." Nature Medicine 29, 1550–1562 (2023).
# https://doi.org/10.1038/s41591-023-02371-y

marker_file <- file.path("Pan-cancer T cell atlas links markers.xlsx")
marker_table <- openxlsx::read.xlsx(marker_file, sheet = 1, check.names = FALSE)
gene_sets <- lapply(marker_table, function(x) {
  genes <- trimws(as.character(x))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  intersect(genes, rownames(counts))
})
gene_sets <- gene_sets[lengths(gene_sets) > 0]
panel_signatures <- list(
  "Naive"                  = "Naive",
  "Activation"             = c("Activation", "Activation/Effector function"),
  "Exhaustion"             = "Exhaustion",
  "Pro-apoptosis"          = "Pro-apoptosis",
  "Anti-apoptosis"         = "Anti-apoptosis",
  "TCR signaling"          = "TCR signaling",
  "Cytotoxicity"           = "Cytotoxicity",
  "Stress response"        = "Stress response",
  "Adhesion"               = "Adhesion",
  "Costimulatory molecules" = "Costimulatory molecules"
)
name_key <- function(x) gsub("[^a-z0-9]", "", tolower(x))
sheet_keys <- name_key(names(gene_sets))
panel_rows <- vapply(names(panel_signatures), function(label) {
  hit <- which(sheet_keys %in% name_key(panel_signatures[[label]]))
  if (length(hit) != 1L) {
    stop("Check the CD4 marker-sheet column and its matched genes for: ", label)
  }
  names(gene_sets)[hit]
}, character(1))
expr <- as.matrix(counts)
if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
  param <- GSVA::ssgseaParam(
    exprData = expr,
    geneSets = gene_sets,
    alpha = 0.25,
    normalize = TRUE
  )
  signature_scores <- GSVA::gsva(param, verbose = FALSE)
} else {
  signature_scores <- GSVA::gsva(
    expr,
    gene_sets,
    method = "ssgsea",
    kcdf = "Gaussian",
    tau = 0.25,
    ssgsea.norm = TRUE,
    verbose = FALSE
  )
}
score_meta <- meta[colnames(signature_scores), , drop = FALSE]
response_groups <- c("CR", "non-CR")
group_means <- vapply(response_groups, function(group) {
  cells <- rownames(score_meta)[
    score_meta$cell_type %in% "CD4" & score_meta$response %in% group
  ]
  if (!length(cells)) stop("No CD4 cells found for response group: ", group)
  rowMeans(signature_scores[, cells, drop = FALSE], na.rm = TRUE)
}, numeric(nrow(signature_scores)))
rownames(group_means) <- rownames(signature_scores)

row_scaled <- t(scale(t(group_means)))
scaled_scores <- scale(row_scaled)
heatmap_matrix <- scaled_scores[unname(panel_rows), response_groups, drop = FALSE]
rownames(heatmap_matrix) <- names(panel_rows)
score_colors <- circlize::colorRamp2(
  c(-2, 0, 2),
  c("#5bacdb", "white", "#ea7fa3")
)
draw_signature_block <- function(mat, legend_name, label_side, show_legend) {
  ComplexHeatmap::Heatmap(
    mat,
    name = legend_name,
    col = score_colors,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    row_names_side = label_side,
    column_names_rot = 45,
    show_heatmap_legend = show_legend,
    heatmap_legend_param = list(
      title = "Signature score",
      direction = "horizontal",
      at = c(-2, 0, 2)
    ),
    rect_gp = grid::gpar(col = "black", lwd = 1)
  )
}
left_block <- draw_signature_block(
  heatmap_matrix[1:5, , drop = FALSE],
  "Signature score", "left", TRUE
)
right_block <- draw_signature_block(
  heatmap_matrix[6:10, , drop = FALSE],
  "Signature score (right)", "right", FALSE
)
ComplexHeatmap::draw(
  left_block + right_block,
  heatmap_legend_side = "top",
  ht_gap = grid::unit(3, "mm")
)
