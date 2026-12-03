# Script 2 : Heatmap des phénotypes + Abondance + Statistiques Prime vs Boost
library(pheatmap) 
library(CellVizR)
library(ggplot2)
library(gridExtra)
setwd("C:/Users/Youcef_Bnck/Downloads/T-cells_CD4p")
# 1. CHARGEMENT DES DONNÉES DU SCRIPT 1
DataCell <- readRDS("./03_results/res_tSNE_UMAP.rds")

# ==============================================================================
# UE 5BM572 - Projet T cells 
# Script 2 : Heatmap CellVizR
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. IMPORT & RECONSTITUTION DE L'OBJET CellVizR 
# ------------------------------------------------------------------------------
fcs_files <- list.files("./02_data", pattern = "\\.fcs$",
                        full.names = TRUE, recursive = TRUE)

marqueurs_techniques <- c("Cell_length", "Dead", "Beads", "Cells", "Time")
marqueurs_exclus     <- c("CD45RA", "CD197", "CD62L", "CD95", "CD127",
                          "FoxP3", "CD279", "CD185", "CD195", "CD107a")

# Import (target.percent = 0.025 donne ~25 000 cellules comme ton Script 1)
set.seed(123)
DataCell <- import(fcs_files,
                   filetype = "fcs",
                   transform = "arcsinh",
                   exclude.markers = c(marqueurs_techniques, marqueurs_exclus),
                   d.method = "uniform",
                   parameters.method = list("target.percent" = 0.025))

# Métadonnées (individual, condition, timepoint)
metadata <- data.frame(individual = gsub("\\.fcs$", "", basename(fcs_files)))
metadata$condition <- sapply(strsplit(metadata$individual, "_"), function(x) x[1])
metadata$timepoint <- sapply(strsplit(metadata$individual, "_"), function(x) x[1])
rownames(metadata) <- metadata$individual

DataCell <- assignMetadata(DataCell, metadata = metadata)

# UMAP et Clustering (50 clusters)
set.seed(123)
DataCell <- generateManifold(DataCell, method = "UMAP")

set.seed(123)
DataCell <- identifyClusters(DataCell,
                             space = "manifold",
                             method = "kmeans",
                             centers = 50,
                             iter.max = 100)

# ------------------------------------------------------------------------------
# 2. HEATMAPS & MÉTA-CLUSTERS 
# ------------------------------------------------------------------------------
# Heatmap simple des 50 clusters
hm.exp <- plotHmExpressions(DataCell)

pdf("./03_results/07_heatmap_expressions_CellVizR.pdf", width = 14, height = 10)
gridExtra::grid.arrange(hm.exp)
dev.off()

# Heatmaps avec méta-clusters (6, 8, 10)
for (k in c(6, 8, 10)) {
  hm.meta <- plotHmExpressions(DataCell, metaclusters = k)
  pdf(paste0("./03_results/08_heatmap_", k, "_metaclusters.pdf"), width = 14, height = 10)
  gridExtra::grid.arrange(hm.meta)
  dev.off()
}


#ABONDANCE BPD19
DataCell@metadata$timepoint <- factor(DataCell@metadata$timepoint,
                                      levels = c("BPD19","PPD03", "PPD08", "PPD14", "PPD57",
                                                 "PBD03", "PBD08", "PBD14", "PBD28"))
p <- plotClustersCounts(DataCell, clusters = NULL, sort = TRUE)
pdf("./03_results/09_nombre_cellules_par_cluster.pdf", width = 14, height = 8)
print(p)
dev.off()

#Abondance 
abondance <- DataCell@matrix.abundance
pdf("./03_results/11_abondance_par_timepoint.pdf", width = 10, height = 6)
for (cl in as.character(1:50)) {
  print(plotBoxplot(DataCell,
                    clusters = cl,
                    samples = NULL,
                    value.y = "percentage",
                    observation = "timepoint",
                    test.statistics = "t.test"))
}
dev.off()
p <- plotMDS(DataCell,
             levels = "samples",
             condition.samples = "timepoint",
             clusters = NULL,
             samples = NULL,
             plot.text = TRUE)
pdf("./03_results/12_MDS_echantillons.pdf", width = 8, height = 7)
print(p)
dev.off()
QCS <- QCSmallClusters(DataCell,
                       th.size = 50,
                       plot.device = TRUE)

QCU <- QCUniformClusters(DataCell,
                         uniform.test = "both",
                         th.pvalue = 0.05,
                         th.IQR = 2,
                         plot.device = TRUE)

# Export Results
export(DataCell,
       filename = "./03_results/cellvizr_analysis.fcs",
       clusters = NULL,
       samples = NULL)

