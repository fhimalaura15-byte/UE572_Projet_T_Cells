# Script 2 : Heatmap des ph?notypes + Abondance + Statistiques Prime vs Boost
library(pheatmap) 
library(CellVizR)
library(ggplot2)
library(gridExtra)
setwd("C:/Users/Youcef_Bnck/Downloads/T-cells_CD4p")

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

# M?tadonn?es (individual, condition, timepoint)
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
# 2. HEATMAPS & M?TA-CLUSTERS 
# ------------------------------------------------------------------------------
# Heatmap simple des 50 clusters
hm.exp <- plotHmExpressions(DataCell)

pdf("./03_results/07_heatmap_expressions_CellVizR.pdf", width = 14, height = 10)
gridExtra::grid.arrange(hm.exp)
dev.off()

# Heatmaps avec m?ta-clusters (6, 8, 10)
for (k in c(6, 8, 10)) {
  hm.meta <- plotHmExpressions(DataCell, metaclusters = k)
  pdf(paste0("./03_results/08_heatmap_", k, "_metaclusters.pdf"), width = 14, height = 10)
  gridExtra::grid.arrange(hm.meta)
  dev.off()
}

ordre_timepoints <- function(tp) {
  tp <- unique(tp)
  prefixe <- factor(substr(tp, 1, 3), levels = c("BPD", "PPD", "PBD"))
  jour <- as.numeric(gsub("\\D", "", tp))
  tp[order(prefixe, jour)]
}
DataCell@metadata$timepoint <- factor(DataCell@metadata$timepoint,
                                      levels = ordre_timepoints(DataCell@metadata$timepoint))
# Nombre de cellules par cluster
p <- plotClustersCounts(DataCell, clusters = NULL, sort = TRUE)
pdf("./03_results/09_nombre_cellules_par_cluster.pdf", width = 14, height = 8)
print(p)
dev.off()

# Extraction de la matrice d'abondance (%)
abondance <- DataCell@matrix.abundance
write.csv(abondance, "./03_results/10_matrice_abondance_pourcentages.csv")

# Boxplots d'abondance (%) par timepoint pour chaque cluster
pdf("./03_results/11_abondance_par_timepoint.pdf", width = 10, height = 6)
for (cl in as.character(1:50)) {
  print(plotBoxplot(DataCell,
                    clusters = cl,
                    samples = NULL,
                    value.y = "percentage",
                    observation = "timepoint",
                    test.statistics = "wilcox.test")) # plus adapté que t.test pour n = 5 macaques
}
dev.off()

# MDS des échantillons selon le timepoint
p_mds <- plotMDS(DataCell,
                 levels = "samples",
                 condition.samples = "timepoint",
                 clusters = NULL,
                 samples = NULL,
                 plot.text = TRUE)
pdf("./03_results/12_MDS_echantillons.pdf", width = 8, height = 7)
print(p_mds)
dev.off()

QCS <- QCSmallClusters(DataCell,
                       th.size = 50,
                       plot.device = TRUE)

QCU <- QCUniformClusters(DataCell,
                         uniform.test = "both",
                         th.pvalue = 0.05,
                         th.IQR = 2,
                         plot.device = TRUE)
# ------------------------------------------------------------------------------
# 5. UMAP DES 8 MÉTA-CLUSTERS
# ------------------------------------------------------------------------------
k <- 8                                                   
hm.meta <- plotHmExpressions(DataCell, metaclusters = k)
expr <- DataCell@matrix.expression
expr$clusters <- DataCell@identify.clusters
medianes <- reshape::melt(expr, id = "clusters")
colnames(medianes) <- c("clusters", "marker", "value")
medianes <- CellVizR:::rescaleMarkerExpressions(medianes)
medianes <- CellVizR:::computeMarkerMedians(medianes)
col.data <- reshape::cast(medianes, clusters ~ marker, value = "med")
col.data$clusters <- NULL
arbre <- stats::hclust(stats::dist(col.data), method = "ward.D")
groupes <- stats::cutree(arbre, k = k)

ordre <- hm.meta$order.clusters
meta <- match(groupes[ordre], unique(groupes[ordre]))
names(meta) <- ordre

correspondance <- data.frame(cluster = names(meta), metacluster = meta)
correspondance
write.csv(correspondance, "./03_results/15_clusters_par_metacluster.csv", row.names = FALSE)

# Coordonnées UMAP de chaque cellule + son méta-cluster
umap_meta <- DataCell@manifold
umap_meta$metacluster <- factor(meta[DataCell@identify.clusters], levels = 1:k)
couleurs <- grDevices::rainbow(k)                        # mêmes couleurs que la bande de la heatmap

pdf("./03_results/16_UMAP_metaclusters.pdf", width = 10, height = 8)
# Page 1 : carte ds 8 méta-clusters
print(ggplot(umap_meta, aes(x = dim1, y = dim2, color = metacluster)) +
        geom_point(size = 0.2) +
        scale_color_manual(values = couleurs) +
        guides(color = guide_legend(override.aes = list(size = 3))) +
        theme_bw() + theme(aspect.ratio = 1, panel.grid = element_blank()) +
        xlab("UMAP1") + ylab("UMAP2") +
        ggtitle(paste("UMAP :", k, "méta-clusters")))
# Carte de metacluster comparé au autres cellules 
print(ggplot(umap_meta, aes(x = dim1, y = dim2)) +
        geom_point(data = umap_meta[, c("dim1", "dim2")], color = "grey85", size = 0.2) +
        geom_point(aes(color = metacluster), size = 0.2) +
        scale_color_manual(values = couleurs) +
        facet_wrap(~ metacluster, ncol = 4, labeller = label_both) +
        theme_bw() + theme(aspect.ratio = 1, panel.grid = element_blank(), legend.position = "none") +
        xlab("UMAP1") + ylab("UMAP2") +
        ggtitle("UMAP : chaque méta-cluster sur l'ensemble des cellules"))
dev.off()
