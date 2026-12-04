# ==============================================================================
# UE 5BM572 - Projet T cells 
# Script 2 : Heatmap CellVizR
# ==============================================================================
library(CellVizR)
library(ggplot2)
library(pheatmap)
library(gridExtra)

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

# ------------------------------------------------------------------------------
# 3. ABONDANCE PAR TIMEPOINT & MDS 
# ------------------------------------------------------------------------------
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

# ------------------------------------------------------------------------------
# 4. MÉTACLUSTERS : fusion, statistiques, figures
# ------------------------------------------------------------------------------
groupes <- list(
  M1_IL4_IL10        = c(14, 46, 48, 40, 28),
  M2_HLADR_IL4       = c(34, 17, 24, 41),
  M3_Bcl2high        = c(12, 39, 10, 2, 43, 21, 35),
  M4_nonactive_Bcl2  = c(26, 9, 19, 15, 27, 11, 31, 33, 37),
  M5_nonactive_GzmB  = c(4, 16, 50, 42, 13, 25, 22),
  M6_effecteurs_GzmB = c(6, 8, 36, 29, 23),
  M8_signal_faible   = c(18, 5, 45, 30, 7, 44, 20, 49, 38, 1, 47, 3)
)   # le cluster 32 (proliferative) est seul : il reste sous le nom "32"

for (nom in names(groupes)) {
  DataCell <- createMetaclusters(DataCell,
                                 clusters = as.character(groupes[[nom]]),
                                 metacluster.name = nom)
}

# Tes noms de métaclusters (de 1 à 8)
noms <- c("M1_IL4_IL10"        = "Actif Secr",
          "M2_HLADR_IL4"       = "Actif non-Secr",
          "M3_Bcl2high"        = "Mem",
          "M4_nonactive_Bcl2"  = "Quiescent-surv",
          "M5_nonactive_GzmB"  = "Quiescent-act",
          "M6_effecteurs_GzmB" = "Cytotoxic",
          "32"                 = "Proliferative",
          "M8_signal_faible"   = "Rest")

# Statistiques : chaque timepoint contre BPD19
comparaisons <- c("PPD03", "PPD08", "PPD14", "PPD57", "PBD03", "PBD08", "PBD14", "PBD28")

DataCell@statistic <- data.frame()
ref <- selectSamples(DataCell, timepoint = "BPD19")

for (tp in comparaisons) {
  DataCell <- computeStatistics(DataCell,
                                condition = selectSamples(DataCell, timepoint = tp),
                                ref.condition = ref,
                                comparison = paste0(tp, " vs. BPD19"),
                                test.statistics = "t.test",
                                paired = FALSE)
}

# 13. Heatmap des statistiques (métaclusters en lignes, texte horizontal)
stats <- DataCell@statistic
stats$meta  <- factor(noms[as.character(stats$clusters)], levels = rev(unname(noms)))
stats$tp    <- factor(sub(" vs\\. BPD19", "", stats$comparison), levels = comparaisons)
stats$signe <- -log10(stats$pvalue) * sign(stats$lfc)
stats$label <- paste0(round(stats$lfc, 1), ifelse(stats$pvalue < 0.05, "*", ""))

p <- ggplot(stats, aes(x = tp, y = meta, fill = signe)) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 3.5) +
  scale_fill_gradient2(low = "#E69F00", mid = "white", high = "#2166AC", midpoint = 0,
                       name = "Sens et force\n(-log10 p signé)") +
  labs(x = "Timepoint (comparé à BPD19)", y = NULL,
       caption = "Chiffre = log2(fold-change) de l'abondance ; * = p < 0,05 (non corrigé)") +
  theme_minimal() +
  theme(axis.text = element_text(size = 11), panel.grid = element_blank())
ggsave("./03_results/13_stats_heatmap_metaclusters.png", p, width = 9, height = 5, dpi = 300)

# 14. Volcanos
pdf("./03_results/14_volcanos_metaclusters.pdf", width = 7, height = 7)
for (tp in comparaisons) {
  print(plotVolcano(DataCell, comparison = paste0(tp, " vs. BPD19"),
                    th.pv = 1.3, th.fc = 1.5, plot.text = TRUE))
}
dev.off()

# 15. Boxplots par métacluster
pdf("./03_results/15_boxplots_metaclusters.pdf", width = 10, height = 6)
for (cl in names(noms)) {
  print(plotBoxplot(DataCell, clusters = cl, samples = NULL,
                    value.y = "percentage", observation = "timepoint",
                    test.statistics = "wilcox.test") +
          ggplot2::labs(title = noms[cl]))
}
dev.off()