# ==============================================================================
# UE 5BM572 - Projet T cells 
# Script 2 : Heatmap CellVizR
# ==============================================================================
install.packages('coin')
library(CellVizR)
library(ggplot2)
library(pheatmap)
library(gridExtra)

# ------------------------------------------------------------------------------
# 1. IMPORT & CLUSTERING (50 CLUSTERS SUR 20 MARQUEURS FONCTIONNELS)
# ------------------------------------------------------------------------------
fcs_files <- list.files("./02_data", pattern = "\\.fcs$",
                        full.names = TRUE, recursive = TRUE)

marqueurs_techniques <- c("Cell_length", "Dead", "Beads", "Cells", "Time")
marqueurs_exclus     <- c("CD45RA", "CD197", "CD62L", "CD95", "CD127",
                          "FoxP3", "CD279", "CD185", "CD195", "CD107a")

set.seed(123)
DataCell <- import(fcs_files,
                   filetype = "fcs",
                   transform = "arcsinh",
                   exclude.markers = c(marqueurs_techniques, marqueurs_exclus),
                   d.method = "uniform",
                   parameters.method = list("target.percent" = 0.025))

metadata <- data.frame(individual = gsub("\\.fcs$", "", basename(fcs_files)))
metadata$condition <- sapply(strsplit(metadata$individual, "_"), function(x) x[1])
metadata$timepoint <- sapply(strsplit(metadata$individual, "_"), function(x) x[1])
rownames(metadata) <- metadata$individual

DataCell <- assignMetadata(DataCell, metadata = metadata)

set.seed(123)
DataCell <- generateManifold(DataCell, method = "UMAP")

set.seed(123)
DataCell <- identifyClusters(DataCell,
                             space = "manifold",
                             method = "kmeans",
                             centers = 50,
                             iter.max = 100)

# ------------------------------------------------------------------------------
# 2. HEATMAPS D'EXPRESSION (50 CLUSTERS & DÉCOUPAGES EN MÉTA-CLUSTERS)
# ------------------------------------------------------------------------------
hm.exp <- plotHmExpressions(DataCell)
pdf("./03_results/07_heatmap_expressions_CellVizR.pdf", width = 14, height = 10)
gridExtra::grid.arrange(hm.exp)
dev.off()

for (k in c(6, 8, 10)) {
  hm.meta <- plotHmExpressions(DataCell, metaclusters = k)
  pdf(paste0("./03_results/08_heatmap_", k, "_metaclusters.pdf"), width = 14, height = 10)
  gridExtra::grid.arrange(hm.meta)
  dev.off()
}

# ------------------------------------------------------------------------------
# 3. ABONDANCE PAR TIMEPOINT & MDS DES ÉCHANTILLONS
# ------------------------------------------------------------------------------
ordre_timepoints <- function(tp) {
  tp <- unique(tp)
  prefixe <- factor(substr(tp, 1, 3), levels = c("BPD", "PPD", "PBD"))
  jour <- as.numeric(gsub("\\D", "", tp))
  tp[order(prefixe, jour)]
}
DataCell@metadata$timepoint <- factor(DataCell@metadata$timepoint,
                                      levels = ordre_timepoints(DataCell@metadata$timepoint))

p <- plotClustersCounts(DataCell, clusters = NULL, sort = TRUE)
pdf("./03_results/09_nombre_cellules_par_cluster.pdf", width = 14, height = 8)
print(p)
dev.off()

abondance <- DataCell@matrix.abundance
write.csv(abondance, "./03_results/10_matrice_abondance_pourcentages.csv")

pdf("./03_results/11_abondance_par_timepoint.pdf", width = 10, height = 6)
for (cl in as.character(1:50)) {
  print(plotBoxplot(DataCell,
                    clusters = cl,
                    samples = NULL,
                    value.y = "percentage",
                    observation = "timepoint",
                    test.statistics = "wilcox.test"))
}
dev.off()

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
# 4. CONTRÔLE QUALITÉ DES 50 CLUSTERS (TAILLE & UNIFORMITÉ PHÉNOTYPIQUE)
# ------------------------------------------------------------------------------
pdf("./03_results/13_QC_small_clusters.pdf", width = 10, height = 6)
QCS <- QCSmallClusters(DataCell, th.size = 50, plot.device = TRUE)
dev.off()

pdf("./03_results/14_QC_uniform_clusters.pdf", width = 12, height = 8)
QCU <- QCUniformClusters(DataCell, uniform.test = "both", th.pvalue = 0.05, th.IQR = 2, plot.device = TRUE)
dev.off()

write.csv(QCS, "./03_results/13_QC_small_clusters.csv")
write.csv(QCU, "./03_results/14_QC_uniform_clusters.csv")

# Point de sauvegarde avant fusion (indispensable pour ne pas fusionner 2 fois)
saveRDS(DataCell, "./03_results/DataCell_50clusters.rds")

# ------------------------------------------------------------------------------
# 5. FUSION EN 8 MÉTA-CLUSTERS NOMMÉS & STATISTIQUES PRIME / BOOST
# ------------------------------------------------------------------------------
metaclusters_def <- list(
  "Actif Secr"     = c(14, 46, 48, 40, 28),
  "Actif non-Secr" = c(34, 17, 24, 41),
  "Memory"      = c(12, 39, 10, 2, 43, 21, 35),
  "Quiescent-surv" = c(26, 9, 19, 15, 27, 11, 31, 33, 37),
  "Quiescent-act"  = c(4, 16, 50, 42, 13, 25, 22),
  "Cytotoxic"      = c(6, 8, 36, 29, 23),
  "Proliferative"  = c(32),
  "Rest"           = c(18, 5, 45, 30, 7, 44, 20, 49, 38, 1, 47, 3)
)

for (nom_mc in names(metaclusters_def)) {
  DataCell <- createMetaclusters(DataCell,
                                 clusters = as.character(metaclusters_def[[nom_mc]]),
                                 metacluster.name = nom_mc)
}

ordre_mc <- names(metaclusters_def)
DataCell@statistic <- data.frame()

# A. Cinétique globale vs Baseline (BPD19)
tps_post <- c("PPD03", "PPD08", "PPD14", "PPD57", "PBD03", "PBD08", "PBD14", "PBD28")
for (tp in tps_post) {
  DataCell <- computeStatistics(DataCell,
                                condition = selectSamples(DataCell, timepoint = tp),
                                ref.condition = selectSamples(DataCell, timepoint = "BPD19"),
                                comparison = paste0(tp, " vs. BPD19"),
                                test.statistics = "wilcox.test",
                                paired = FALSE)
}

# B. Effet propre du Boost vs Pré-Boost (PPD57)
tps_boost <- c("PBD03", "PBD08", "PBD14", "PBD28")
for (tp in tps_boost) {
  DataCell <- computeStatistics(DataCell,
                                condition = selectSamples(DataCell, timepoint = tp),
                                ref.condition = selectSamples(DataCell, timepoint = "PPD57"),
                                comparison = paste0(tp, " vs. PPD57"),
                                test.statistics = "wilcox.test",
                                paired = FALSE)
}

# C. Comparaison directe Boost vs Prime aux jours équivalents (J03, J08, J14)
for (j in c("03", "08", "14")) {
  DataCell <- computeStatistics(DataCell,
                                condition = selectSamples(DataCell, timepoint = paste0("PBD", j)),
                                ref.condition = selectSamples(DataCell, timepoint = paste0("PPD", j)),
                                comparison = paste0("PBD", j, " vs. PPD", j),
                                test.statistics = "wilcox.test",
                                paired = FALSE)
}

write.csv(DataCell@statistic, "./03_results/15_tableau_statistiques_metaclusters.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# 6. VISUALISATIONS FINALES (3 HEATMAPS STATS, VOLCANOS, BOXPLOTS)
# ------------------------------------------------------------------------------
plot_stat_hm <- function(sub_df, motif_x, ordre_x, titre, fichier, w) {
  sub_df$meta  <- factor(as.character(sub_df$clusters), levels = rev(ordre_mc))
  sub_df$x_lab <- factor(sub(motif_x, "", sub_df$comparison), levels = ordre_x)
  sub_df$score <- -log10(sub_df$pvalue) * sign(sub_df$lfc)
  sub_df$texte <- paste0(round(sub_df$lfc, 1), ifelse(sub_df$pvalue < 0.05, "*", ""))
  
  g <- ggplot(sub_df, aes(x = x_lab, y = meta, fill = score)) +
    geom_tile(color = "white", linewidth = 0.7) +
    geom_text(aes(label = texte), size = 3.8) +
    scale_fill_gradient2(low = "#E69F00", mid = "white", high = "#2166AC", midpoint = 0,
                         name = "-log10(p) signé") +
    labs(title = titre, x = NULL, y = NULL,
         caption = "Valeur = log2(Fold-Change) ; * = p < 0,05 (test de Wilcoxon)") +
    theme_minimal() +
    theme(axis.text.x = element_text(size = 10.5, angle = 20, hjust = 1),
          axis.text.y = element_text(size = 11),
          plot.title = element_text(face = "bold", size = 12),
          panel.grid = element_blank())
  ggsave(fichier, g, width = w, height = 5.2, dpi = 300)
}

plot_stat_hm(DataCell@statistic[grepl("vs\\. BPD19$", DataCell@statistic$comparison), ],
             " vs\\. BPD19", tps_post,
             "Cinétique globale par rapport à la baseline (BPD19)",
             "./03_results/16A_stats_vs_BPD19.png", w = 9.5)

plot_stat_hm(DataCell@statistic[grepl("vs\\. PPD57$", DataCell@statistic$comparison), ],
             " vs\\. PPD57", tps_boost,
             "Effet propre du Boost par rapport à l'état pré-Boost (PPD57)",
             "./03_results/16B_stats_Boost_vs_PPD57.png", w = 7)

plot_stat_hm(DataCell@statistic[grepl("vs\\. PPD(03|08|14)$", DataCell@statistic$comparison), ],
             "", c("PBD03 vs. PPD03", "PBD08 vs. PPD08", "PBD14 vs. PPD14"),
             "Comparaison directe Boost vs. Prime à temps équivalent",
             "./03_results/16C_stats_Boost_vs_Prime.png", w = 7)

pdf("./03_results/17_volcanos_metaclusters.pdf", width = 7, height = 7)
for (comp in unique(DataCell@statistic$comparison)) {
  print(plotVolcano(DataCell, comparison = comp,
                    th.pv = 1.3, th.fc = 1.5, plot.text = TRUE))
}
dev.off()

pdf("./03_results/18_boxplots_metaclusters.pdf", width = 10, height = 6)
for (nom_mc in ordre_mc) {
  print(plotBoxplot(DataCell, clusters = nom_mc, samples = NULL,
                    value.y = "percentage", observation = "timepoint",
                    test.statistics = "wilcox.test") +
          ggplot2::labs(title = nom_mc))
}
dev.off()

saveRDS(DataCell, "./03_results/DataCell_metaclusters_final.rds")