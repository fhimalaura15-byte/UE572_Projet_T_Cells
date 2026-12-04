

setwd("C:/Ce qui touche à R/Mes scripts/2026_M2_TpCyto") 

# ==============================================================================
# UE 5BM572 - Projet T cells (CD4+)
# ==============================================================================
library(flowCore)
library(ggplot2)
library(Rtsne)
library(uwot)
library(gridExtra)

# ------------------------------------------------------------------------------
# 1. CHARGEMENT ET TRANSFORMATION
# ------------------------------------------------------------------------------
fcs_files <- list.files("./02_data", pattern = "\\.fcs$",
                        full.names = TRUE, recursive = TRUE)

flow_set <- read.flowSet(fcs_files, truncate_max_range = FALSE)

# Noms biologiques des marqueurs
marker_names <- pData(parameters(flow_set[[1]]))$desc
manquants <- is.na(marker_names)
marker_names[manquants] <- colnames(flow_set)[manquants]

# Transformation arcsinh
transformation <- arcsinhTransform()
transform_list <- transformList(from = colnames(flow_set), tfun = transformation)
transformed_flowset <- transform_list %on% flow_set

# Un seul tableau pour tous les échantillons
noms_echantillons <- gsub("\\.fcs$", "", sampleNames(transformed_flowset))
data <- do.call(rbind, lapply(seq_along(transformed_flowset), function(i) {
  d <- data.frame(exprs(transformed_flowset[[i]]))
  colnames(d) <- marker_names
  d$sample <- noms_echantillons[i]
  d
}))

# Métadonnées : timepoint et macaque
data$timepoint <- sapply(strsplit(data$sample, "_"), function(x) x[1])
data$macaque   <- sapply(strsplit(data$sample, "_"), function(x) x[2])

# Ordre chronologique : BPD < PPD < PBD, puis numéro du jour
ordre_timepoints <- function(tp) {
  tp <- unique(tp)
  prefixe <- factor(substr(tp, 1, 3), levels = c("BPD", "PPD", "PBD"))
  jour <- as.numeric(gsub("\\D", "", tp))
  tp[order(prefixe, jour)]
}
ordre_tp <- ordre_timepoints(data$timepoint)
data$timepoint <- factor(data$timepoint, levels = ordre_tp)

# ------------------------------------------------------------------------------
# 2. DOWN-SAMPLING (25 000 cellules)
# ------------------------------------------------------------------------------
set.seed(123)
downsampled_data <- data[sample(nrow(data), 25000), ]

colonnes_techniques <- c("Time", "Cell_length", "Dead", "Beads", "Cells")
colonnes_meta       <- c("sample", "timepoint", "macaque")
marqueurs_exclus <- c("CD45RA", "CD197", "CD62L", "CD95", "CD127",
                      "FoxP3", "CD279", "CD185", "CD195", "CD107a")

stopifnot(all(marqueurs_exclus %in% colnames(data)))

cleaned_data <- downsampled_data[, !colnames(downsampled_data) %in%
                                   c(colonnes_techniques, colonnes_meta, marqueurs_exclus)]

# Tous les marqueurs biologiques, pour colorer les cartes
marqueurs_viz <- setdiff(colnames(downsampled_data), c(colonnes_techniques, colonnes_meta))

# ------------------------------------------------------------------------------
# 3. CONTRÔLE QUALITÉ
# ------------------------------------------------------------------------------
# QC 1. Nombre de cellules par fichier
cellules_par_echantillon <- as.data.frame(table(data$sample))
colnames(cellules_par_echantillon) <- c("sample", "n_cellules")

p <- ggplot(cellules_par_echantillon, aes(x = sample, y = n_cellules)) +
  geom_col() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave("./03_results/qc_cellules_par_echantillon.png", plot = p, width = 12, height = 5)

# Tableau QC
qc_data <- downsampled_data[, c("Time", "Cell_length", "Dead", "Beads",
                                "CD3", "CD4", "CD8", "sample", "timepoint", "macaque")]
qc_data$Time <- 5 * sinh(qc_data$Time)

# QC 2. Pureté du tri : CD4 fort et CD8 faible
p <- ggplot(qc_data, aes(x = CD4, y = CD8)) +
  geom_point(alpha = 0.3, size = 0.5) +
  facet_wrap(~ sample) +
  theme_bw()
ggsave("./03_results/qc_CD4_CD8_par_echantillon.png", plot = p, width = 16, height = 14)

# QC 3. Viabilité et billes : Dead et Beads
for (canal in c("Dead", "Beads")) {
  p <- ggplot(qc_data, aes(x = sample, y = .data[[canal]])) +
    geom_boxplot(outlier.size = 0.3) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1))
  ggsave(paste0("./03_results/qc_", tolower(canal), "_par_echantillon.png"),
         plot = p, width = 12, height = 5)
}

# ------------------------------------------------------------------------------
# 4. t-SNE, UMAP ET CLUSTERING (k-means)
# ------------------------------------------------------------------------------
set.seed(123)
tsne_result <- Rtsne(cleaned_data, dims = 2, num_threads = 4)

set.seed(123)
umap_result <- uwot::umap(cleaned_data, n_neighbors = 15, min_dist = 0.01)

res <- downsampled_data[, !colnames(downsampled_data) %in% colonnes_techniques]
res$tSNE_1 <- tsne_result$Y[, 1]
res$tSNE_2 <- tsne_result$Y[, 2]
res$UMAP_1 <- umap_result[, 1]
res$UMAP_2 <- umap_result[, 2]

set.seed(123)
km_tsne <- kmeans(res[, c("tSNE_1", "tSNE_2")], centers = 50, iter.max = 50)
res$cluster <- as.character(km_tsne$cluster)

set.seed(123)
km_umap <- kmeans(res[, c("UMAP_1", "UMAP_2")], centers = 50, iter.max = 50)
res$cluster_umap <- as.character(km_umap$cluster)

saveRDS(res, "./03_results/res_tSNE_UMAP.rds")

# ------------------------------------------------------------------------------
# 5. FIGURES
# ------------------------------------------------------------------------------
theme_carte <- theme_bw() + theme(aspect.ratio = 1, panel.grid = element_blank())
marqueurs <- marqueurs_viz

# 5.1 Expression de chaque marqueur sur la carte par timepoint
for (methode in c("UMAP", "tSNE")) {
  x <- paste0(methode, "_1"); y <- paste0(methode, "_2")
  num <- if (methode == "UMAP") "01_UMAP" else "02_tSNE"
  pdf(paste0("./03_results/", num, "_par_timepoint.pdf"), width = 14, height = 4)
  for (marker in marqueurs) {
    p <- ggplot(res, aes(x = .data[[x]], y = .data[[y]], color = .data[[marker]])) +
      geom_point(size = 0.2) +
      facet_wrap(~ timepoint, nrow = 1) +
      scale_color_viridis_c() +
      theme_carte +
      ggtitle(paste(methode, ":", marker))
    print(p)
  }
  dev.off()
}

# 5.2 t-SNE globale : par échantillon puis par timepoint
pdf("./03_results/03_tSNE_globale.pdf", width = 10, height = 7)
print(ggplot(res, aes(x = tSNE_1, y = tSNE_2, color = sample)) +
        geom_point(alpha = 0.5, size = 0.4) +
        theme_carte + theme(legend.position = "none") +
        ggtitle("Carte t-SNE globale (colorée par échantillon)"))
print(ggplot(res, aes(x = tSNE_1, y = tSNE_2, color = timepoint)) +
        geom_point(alpha = 0.5, size = 0.4) +
        theme_carte +
        guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
        ggtitle("Carte t-SNE globale (colorée par timepoint)"))
dev.off()

# 5.3 Grille des échantillons individuels
res$label <- factor(paste(res$timepoint, res$macaque, sep = "_"),
                    levels = as.vector(t(outer(levels(res$timepoint),
                                               sort(unique(res$macaque)),
                                               paste, sep = "_"))))
pdf("./03_results/04_tSNE_individuels.pdf", width = 10, height = 16)
print(ggplot(res, aes(x = tSNE_1, y = tSNE_2, color = label)) +
        geom_point(alpha = 0.5, size = 0.4, show.legend = FALSE) +
        facet_wrap(~ label, ncol = 5) +
        theme_bw() +
        theme(strip.text    = element_text(size = 7, face = "bold",
                                           margin = margin(1, 1, 1, 1)),
              axis.text     = element_blank(),
              axis.ticks    = element_blank(),
              panel.grid    = element_blank(),
              panel.spacing = unit(0.2, "lines")) +
        ggtitle("t-SNE individuels des échantillons"))
dev.off()

# 5.4 t-SNE par timepoint avec nuage gris en fond
pdf("./03_results/05_tSNE_timepoints_nuage_gris.pdf", width = 10, height = 9)
print(ggplot(res, aes(x = tSNE_1, y = tSNE_2)) +
        geom_point(data = res[, c("tSNE_1", "tSNE_2")], color = "grey85", size = 0.2) +
        geom_point(aes(color = macaque), alpha = 0.6, size = 0.4) +
        facet_wrap(~ timepoint, ncol = 3) +
        guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
        theme_bw() +
        theme(strip.text   = element_text(size = 9, face = "bold"),
              axis.text    = element_blank(),
              axis.ticks   = element_blank(),
              panel.grid   = element_blank(),
              aspect.ratio = 1) +
        ggtitle("Évolution des populations CD4+ par timepoint (fond gris = total)"))
dev.off()

# 5.5 Contrôle des macaques
pdf("./03_results/06_controle_macaques.pdf", width = 12, height = 4)
for (methode in c("UMAP", "tSNE")) {
  x <- paste0(methode, "_1"); y <- paste0(methode, "_2")
  print(ggplot(res, aes(x = .data[[x]], y = .data[[y]], color = macaque)) +
          geom_point(size = 0.2) +
          facet_wrap(~ macaque, nrow = 1) +
          theme_carte + theme(legend.position = "none") +
          ggtitle(paste(methode, "par macaque")))
}
dev.off()

# 5.6 Clusters k-means et comparaison t-SNE / UMAP
p_tsne <- ggplot(res, aes(x = tSNE_1, y = tSNE_2, color = cluster)) +
  geom_point(size = 0.2) + xlab("tSNE-1") + ylab("tSNE-2") +
  theme_carte + theme(legend.position = "none")
p_umap <- ggplot(res, aes(x = UMAP_1, y = UMAP_2, color = cluster_umap)) +
  geom_point(size = 0.2) + xlab("UMAP-1") + ylab("UMAP-2") +
  theme_carte + theme(legend.position = "none")

ggsave("./03_results/tsne_clusters_kmeans.png", plot = p_tsne, width = 7, height = 7)
ggsave("./03_results/umap_clusters_kmeans.png", plot = p_umap, width = 7, height = 7)
ggsave("./03_results/comparaison_tsne_umap.png",
       plot = arrangeGrob(p_tsne, p_umap, ncol = 2), width = 12, height = 6)