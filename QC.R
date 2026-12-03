library(flowCore)
library(ggplot2)
library(Rtsne)
library(uwot)
library(gridExtra)
setwd("C:/Users/Youcef_Bnck/Downloads/T-cells_CD4p")
length(list.files("./02_data", pattern = "\\.fcs$"))
# 1. Charger tous les fichiers FCS du dossier
fcs_files <- list.files("./02_data", pattern = "\\.fcs$", full.names = TRUE)
flow_set <- read.flowSet(fcs_files, truncate_max_range = FALSE)

# 2. Récupérer les noms biologiques depuis le 1er échantillon
marker_names <- pData(parameters(flow_set[[1]]))$desc

# 3. Remplacer le NA de la colonne Time par "Time"
marker_names[is.na(marker_names)] <- "Time"

# 4. Transformation Arcsinh
cols_a_transformer <- colnames(flow_set)
transformation <- arcsinhTransform()
transform_list <- transformList(from = cols_a_transformer, tfun = transformation)
transformed_flowset <- transform_list %on% flow_set

# 5. Regrouper les 45 fichiers dans un seul tableau (data.frame)
data <- data.frame()
for (i in 1:length(transformed_flowset)) {
  sample_name <- basename(fcs_files)[i]
  sample_name <- gsub("\\.fcs$", "", sample_name)
  
  sample_data <- data.frame(exprs(transformed_flowset[[i]]))
  sample_data$sample <- sample_name
  data <- rbind(data, sample_data)
}
colnames(data) <- c(marker_names, "sample")
dim(data) # AJOUT : donne aux colonnes les noms biologiques de l'étape 2.
# 2.MÉTADONNÉES, DOWN-SAMPLING & TRI DES COLONNES ---

# 1. Extraire le timepoint et le macaque 
data$timepoint <- sapply(strsplit(data$sample, "_"), function(x) x[1])
data$macaque   <- sapply(strsplit(data$sample, "_"), function(x) x[2])
data$timepoint <- factor(data$timepoint, levels = c(
  "BPD19", "PPD03", "PPD08", "PPD14", "PPD57", "PBD03", "PBD08", "PBD14", "PBD28"))
# AJOUT : timepoints dans l'ordre chronologique (sinon ordre alphabétique dans les graphiques)

# 2. Down-sampling : on prend 25 000 cellules au hasard
set.seed(123)
downsampled_data <- data[sample(nrow(data), 25000), ]

# 3. On enlève les colonnes techniques pour ne garder que les 31 marqueurs biologiques
downsampled_data <- downsampled_data[, !colnames(downsampled_data) %in% c(
  "Time", "Cell_length", "Dead", "Beads", "Cells")] #TP etape 8 d'abord dans le downsampled_data
colonnes_a_enlever <- c("Time", "Cell_length", "Dead", "Beads", "Cells", "sample", "timepoint", "macaque","CD3","CD4","CD8") # AJOUT : CD3, CD4, CD8 (cellules déjà triées CD4+)
cleaned_data <- downsampled_data[, !colnames(downsampled_data) %in% colonnes_a_enlever]
ncol(cleaned_data)

# CONTRÔLE QUALITÉ DES ÉCHANTILLONS
# QC 1. Nombre de cellules dans chaque fichier (comme table(data$sample) dans le TP R)
cellules_par_echantillon <- as.data.frame(table(data$sample))
colnames(cellules_par_echantillon) <- c("sample", "n_cellules")
cellules_par_echantillon
p <- ggplot(cellules_par_echantillon, aes(x = sample, y = n_cellules)) +
  geom_col() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
p
ggsave("./03_result/qc_cellules_par_echantillon.png", plot = p, width = 12, height = 5)

#QC_DATA
set.seed(123)
lignes <- sample(nrow(data), 25000)
qc_data <- data[lignes, c("Time", "Cell_length", "Dead", "Beads", "CD3", "CD4", "CD8", "sample")]
qc_data$timepoint <- sapply(strsplit(qc_data$sample, "_"), function(x) x[1])
qc_data$macaque   <- sapply(strsplit(qc_data$sample, "_"), function(x) x[2])
# AJOUT : annule l'arcsinh sur Time pour retrouver le vrai temps d'acquisition
qc_data$Time <- 5 * sinh(qc_data$Time)
dim(qc_data)


# QC 2. Pureté du tri : CD4 fort et CD8 faible dans chaque échantillon (TP R étapes 7 et 9)
p <- ggplot(qc_data, aes(x = CD4, y = CD8)) +
  geom_point(alpha = 0.3, size = 0.5) +
  facet_wrap(~sample)
p
ggsave("./03_result/qc_CD4_CD8_par_echantillon.png", plot = p, width = 16, height = 14)

# QC 3. Viabilité et billes : Dead et Beads doivent rester bas partout (AJOUT)
p <- ggplot(qc_data, aes(x = sample, y = Dead)) +
  geom_boxplot(outlier.size = 0.3) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
p
ggsave("./03_result/dead_par_echantillon.png", plot = p, width = 12, height = 5)
p <- ggplot(qc_data, aes(x = sample, y = Beads)) +
  geom_boxplot(outlier.size = 0.3) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))
p
ggsave("./03_result/qc_beads_par_echantillon.png", plot = p, width = 12, height = 5)

# QC 4. Effet batch : date d'acquisition de chaque fichier
entetes <- read.FCSheader(fcs_files)
dates <- sapply(entetes, function(x) if ("$DATE" %in% names(x)) x[["$DATE"]] else NA)
batch <- data.frame(sample = gsub("\\.fcs$", "", basename(fcs_files)), date = dates)
batch                                         # une date par timepoint

# Médiane, par échantillon, de marqueurs qui ne devraient pas changer avec le vaccin
medianes <- aggregate(qc_data[, c("CD3", "CD4", "Cell_length", "Dead")],
                      by = list(sample = qc_data$sample), FUN = median)
medianes <- merge(medianes, batch, by = "sample")
medianes$timepoint <- factor(sapply(strsplit(medianes$sample, "_"), function(x) x[1]),
                             levels = c("BPD19", "PPD03", "PPD08", "PPD14", "PPD57", "PBD03", "PBD08", "PBD14", "PBD28"))
medianes$macaque <- sapply(strsplit(medianes$sample, "_"), function(x) x[2])

# Une ligne par macaque 
for (m in c("CD3", "CD4", "Cell_length", "Dead")) {
  p <- ggplot(medianes, aes(x = timepoint, y = .data[[m]], group = macaque, color = macaque)) +
    geom_point(size = 2) +
    geom_line() +
    theme_bw()
  ggsave(paste0("./03_result/qc_batch_", m, ".png"), plot = p, width = 8, height = 4)
}

# 4. t-SNE sur les 27 marqueurs de cleaned_data (TP t-SNE étape 8,
set.seed(123)
tsne_result <- Rtsne(cleaned_data, dims = 2, num_threads = 4)
downsampled_data$tSNE_1 <- tsne_result$Y[, 1]
downsampled_data$tSNE_2 <- tsne_result$Y[, 2]

# 5. Vue générale : une couleur par timepoint (TP t-SNE étape 9)
ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(aes(color = timepoint), alpha = 0.5)

# 6. Une carte par timepoint : où les cellules changent après le prime et le boost
p <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(aes(color = timepoint), alpha = 0.5) +
  facet_wrap(~timepoint)
p
ggsave("./03_result/tsne_par_timepoint.png", plot = p, width = 12, height = 10)

# 7. Une carte par macaque : une île présente chez un seul animal = effet individuel
p <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(aes(color = macaque), alpha = 0.5) +
  facet_wrap(~macaque)
p
ggsave("./03_result/tsne_par_macaque.png", plot = p, width = 12, height = 8)

# 8. Une carte par marqueur, enregistrée dans 03_result (boucle optionnelle du TP)
for (marker in colnames(cleaned_data)) {
  p <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
    geom_point(aes(color = .data[[marker]]), alpha = 0.5) +  # MODIFIÉ : aes_string (TP) est obsolète
    scale_color_viridis_c() +
    labs(color = marker)
  ggsave(paste0("./03_result/tsne_", marker, ".png"), plot = p, width = 6, height = 5)
}

#Carte par marqueur : quelles îles sont CD45RA+ (naïves), CD95+ (mémoire), FoxP3+ (Treg), Ki67+ (en division)… Note pour chaque grande île ses 2 ou 3 marqueurs forts.
# Carte par timepoint : une île qui grossit ou apparaît après PPD08 ou PBD08 est une population qui répond au vaccin.
# Carte par macaque : les 5 animaux doivent occuper les mêmes îles. Une île propre à un seul macaque est un effet individuel, pas un effet du vaccin.
# Ce qui ne se lit pas : la taille des îles et la distance entre elles ne veulent rien dire sur un t-SNE.

# 9. k-means sur la carte t-SNE : 50 clusters (TP t-SNE étape 10)
set.seed(123)
kmeans_result <- kmeans(downsampled_data[, c("tSNE_1", "tSNE_2")], centers = 50,
                        iter.max = 50) 
downsampled_data$cluster <- as.character(kmeans_result$cluster)
p <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2, color = cluster)) +
  geom_point(size = 0.2) +
  xlab("tSNE-1") +
  ylab("tSNE-2") +
  theme_bw() +
  theme(aspect.ratio = 1,
        legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
p
ggsave("./03_result/tsne_clusters_kmeans.png", plot = p, width = 7, height = 7)

# 10. UMAP sur les mêmes 27 marqueurs, puis k-means (TP t-SNE étape 11)
set.seed(123)                                        # AJOUT : la même UMAP à chaque fois
umap_result <- uwot::umap(cleaned_data)
downsampled_data$UMAP_1 <- umap_result[, 1]
downsampled_data$UMAP_2 <- umap_result[, 2]
set.seed(123)
kmeans_result_umap <- kmeans(downsampled_data[, c("UMAP_1", "UMAP_2")], centers = 50,
                             iter.max = 50) 
downsampled_data$cluster_umap <- as.character(kmeans_result_umap$cluster)

# 11. Les deux cartes côte à côte (TP t-SNE étape 11)

p1 <- ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(aes(color = cluster), alpha = 0.5) +
  theme_bw() + theme(aspect.ratio = 1, legend.position = "none")
p2 <- ggplot(downsampled_data, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(aes(color = cluster_umap), alpha = 0.5) +
  theme_bw() + theme(aspect.ratio = 1, legend.position = "none")
grid.arrange(p1, p2, ncol = 2)

ggsave("./03_result/umap_clusters_kmeans.png", plot = p2, width = 7, height = 7)
ggsave("./03_result/comparaison_tsne_umap.png", plot = arrangeGrob(p1, p2, ncol = 2),
       width = 12, height = 6) 
# 3. Carte UMAP et 50 clusters 
                                                  
DataCell <- generateManifold(DataCell, method = "UMAP")
DataCell <- identifyClusters(DataCell, space = 'manifold', method = "kmeans", centers = 50)
plotManifold(DataCell, markers = "clusters") + ggplot2::guides(color = "none")
plotManifold(DataCell, markers = "CD45RA")
hm.exp <- plotHmExpressions(DataCell)
gridExtra::grid.arrange(hm.exp)

