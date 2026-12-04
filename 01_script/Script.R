setwd("C:/Ce qui touche à R/Mes scripts/2026_M2_TpCyto")

dir.create("./03_results", showWarnings = FALSE)

install.packages("devtools")
devtools::install_github("tchitchek-lab/CellVizR")
library(flowCore)
library(ggplot2)
library(Rtsne)
library(uwot)
library(dplyr)
library(pheatmap)
library(CellVizR)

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

colnames(data)[seq_along(marker_names)] <- marker_names   #changer noms ds colonnes par les marqueurs


# 2.MÉTADONNÉES, DOWN-SAMPLING & TRI DES COLONNES ---

# 1. Extraire le timepoint et le macaque 
data$timepoint <- sapply(strsplit(data$sample, "_"), function(x) x[1])
data$macaque   <- sapply(strsplit(data$sample, "_"), function(x) x[2])

# 2. Down-sampling : on prend 25 000 cellules au hasard
set.seed(123)
downsampled_data <- data[sample(nrow(data), 25000), ]

# 3. On enlève les colonnes techniques pour ne garder que les 31 marqueurs biologiques
colonnes_a_enlever <- c("Time", "Cell_length", "Dead", "Beads", "Cells", "sample", "timepoint", "macaque")
cleaned_data <- downsampled_data[, !colnames(downsampled_data) %in% colonnes_a_enlever]

# 4. Down-sampling (25 000 cellules prises au hasard sur les 45 fichiers)
set.seed(123)
downsampled_data <- data[sample(nrow(data), 25000), ]

# 5. Run t-SNE with default parameters
set.seed(123)
tsne_result <- Rtsne(cleaned_data,
                     dims = 2,
                     num_threads = 4)

# 6. Store t-SNE coordinates for visualization
downsampled_data$tSNE_1 <- tsne_result$Y[, 1]
downsampled_data$tSNE_2 <- tsne_result$Y[, 2]

#Faire passer notre deuxieme cells en cells.1 caar on peut pas paas faire si 2 colonnes ont mm noms
colnames(downsampled_data) <- make.unique(
  colnames(downsampled_data)
)

# 8. Create a comprehensive t-SNE visualization
ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(aes(color = sample), alpha = 0.5)

# 9. TSNE individuels
ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(aes(color = sample), alpha = 0.5) +
  facet_wrap(~sample)

# Nom court pour les bandeaux (adapte le motif à tes noms)
downsampled_data$label <- sub("_CD4$", "", downsampled_data$sample)

# Ordre logique des panneaux (par timepoint puis par macaque)
downsampled_data$label <- factor(downsampled_data$label,
                                 levels = sort(unique(downsampled_data$label)))

ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(aes(color = label), alpha = 0.5, size = 0.4,
             show.legend = FALSE) +
  facet_wrap(~label, ncol = 6) +
  theme_bw() +
  theme(
    strip.text  = element_text(size = 6, margin = margin(1, 1, 1, 1)),
    axis.text   = element_blank(),
    axis.ticks  = element_blank(),
    panel.grid  = element_blank(),
    panel.spacing = unit(0.2, "lines")
  )

#creer les conditions
downsampled_data$condition <- sub("_.*", "", downsampled_data$sample)
downsampled_data$macaque <- sapply(strsplit(downsampled_data$sample, "_"), function(x) x[2])

#ordre chrono
ordre <- c("BPD19",                                  # avant vaccin
           "PBD03", "PBD08", "PBD14", "PBD28",       # après vaccin
           "PPD03", "PPD08", "PPD14", "PPD57")       # après boost

downsampled_data$condition <- factor(downsampled_data$condition, levels = ordre)


ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2)) +
  geom_point(data = select(downsampled_data, -condition),   # nuage complet en gris
             color = "grey85", size = 0.2) +
  geom_point(aes(color = macaque), alpha = 0.6, size = 0.4) +
  facet_wrap(~condition, ncol = 3) +
  guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  theme_bw() +
  theme(strip.text = element_text(size = 9, face = "bold"),
        axis.text = element_blank(), axis.ticks = element_blank(),
        panel.grid = element_blank())

#Deux cellules proches sur le tSNE ont un phénotype proche (elles expriment à peu près les mêmes marqueurs aux mêmes niveaux).
#Une condition concentrée dans une zone veut dire que ses CD4 sont en majorité dans un ou quelques états phénotypiques précis. C'est le cas de BPD19, dont les cellules sont regroupées au centre.
#Une condition étalée partout (PBD03, PPD57) a des CD4 aux phénotypes variés, avec un peu de tous les états.
#Un amas isolé qui apparaît (en bas à droite à PBD14-PBD28) correspond à un état phénotypique qui n'existait presque pas avant, et qui se développe après vaccin.

# Perform k-means clustering
set.seed(123)
kmeans_result <- kmeans(downsampled_data[, c("tSNE_1", "tSNE_2")], centers = 50)
# Test with different number of clusters
downsampled_data$cluster <- as.character(kmeans_result$cluster)
library(ggplot2)
# Visualize cluster assignments on t-SNE plot
ggplot(downsampled_data, aes(x = tSNE_1, y = tSNE_2, color=cluster)) +
  geom_point(size = 0.2) +
  xlab("tSNE-1") +
  ylab("tSNE-2") +
  theme_bw() +
  theme(aspect.ratio=1,
        legend.position = "none",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

#tableau des pourventages 
tab  <- table(downsampled_data$condition, downsampled_data$cluster)
prop <- prop.table(tab, margin = 1) * 100
prop <- prop[, order(as.numeric(colnames(prop)))]  #cluster dans l'ordre croissant

#installer pheatmap sii pas deja fait 
pheatmap(prop,
         cluster_rows = FALSE,
         scale = "column",
         angle_col = 0,
         fontsize_col = 7,
         border_color = NA)

marq <- aggregate(cleaned_data, by = list(cluster = downsampled_data$cluster), FUN = median)
rownames(marq) <- marq$cluster
marq$cluster <- NULL

pheatmap(t(as.matrix(marq)),
         color = colorRampPalette(c("lightyellow", "yellow", "orange", "red", "darkred"))(100),
         cutree_cols = 6,
         cellwidth = 16,       # largeur d'une case en pixels
         cellheight = 16,      # même valeur = cases carrées
         border_color = NA,
         angle_col = 0,        # numéros de clusters droits
         fontsize_row = 10,
         fontsize_col = 9,
     )
