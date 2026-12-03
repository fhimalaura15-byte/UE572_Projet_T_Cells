# ==============================================================================
# UE 5BM572 - Projet T cells (CD4+)
# Script 0 : Inspection des fichiers FCS
# ==============================================================================
library(flowCore)
library(ggplot2)
library(Rtsne)
library(uwot)
install.packages(c("gridExtra", "BiocManager", "remotes"))
setwd("C:/Users/Youcef_Bnck/Downloads/Projet_Tcells")

# Crée les 3 sous-dossiers : données brutes, scripts, figures
dir.create("02_data")
dir.create("01_script")
dir.create("03_result")
# Affiche le contenu du dossier pour vérifier
list.files()

# 1. Charger tous les fichiers FCS du dossier
fcs_files <- list.files("02_data/", pattern = "\\.fcs$", full.names = TRUE)
length(fcs_files)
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

# 2.MÉTADONNÉES, DOWN-SAMPLING & TRI DES COLONNES ---

# 1. Extraire le timepoint et le macaque 
data$timepoint <- sapply(strsplit(data$sample, "_"), function(x) x[1])
data$macaque   <- sapply(strsplit(data$sample, "_"), function(x) x[2])


# 6. Down-sampling (25 000 cellules prises au hasard sur les 45 fichiers)
set.seed(123)
downsampled_data <- data[sample(nrow(data), 25000), ]

# On garde les marqueurs biologiques
colonnes_techniques <- c("Cell_length", "Cells", "Dead", "Beads", "Time")
downsampled_data <- downsampled_data[, !colnames(downsampled_data) %in% colonnes_techniques]
data_no_tech_channels <- downsampled_data[, !colnames(downsampled_data) %in% c(
  "sample", "CD3", "CD4", "CD8")]

# Vérifie le nombre de marqueurs gardés
ncol(data_no_tech_channels)

colnames(data_no_tech_channels)   # liste les 40 colonnes
dim(data)                         # doit afficher 2135394 37

# Run t-SNE with default parameters
set.seed(123)

tsne_result <- Rtsne(data_no_tech_channels,
                     dims = 2,
                     num_threads = 4)
# Store t-SNE coordinates for visualization
downsampled_data$tSNE_1 <- tsne_result$Y[, 1]
downsampled_data$tSNE_2 <- tsne_result$Y[, 2]

# QC for small clusters
QCS <- QCSmallClusters(DataCell,
                       th.size = 50,
                       plot.device = TRUE)

# QC for uniform clusters
QCU <- QCUniformClusters(DataCell,
                         uniform.test = "both",
                         th.pvalue = 0.05,
                         th.IQR = 2,
                         plot.device = TRUE)
