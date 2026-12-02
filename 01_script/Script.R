setwd("C:/Ce qui touche à R/Mes scripts/2026_M2_TpCyto")

list.files("02_data", recursive = TRUE)

fcs_files <- list.files(
  "02_data",
  pattern = "\\.fcs$",
  recursive = TRUE,
  full.names = TRUE,
  ignore.case = TRUE
)

install.packages("Rtsne")
install.packages("uwot")

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("flowCore")

library("devtools")
install_github("tchitchek-lab/CellVizR")

library(flowCore)
library(Rtsne)
library(uwot)
library(BiocManager)


sample1 <- read.FCS(
  fcs_files[1],
  transformation = FALSE
)

# Nombre de cellules et de marqueurs
dim(exprs(sample1))

# Noms des marqueurs
colnames(exprs(sample1))

# Résumé statistique
summary(exprs(sample1))

# Récupérer les données sous forme de matrice
data1 <- exprs(sample1)

# Récupérer les noms biologiques des marqueurs
marker_names <- pData(parameters(sample1))$desc

# Remplacer les noms des colonnes
colnames(data1) <- marker_names

# Vérifier le résultat
colnames(data1)


summary(data1)






