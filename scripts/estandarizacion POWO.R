library(readxl)
library(ggtree)
library(ggplot2)
library(ape)
library(data.table)
library(phytools)
library(tidyr)
library(dplyr)
library(stringr)
library(here)
library(devtools)


# species <- read_excel("data/Species_list_POWO.xlsx")
# 
# genus <- species %>%
#   filter(lengths(strsplit(trimws(Species_accepted), "\\s+")) < 2) # Nos quedamos con las filas que tengan menos de dos palabras (generos)
# 
# length(genus$Species_accepted)
# 
# unique_genus <- n_distinct(genus$Species_accepted)
# 
# generos_unicos <- data.frame(
#   Species_accepted = unique(genus$Species_accepted)
# )
# 
# write.csv(generos_unicos,"data/unique_genus.csv", row.names = FALSE)

 # Compruebo manualmente los posibles errores ortográficos en excel.
 # Cargamos los datos modificados:
genus_accepted <- read.csv("data/unique_genus.csv")

View(Species_list_POWO)

Species_list_POWO <- read_excel("data/Species_list_POWO.xlsx", sheet=1)
