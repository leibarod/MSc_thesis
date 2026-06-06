library(ape)
library(picante)
library(dplyr)
library(stringr)
library(reshape2)
library(readxl)
library(here)
library(tidyverse)   
library(readxl)      
library(stringr)
library(tibble)
library(data.table)
library(phytools)
library(ggtree)

# leer bbdd
datos <- read_excel("data/etno-dis-mad-yas3.xlsx")

# Ajustes de las familias de la base de datos
datos$Family<-gsub("Compositae","Asteraceae", datos$Family) # Asteraceas y Compuestas son las mismas familias
datos$Family<-gsub("Thymelaceae", "Thymelaeaceae", datos$Family)
# Ajustamos los géneros con faltas de ortografía:
datos$Genus <- gsub("Hyeronima", "Hieronyma",datos$Genus)
datos$Genus <- gsub("Chamaerodea", "Chamaedorea", datos$Genus)
datos$Genus <- gsub("Atalea", "Attalea", datos$Genus)
datos$Genus <- gsub("Crematosperma", "Cremastosperma", datos$Genus)

# Filtramos las cosas con las que no vamos a trabajar
ejemplo_etno <- datos %>%
  filter(
    !grepl("Indet|Sin colecta|Cyatheaceae|Gnetaceae", Family), # Eliminamos las familias sin determinar, una familia de helechos y una de gimnospermas
    !grepl("WILD ANIMAL|MARKETED|ANIMAL FOOD|OTHER|CONSTRUCTION_CULTURAL USES|TOXIC|ENVIRONMENTAL", Category), # Eliminamos las categorías de uso que no utilizamos
    Comunidad != "Aguapolo" # Eliminamos esta comunidad porque su información no es de buena calidad
  )

# Preparamos nuestros datos según las especies de nuestra lista limpia
Species_list_POWO <- read_excel("data/Species_list_POWO.xlsx", sheet=1)

ejemplo_etno_actualizado <- ejemplo_etno %>% # Unimos las tablas para tener una columna con el nombre aceptado ("Especies aceptado")
  left_join(Species_list_POWO,
            by = c("Species" = "Original_species")) %>% 
  filter(str_count(Species_accepted, " ") >= 1) # Eliminamos géneros de morfoespecies

# Ajustamos los nombres de los tips del árbol a POWO:
ejemplo_etno_species <- ejemplo_etno_actualizado %>%
  mutate(Species_accepted = str_replace_all(Species_accepted, " ", "_")) %>% 
  dplyr::select(Species_accepted)

species_bbdd <- unique(ejemplo_etno_species) # 1791

species_backbone <- read_excel(here("data/backbone/Tree_spp_POWO_2.xlsx")) %>% # Cargamos la tabla con la información de los nombres
  mutate(
    input_name = str_replace_all(input_name, " ", "_"),
    accepted_name = str_replace_all(accepted_name, " ", "_")) %>%  # guiones bajos para que coincida con el árbol
  select(input_name, accepted_name)

# leemos un árbol (para familias no hace falta más)
trees=NULL
for(i in 1:100) {
  tree=load(paste0("data/Trees_Leiba/Tree", i,".RData"))
  trees[[i]] <- get(tree)
}
arbol=trees[[1]]
setwd(here())

# Tabla con nombres correctos
table <- species_backbone %>% 
  right_join(species_bbdd,
             by = c("accepted_name" = "Species_accepted"))

checked <- table %>%
  mutate(match = accepted_name %in% trees[[1]]$tip.label)

my_species_final <- checked %>%
  mutate(species_input = case_when(
    match == TRUE ~ input_name,
    match == FALSE ~ accepted_name))

# reemplazamos los nombres en el árbol
arbol$tip.label <- sapply(arbol$tip.label, function(x) {
  if(x %in% my_species_final$input_name){
    my_species_final$species_input[match(x, my_species_final$input_name)]
  } else {
    x  
  }
}) %>% as.character()
  
# eliminamos duplicados
duplicados <- arbol$tip.label[duplicated(arbol$tip.label)]
if(length(duplicados) > 0){
  arbol <- drop.tip(arbol, duplicados)
}

arbol <- drop.tip(arbol, c("Moquilea_guianensis",
                           "Dalbergia_atropurpurea",
                           "Palicourea_attenuata",
                           "Pouteria_hispida",
                           "Guatteria_olivacea"))

# CORTAMOS A GÉNERO
tree.genero <- arbol
tree.genero$tip.label <- stringr::word(tree.genero$tip.label, 1, sep = "_")
dup_idx <- which(duplicated(tree.genero$tip.label))
if(length(dup_idx) > 0){
  tree.genero <- drop.tip(tree.genero, dup_idx)
}

length(tree.genero$tip.label) # 534

# CORTAMOS A FAMILIA
# Tabla con información genero | familia
fam_genus_spp <- ejemplo_etno_actualizado %>%
  mutate(Species_accepted = str_replace_all(Species_accepted, " ", "_")) %>% # cambiamos los espacios por guines bajos
  mutate(Genus_accepted = word(Species_accepted, 1, sep = "_")) %>%  # Ajustamos la columna de Genus para que contenga los nombres estandarizados con POWO
  select(Family, Genus_accepted) %>%
  distinct(Family, .keep_all = TRUE) # esto devuelve una fila por familia, manteniendo el primer género que aparece

generos_a_conservar <- fam_genus_spp$Genus_accepted

tips_a_eliminar <- setdiff(tree.genero$tip.label, generos_a_conservar) # eliminamos los tips que no están en la tabla

tree.genero.podado <- drop.tip(tree.genero, tips_a_eliminar) # podamos el arbol

tip_labels_actuales <- tree.genero.podado$tip.label # Vector de familias correspondientes a cada tip label

indices <- match(tip_labels_actuales, fam_genus_spp$Genus_accepted) # Buscamos el índice de cada tip en la tabla

tree.genero.podado$tip.label <- fam_genus_spp$Family[indices] # Reemplazamos directamente por la familia

write.tree(tree.genero.podado, "resultados/tree_fam.nwk")

###### SEÑAL FILOGENÉTICA #####

# RIQUEZA RELATIVA

# Preparamos los datos:
table_bbdd <- ejemplo_etno_actualizado %>%
  mutate(Species_accepted = str_replace_all(Species_accepted, " ", "_")) %>% # cambiamos los espacios por guines bajos
  mutate(Genus_accepted = word(Species_accepted, 1, sep = "_"))

# - Número total de especies por familia
total_sp_family <- table_bbdd %>% 
  distinct() %>%
  group_by(Family) %>%
  summarize(Total_species = n_distinct(Species_accepted), .groups = "drop")

# - Número de especies relativo por familia y categoría
table_category_family <- table_bbdd %>% 
  select(Family, Category, Species_accepted) %>% 
  distinct() %>%                      
  group_by(Family, Category) %>%      
  summarize(Species_number = n_distinct(Species_accepted), .groups = "drop") %>%
  left_join(total_sp_family, by = "Family") %>% 
  mutate(Relative_species = Species_number / Total_species) %>% 
  na.omit()

# - Completamos la tabla con todas las combinaciones familia × categoría 
all_categories <- unique(table_category_family$Category) # Categorías de uso

family_tree <- tree.genero.podado$tip.label

table_full <- table_category_family %>%
  complete(
    Family = family_tree,
    Category = all_categories,
    fill = list(Relative_species = 0)) %>%  # rellenamos con 0 cuando no hay usos registrados
  filter(!is.na(Family), Family != "0") # Eliminamos los posibles 0 y NAs

# Analisis lambda:
pi_family <- list()

for(cat in unique(table_full$Category)) {
  data_full <- table_full %>% filter(Category == cat)
  data_full_vec <- setNames(data_full$Relative_species, data_full$Family)
  
  pi_family[[cat]] <- phylosig(tree.genero.podado, data_full_vec,
                        method = "lambda", test = TRUE)
}

# resultados en tabla
pi_family_table <- map_df(names(pi_family), function(cat) {
  res <- pi_family[[cat]]
  tibble(
    Category = cat,
    Lambda = res$lambda,
    P_value = res$P
  )
})

write.csv(pi_family_table, "C:/Users/Leiba/OneDrive/Escritorio/TFM/Análisis/resultados/pi_family_riqueza.csv", row.names = F)

# Ploteamos el árbol
heatmap_data <- table_full %>% # utilizamos la tabla con todas las combinaciones posibles familia x categoría que hicimos antes (table_full)
  select(Family, Category, Relative_species) %>%
  pivot_wider( # convertimos los datos de long a wide
    names_from = Category,
    values_from = Relative_species,
    values_fill = 0 # Si una familia no tiene uso en una categoría, se pone 0
  )

heatmap_matrix <- as.data.frame(heatmap_data) # convertimos esta matriz en un data frame para que gheatmap() lo pueda utilizar.

# Usamos las familias como nombres de fila, ya que los heatmaps en ggtree usan filas = tips del árbol, por lo que cada fila tiene que tener como nombre la familia
row.names(heatmap_matrix) <- heatmap_matrix$Family 
heatmap_matrix$Family <- NULL

heatmap_matrix <- heatmap_matrix[tree.genero.podado$tip.label, ] # ordenamos las filas igual que el árbol para alinear el heatmap con el árbol

# Creamos el árbol
pc <- ggtree(tree.genero.podado, layout = 'circular', alpha=0.5) + 
  geom_tiplab(aes(label = label), fill = 'white', size = 2, align = T)

# Añadimos el heatmap al árbol
p <- gheatmap( # utilizamos gheatmap en lugar de faceplot() que no vale para árboles circulares
  pc,
  heatmap_matrix,
  offset = 50, #distancia entre el árbol y el heatmap (ponemos mucha para que se lean las familias)
  width = 0.4,
  colnames = TRUE,
  colnames_angle = 90,
  colnames_offset_y = 0.5,
  font.size = 3
)

# Escala de color
p <- p +
  scale_fill_gradient(
    low = "white",
    high = "darkred",
    name = "Relative species"
  ) +
  theme(
    legend.position = "left"
  )

ggsave(height = 10, width = 12, "resultados/heattree_fam.png",p, scale = 0.8)


# ABUNCANCIA RELATIVA

# Utilizamos la misma tabla de datos de antes (table_bbdd) que completamos con "Genus_accepted"
# - Número total de individuos por familia
total_item_family <- table_bbdd %>% 
  distinct() %>%
  group_by(Family) %>%
  summarize(Total_item = n_distinct(Item), .groups = "drop")

# - Número de individuos relativo por familia y categoría
table_category_family2 <- table_bbdd %>% 
  select(Family, Category, Item) %>% 
  distinct() %>%                      
  group_by(Family, Category) %>%      
  summarize(Item_number = n_distinct(Item), .groups = "drop") %>%
  left_join(total_item_family, by = "Family") %>% 
  mutate(Relative_item = Item_number / Total_item) %>% 
  na.omit()

# - Completamos la tabla con todas las combinaciones familia × categoría 
all_categories2 <- unique(table_category_family2$Category) # Categorías de uso

family_tree <- tree.genero.podado$tip.label

table_full2 <- table_category_family2 %>%
  complete(
    Family = family_tree,
    Category = all_categories2,
    fill = list(Relative_item = 0)) %>%  # rellenamos con 0 cuando no hay usos registrados
  filter(!is.na(Family), Family != "0") %>%  # Eliminamos los posibles 0 y NAs
  filter(!is.na(Category), Category != "NA")

# Analisis lambda:
pi_family2 <- list()

for(cat in unique(table_full2$Category)) {
  data_full <- table_full2 %>% filter(Category == cat)
  data_full_vec <- setNames(data_full$Relative_item, data_full$Family)
  
  pi_family2[[cat]] <- phylosig(tree.genero.podado, data_full_vec,
                               method = "lambda", test = TRUE)
}

# resultados en tabla
pi_family_table2 <- map_df(names(pi_family2), function(cat) {
  res <- pi_family2[[cat]]
  tibble(
    Category = cat,
    Lambda = res$lambda,
    P_value = res$P
  )
})

write.csv(pi_family_table2, "C:/Users/Leiba/OneDrive/Escritorio/TFM/Análisis/resultados/pi_family_abundancia.csv", row.names = F)

# Ploteamos el árbol
heatmap_data <- table_full2 %>% # utilizamos la tabla con todas las combinaciones posibles familia x categoría que hicimos antes (table_full)
  select(Family, Category, Relative_item) %>%
  pivot_wider( # convertimos los datos de long a wide
    names_from = Category,
    values_from = Relative_item,
    values_fill = 0 # Si una familia no tiene uso en una categoría, se pone 0
  )

heatmap_matrix <- as.data.frame(heatmap_data) # convertimos esta matriz en un data frame para que gheatmap() lo pueda utilizar.

# Usamos las familias como nombres de fila, ya que los heatmaps en ggtree usan filas = tips del árbol, por lo que cada fila tiene que tener como nombre la familia
row.names(heatmap_matrix) <- heatmap_matrix$Family 
heatmap_matrix$Family <- NULL

heatmap_matrix <- heatmap_matrix[tree.genero.podado$tip.label, ] # ordenamos las filas igual que el árbol para alinear el heatmap con el árbol

# Creamos el árbol
pc <- ggtree(tree.genero.podado, layout = 'circular', alpha=0.5) + 
  geom_tiplab(aes(label = label), fill = 'white', size = 2, align = T)

# Añadimos el heatmap al árbol
p <- gheatmap( # utilizamos gheatmap en lugar de faceplot() que no vale para árboles circulares
  pc,
  heatmap_matrix,
  offset = 50, #distancia entre el árbol y el heatmap (ponemos mucha para que se lean las familias)
  width = 0.4,
  colnames = TRUE,
  colnames_angle = 90,
  colnames_offset_y = 0.5,
  font.size = 3
)

# Escala de color
p <- p +
  scale_fill_gradient(
    low = "white",
    high = "darkred",
    name = "Relative species"
  ) +
  theme(
    legend.position = "left"
  )

ggsave(height = 10, width = 12, "resultados/heattree_fam_abundancia.png",p, scale = 0.8)

# Poaceae y Arecaceae, las familias monocotiledoneas, son las que están muy agrupadas. ¿Que ocurriría si las quitamos?
new_table_bbdd <-table_bbdd %>% 
  filter(
    !grepl("Indet|Sin colecta|Cyatheaceae|Gnetaceae|Arecaceae|Poaceae", Family))

# Las eliminamos tambien del arbol:
tree_sin_mono <- drop.tip(
  tree.genero.podado,
  c("Poaceae", "Arecaceae")
)

family_tree <- tree_sin_mono$tip.label

new_total_item_family <- new_table_bbdd %>% 
      distinct() %>%
      group_by(Family) %>%
      summarize(Total_item = n_distinct(Item), .groups = "drop")
    
table_category_family5 <- new_table_bbdd %>% 
      select(Family, Category, Item) %>% 
      distinct() %>%                      
      group_by(Family, Category) %>%      
      summarize(Item_number = n_distinct(Item), .groups = "drop") %>%
      left_join(new_total_item_family, by = "Family") %>% 
      mutate(Relative_item = Item_number / Total_item) %>% 
      na.omit()
    
all_categories5 <- unique(table_category_family5$Category) 
    
    
    table_full5 <- table_category_family5 %>%
      complete(
        Family = family_tree,
        Category = all_categories5,
        fill = list(Relative_item = 0)) %>%  # rellenamos con 0 cuando no hay usos registrados
      filter(!is.na(Family), Family != "0") %>%  # Eliminamos los posibles 0 y NAs
      filter(!is.na(Category), Category != "NA")
    
    # Analisis lambda:
    pi_family5 <- list()
    
    for(cat in unique(table_full5$Category)) {
      
      data_full <- table_full5 %>% 
        filter(Category == cat)
      
      data_full_vec <- setNames(
        data_full$Relative_item[match(family_tree, data_full$Family)],
        family_tree
      )
      
      pi_family5[[cat]] <- phylosig(
        tree_sin_mono,
        data_full_vec,
        method = "lambda",
        test = TRUE
      )
    }
    


# RIQUEZA DE ESPECIES
#########
riqueza_category_fam <- table_bbdd %>%
  select(Family, Category, Species_accepted) %>% 
  distinct() %>%
  group_by(Family,Category) %>%
  summarize(Total_spp = n_distinct(Species_accepted), .groups = "drop")

all_categories3 <- unique(riqueza_category_fam$Category) # Categorías de uso

family_tree <- tree.genero.podado$tip.label

table_full3 <- riqueza_category_fam %>%
  complete(
    Family = family_tree,
    Category = all_categories3,
    fill = list(Total_spp = 0)) %>%  # rellenamos con 0 cuando no hay usos registrados
  filter(!is.na(Family), Family != "0") %>% # Eliminamos los posibles 0 y NAs de las familias
  filter(!is.na(Category), Category != "NA") # Eliminamos la categoría que se ha creado (NA)
  
pi_family3 <- list()

for(cat in unique(table_full3$Category)) {
  data_full <- table_full3 %>% filter(Category == cat)
  data_full_vec <- setNames(data_full$Total_spp, data_full$Family)
  
  pi_family3[[cat]] <- phylosig(tree.genero.podado, data_full_vec,
                                method = "lambda", test = TRUE)
}

# ABUNDANCIA DE INDIVIDUOS
abundancia_category_fam <- table_bbdd %>%
  select(Family, Category, Item) %>% 
  distinct() %>%
  group_by(Family,Category) %>%
  summarize(Total_item = n_distinct(Item), .groups = "drop")

all_categories4 <- unique(abundancia_category_fam$Category) # Categorías de uso

family_tree <- tree.genero.podado$tip.label

table_full4 <- abundancia_category_fam %>%
  complete(
    Family = family_tree,
    Category = all_categories4,
    fill = list(Total_item = 0)) %>%  # rellenamos con 0 cuando no hay usos registrados
  filter(!is.na(Family), Family != "0") %>% # Eliminamos los posibles 0 y NAs de las familias
  filter(!is.na(Category), Category != "NA") # Eliminamos la categoría que se ha creado (NA)

pi_family4 <- list()

for(cat in unique(table_full4$Category)) {
  data_full <- table_full4 %>% filter(Category == cat)
  data_full_vec <- setNames(data_full$Total_item, data_full$Family)
  
  pi_family4[[cat]] <- phylosig(tree.genero.podado, data_full_vec,
                                method = "lambda", test = TRUE)
}


##############################
### VERSATILIDAD DE USOS ####

table_uses <- ejemplo_etno_actualizado  %>%
  dplyr::select(Family,Use)  %>%
  group_by(Family) %>%
  dplyr::summarize(Use_number = n_distinct(Use))

tabla_limpia_usos<- na.omit(table_uses)

usos<-setNames(tabla_limpia_usos$Use_number,tabla_limpia_usos$Family)

usos_ordenados <- usos[tree.genero.podado$tip.label] ## reordenamos el vector usos para que tenga el mismo orden que las puntas del árbol

phylosig(tree.genero.podado, usos_ordenados,
         method="lambda",test=TRUE)


R.version.string
