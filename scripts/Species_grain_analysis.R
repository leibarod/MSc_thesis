library(ape)
library(picante)
library(dplyr)
library(stringr)
library(reshape2)
library(readxl)
library(here)
library(tidyverse)   # dplyr + ggplot2
library(readxl)      # read_excel()
library(stringr)
library(tibble)
library(data.table)
library(ggtree)
library(phytools)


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
  ) # HE ELIMINADO TOXIC PORQUE SOLO TIENE 56 SPP

# Preparamos nuestros datos según las especies de nuestra lista limpia
Species_list_POWO <- read_excel("data/Species_list_POWO.xlsx", sheet=1)

ejemplo_etno_actualizado <- ejemplo_etno %>% # Unimos las tablas para tener una columna con el nombre aceptado ("Especies aceptado")
  left_join(Species_list_POWO,
            by = c("Species" = "Original_species")) %>% 
  filter(str_count(Species_accepted, " ") >= 1) # Eliminamos géneros de morfoespecies

# Ajustamos los nombres de los tips del árbol 1 a POWO:
ejemplo_etno_species <- ejemplo_etno_actualizado %>%
  mutate(Species_accepted = str_replace_all(Species_accepted, " ", "_")) %>% 
  dplyr::select(Species_accepted)

species_bbdd <- unique(ejemplo_etno_species) # 1791

species_backbone <- read_excel(here("data/backbone/Tree_spp_POWO_2.xlsx")) %>% # Cargamos la tabla con la información de los nombres
  mutate(
    input_name = str_replace_all(input_name, " ", "_"),
    accepted_name = str_replace_all(accepted_name, " ", "_")) %>%  # guiones bajos para que coincida con el árbol
  select(input_name, accepted_name)

# leemos los árboles
trees=NULL
for(i in 1:100) {
  tree=load(paste0("data/Trees_Leiba/Tree", i,".RData"))
  trees[[i]] <- get(tree)
}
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

#############
trees_limpios = NULL

for(i in 1:100){
  arbol_filtrado <- trees[[i]]
  
  arbol_filtrado$tip.label <- sapply(arbol_filtrado$tip.label, function(x) { # Función para reemplazar las etiquetas y eliminar duplicados
    if(x %in% my_species_final$input_name){
      my_species_final$species_input[match(x, my_species_final$input_name)]
    } else {
      x  # mantener el nombre original si no está en la tabla
    }
  }) %>% as.character() 
  duplicados <- arbol_filtrado$tip.label[duplicated(arbol_filtrado$tip.label)]
  # Eliminar duplicados
  if(length(duplicados) > 0){
    arbol_filtrado <- drop.tip(arbol_filtrado, duplicados)
  }
  arbol_filtrado2 <- drop.tip(arbol_filtrado,
      c("Moquilea_guianensis", "Dalbergia_atropurpurea", "Palicourea_attenuata", "Pouteria_hispida", "Guatteria_olivacea")) 
    
trees_limpios[[i]] <- arbol_filtrado2
}

# Comprobaciones
any(duplicated(trees_limpios[[3]]$tip.label))  # FALSE

setdiff(ejemplo_etno_species$Species_accepted, trees_limpios[[3]]$tip.label)
setdiff(trees_limpios[[3]]$tip.label, ejemplo_etno_species$Species_accepted)
########

# Matriz de distancias para MNTD + MPD
matrix_reordered_clean <- ejemplo_etno_actualizado %>%
  select(Species_accepted, Category) %>%
  mutate(Category = replace_na(Category, "NO USE")) %>%
  drop_na(Species_accepted) %>%
  mutate(Species = str_replace_all(Species_accepted, " ", "_")) %>%
  count(Species, Category) %>% # contar ocurrencias
  pivot_wider(
    names_from = Category,
    values_from = n,
    values_fill = 0
  ) %>%
  mutate(across(-Species, ~ as.integer(. > 0))) %>% # binarizar
  select(-any_of("NO USE")) %>%
  column_to_rownames("Species")

# Sincronizamos la matriz con el árbol:
matrix_reordered_clean <- matrix_reordered_clean[
  trees_limpios[[1]]$tip.label, , drop = FALSE
]

# Limpiamos NA y trasponemos
matrix_reordered_clean <- na.omit(matrix_reordered_clean)
matrix_reordered_clean <- t(matrix_reordered_clean)

# Analisis MNTD + MPD
species_grain_result = NULL

for (i in 1:100) {
  
  phydist <- cophenetic(trees_limpios[[i]])
  
  ses_mpd_result <- ses.mpd(matrix_reordered_clean, # Calculamos el MPD por categoría de uso
                            phydist,
                            null.model = "taxa.labels",
                            runs = 999)
  ses_mpd_result <- rownames_to_column(ses_mpd_result)
  
  ses_mntd_result <- ses.mntd (matrix_reordered_clean, # Y calculamos el MNTD
                               phydist,
                               null.model = "taxa.labels",
                               runs = 999)
  ses_mntd_result <- rownames_to_column(ses_mntd_result)
  
  species_grain_result[[i]] <- cbind(
    ses_mpd_result %>% rename_with(~paste0(., "_mpd")),
    ses_mntd_result %>% rename_with(~paste0(., "_mntd"))
  )
}


species_grain_result_df = rbindlist(species_grain_result, idcol="ID")

write.csv(species_grain_result_df,
          "resultados/species_grain_result.csv",
          row.names = FALSE)



#######
library(dplyr)
library(ggplot2)

mpd <- data.frame(
  Category = c("Construction","Cultural","Fuel","Food",
               "Medicinal and veterinary","Utensils and tools"),
  mean = c(-4.70,-1.08,-7.58,-9.74,-0.14,-2.15),
  sd = c(0.119,0.044,0.203,0.221,0.033,0.060),
  signif = c(100,0,100,100,0,100),
  metric = "MPD"
)

mntd <- data.frame(
  Category = c("Construction","Cultural","Fuel","Food",
               "Medicinal and veterinary","Utensils and tools"),
  mean = c(-2.37,-1.68,-3.62,-2.21,-1.40,-1.98),
  sd = c(0.259,0.136,0.217,0.197,0.189,0.179),
  signif = c(100,54,100,100,11,97),
  metric = "MNTD"
)

df <- bind_rows(mpd, mntd)

df <- df %>%
  mutate(stars = case_when(
    signif == 100 ~ "100",
    signif == 54 ~ "54",
    signif == 11 ~ "11",
    signif == 97 ~ "97",
    signif == 0 ~ "0"),
  mean_plot = mean,
  star_pos = mean_plot - 0.45   # todos a la izquierda (porque son negativos)
  )



df$metric <- factor(df$metric, levels = c("MPD", "MNTD"))

ggplot(df, aes(y = Category, x = mean_plot, fill = metric)) +
  
  geom_col(position = position_dodge(width = 0.7), width = 0.5) +
  
  geom_errorbarh(aes(
    xmin = mean_plot - sd,
    xmax = mean_plot + sd
  ),
  position = position_dodge(width = 0.7),
  height = 0.15) +
  
  geom_vline(xintercept = 0, color = "black") +
  
  geom_vline(xintercept = (-1.96),
             linetype = "dashed", color = "grey50")+
  
    geom_text(aes(x = star_pos, label = stars),
            position = position_dodge(width = 0.7),
            size = 2.5) +
  scale_x_continuous(
    breaks = seq(floor(min(df$mean_plot)) - 1, 0, by = 1)
  )+
  
  scale_fill_manual(
    name = NULL,
    values = c("MPD" = "#5ab4ac", "MNTD" = "#fc8d59")
  ) +
  
  labs(x = "SES", y = "") +
  
  theme_minimal() +
  
  theme(
    legend.position = "bottom"
  )

ggsave("resultados/figura_SES.png", width = 8, height = 6, dpi = 300)

#######

######
# Media, la desviación estandar y el porcentaje de significancia:
summary_MNTD_MPD_genus <- species_grain_result_df %>%
  group_by(rowname_mpd) %>%  # agrupamos por categoría
  summarize(
    n_trees = n(),  # debería ser 100 por categoría
    
    # MPD
    mean_mpd_obs = mean(mpd.obs), # promedio
    sd_mpd_obs   = sd(mpd.obs), # desviación estandar del MPD
    mean_mpd_z   = mean(mpd.obs.z), # promedio del z-score
    sd_mpd_z     = sd(mpd.obs.z),
    percent_mpd_signif = mean(mpd.obs.p < 0.05) * 100, # porcentaje de árboles donde MPD fue significativo
    
    mean_mntd_obs = mean(mntd.obs), # promedio del MNTD
    sd_mntd_obs   = sd(mntd.obs),
    mean_mntd_z   = mean(mntd.obs.z),
    sd_mntd_z     = sd(mntd.obs.z),
    percent_mntd_signif = mean(mntd.obs.p < 0.05) * 100
  ) %>%
  ungroup() # para tratar cada categoría por separado para poder hacer los cálculos internamente


write.csv(summary_MNTD_MPD_genus,
          "resultados/summary_MNTD_MPD_genus.csv",
          row.names = FALSE)


save.image("species_grain_result.RData")
#####

# - PLOT USE VERSATILITY

table_uses_spp <- ejemplo_etno_actualizado  %>%
  mutate(Species_accepted = str_replace_all(Species_accepted, " ", "_")) %>%
  dplyr::select(Species_accepted,Use, Family)  %>%
  group_by(Species_accepted, Family) %>%
  dplyr::summarize(Use_number = n_distinct(Use)) %>% 
  na.omit()


tree <- trees_limpios[[100]]

for (i in 1:6) {
  categoria <- rownames(matrix_reordered_clean)[i]
  
  df_cat <- data.frame(
    Species = colnames(matrix_reordered_clean),
    used = as.numeric(matrix_reordered_clean[categoria, ])
  ) %>%
    mutate(
      use_status = ifelse(used == 1, categoria, "Not used")
    ) %>%
    left_join(
      table_uses_spp %>%
        rename(Species = Species_accepted) %>%
        select(Species, Family),
      by = "Species"
    ) %>%
    filter(Species %in% tree$tip.label)
  
  tree_cat <- keep.tip(tree, df_cat$Species)
  
  df_cat <- df_cat %>%
    filter(Species %in% tree_cat$tip.label) %>%
    arrange(match(Species, tree_cat$tip.label))
  
  cat_mat <- df_cat %>%
    select(Species, used) %>%
    column_to_rownames("Species") %>%
    as.matrix()
  
  family_nodes <- df_cat %>%
    filter(!is.na(Family)) %>%
    group_by(Family) %>%
    summarise(
      tips = list(Species),
      n_tips = n(),
      .groups = "drop"
    ) %>%
    filter(n_tips >= 10) %>%
    rowwise() %>%
    mutate(node = MRCA(tree_cat, tips)) %>%
    ungroup()
  
  p <- ggtree(tree_cat, layout = "fan", size = 0.1) %<+% df_cat
  
  for (j in seq_len(nrow(family_nodes))) {
    p <- p + geom_cladelab(
      node = family_nodes$node[j],
      label = family_nodes$Family[j],
      align = TRUE,
      horizontal = T,
     angle = 0,
      offset = 20,
      barsize = 2,
      fontsize = 20
    )
  }
  
  p_final <- p +
    geom_tippoint(
      data = function(x) dplyr::filter(x, isTip, used == 1),
      color = "salmon",
      size = 6
    ) +
    geom_tiplab2(
      data = function(x) dplyr::filter(x, isTip, used == 1),
      aes(label = label),
      offset = 3,
      size = 2.5
    ) +
    ggtitle(categoria) +
    theme_tree2()
  
  ggsave(
    filename = paste0("PRUEBA2_julia_", categoria, ".png"),
    plot = p_final,
    width = 28,
    height = 28
  )
  
}

#ggsave(paste0("tree_species", categoria, ".pdf"))




##############################
### VERSATILIDAD DE USOS ####

table_uses_spp <- ejemplo_etno_actualizado  %>%
  mutate(Species_accepted = str_replace_all(Species_accepted, " ", "_")) %>%
  dplyr::select(Species_accepted,Use, Family)  %>%
  group_by(Species_accepted, Family) %>%
  dplyr::summarize(Use_number = n_distinct(Use)) %>% 
  na.omit()

# Comprobamos
spp_tree <- trees_limpios[[i]]$tip.label

spp_bbdd <- table_uses_spp$Species_accepted

setdiff(spp_tree, spp_bbdd)
setdiff(spp_bbdd, spp_tree)

especies_a_eliminar <- setdiff(spp_bbdd, spp_tree)

table_uses_spp_limpia <- table_uses_spp %>%
  filter(!Species_accepted %in% especies_a_eliminar)
spp_bbdd <- table_uses_spp_limpia$Species_accepted

# Vector con las especies y los usos
uses_spp<-setNames(table_uses_spp_limpia$Use_number,table_uses_spp_limpia$Species_accepted)

# Análisis lambda
lambda_uses_spp <- data.frame()
for(i in seq_along(trees_limpios)){   
  
  tree <- trees_limpios[[100]]
  
  vec <- uses_spp[tree$tip.label]
  
  res <- phylosig(tree, vec,
                  method = "lambda",
                  test = TRUE)
  
  lambda_uses_spp <- rbind(lambda_uses_spp, data.frame(
    tree = i,
    lambda = res$lambda,
    P_value = res$P
  ))
}

# Media de ambda, sd y porcentaje de significancia:
lambda_summary_spp <- lambda_uses_spp %>%
  summarise(
    mean_lambda = mean(lambda, na.rm = TRUE),
    sd_lambda = sd(lambda, na.rm = TRUE),
    percent_signif = mean(P_value < 0.05) * 100,
    n = n()
  )



tree <- trees_limpios[[100]]


# Get node for each family

df_vers <- table_uses_spp_limpia %>%
  mutate(
    Species = Species_accepted,
    versatility = Use_number,
    Family=Family
  ) %>%
  group_by(Species) %>%
  filter(Species %in% tree$tip.label) %>% select(Species, versatility, Family) 

tree_vers <- keep.tip(tree, df_vers$Species)

df_vers <- df_vers %>%
  filter(Species %in% tree_vers$tip.label)


family_nodes <- df_vers %>%
  filter(Species %in% tree_vers$tip.label) %>%
  group_by(Family) %>%
  summarise(
    tips = list(Species),
    n_tips = n(),
    .groups = "drop"
  ) %>%
  filter(n_tips >= 10) %>%   
  rowwise() %>%
  mutate(node = MRCA(tree_vers, tips)) %>%
  ungroup()

p <- ggtree(tree_vers, layout = "circular", size = 0.1) %<+% df_vers +
  geom_tiplab(
    aes(label = ifelse(versatility > 8, label, NA)),
    size = 0.6,
    offset = 25
  )

p


p <- ggtree(tree_vers, layout = "circular", size = 0.1) %<+% df_vers

for(i in seq_len(nrow(family_nodes))) {
  p <- p +
    geom_cladelab(
      node = family_nodes$node[i],
      label = family_nodes$Family[i],
      align = TRUE,
      angle = 0,
      offset = 15,
      barsize = 0.4,
      fontsize = 4
    )
}

p +
  geom_tippoint(
    aes(size = versatility),
    color = "salmon",
    alpha = 0.7
  ) +
  scale_size_continuous(
    name = "Number of uses",
    range = c(0.2, 3)
  ) +
  geom_tiplab(
    aes(label = ifelse(versatility > 6, label, NA)),
    offset = 3,
    size = 1
  ) +
  theme_tree2()



ggsave("versatility_PRUEBA.png",
       width = 30,
       height = 30)

ggsave("versatility_PRUEBA.svg",
       width = 30,
       height = 28)

??phylomaker

