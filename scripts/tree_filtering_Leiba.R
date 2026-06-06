library(randtip)
library(readxl)
library(dplyr)
library(ape)

# i. Comprobamos coincidencias entre la lista de nombres del árbol y la de nuestros datos:
species_backbone <- read_excel("data/backbone/Tree_spp_POWO_2.xlsx")

Species_list_POWO <- read_excel("data/Species_list_POWO.xlsx", sheet=1)

my_species_and_morphos <- Species_list_POWO %>%  dplyr::select(Species_accepted)

my_species_duplicates <- my_species_and_morphos %>% filter(lengths(strsplit(trimws(Species_accepted), "\\s+")) > 1) # Eliminamos las morfoespecies

my_species <- unique(my_species_duplicates) # 1792 especies (excluyendo morfos)

# Creamos una tabla de Verificación:
my_species_checked <- my_species %>%
  mutate(
    match_input_name = Species_accepted %in% species_backbone$input_name,
    match_accepted_name = Species_accepted %in% species_backbone$accepted_name
  )
# match_input_name -> TRUE si mi especie coincide exactamente con el nombre de la etiqueta del árbol.
# match_accepted_name -> TRUE si mi especie coincide con el nombre aceptado en POWO.

species_checked <- my_species_checked %>%
  filter(match_accepted_name == TRUE & match_input_name == TRUE) # Species sin problemas

species_powo_not_tree <- my_species_checked %>%
  filter(match_accepted_name == TRUE & match_input_name == FALSE) # Para ver que especies coinciden con POWO pero no con el árbol (94 PUTs)

mismatch_table <- my_species_checked %>%
  filter(!match_input_name & !match_accepted_name) # Para ver únicamente las que no coinciden


# ii. Asignamos los nombres de nuestras especies para Randtip:

# Si coincide con ambos (POWO y árbol) -> usamos el nombre original.
# Si coincide solo con POWO, y no con árbol -> usamos el nombre que tiene el árbol (input_name). Para que randtip no crea que es un put
# Si no coincide con ninguno -> usamos el nombre original (estos serán los PUTs).

my_species_final <- my_species_checked %>%
  mutate(
    species_input = case_when(
      match_input_name & match_accepted_name ~ Species_accepted,          # "cuando coinciden ambos: usa Species_accepted"
      !match_input_name & match_accepted_name ~ species_backbone$input_name[match(Species_accepted, species_backbone$accepted_name)], # "Si coincide solo con POWO: busca el input_name de species_backbone". match() busca en que lugar de la columna accepted_name está nuestra especie, devuelve el número de la fila y saca el input_name según esa posición
      TRUE ~ Species_accepted                                               # "en todos los demás casos (TRUE; no coincide con ninguno), usa Species_accepted"
    )
  )

# Ya tenemos nuestras especies listas para trabajar con Randtip:

# 1º Cargamos los datos para Randtip:
spp.list <- my_species_final$species_input

length(spp.list) #1792

backbone <- load("C:/Users/Leiba/OneDrive/Escritorio/TFM/Análisis/data/backbone/Info_Tree_Leiba.RData")

Tree_fixed # 123172 tips (species) - objeto phylo - ÁRBOL ULTRAMÉTRICO

my.info_Tree # Contiene la información taxonómica de cada una de las especies

# 2º Construimos nuestro data frame info:
my.info.ranks <- build_info(spp.list, tree = Tree_fixed,
                              find.ranks = TRUE, # taxonomic information will be retrieved from the specified taxonomic repository (NCBI) to identify supra-generic MDCCs for the PUTs
                              mode = "backbone", # the info data frame will also include all the tips in the backbone tree. Este modo coge toda la info del árbol y no solo la de nuestra lista de especies
                            prior.info = my.info_Tree, # aportamos la información taxonómica de las especies del backbone
                            interactive = FALSE)
# The following genera were detected as ambiguous or missing. Please, consider checking them manually: Hymenopus
# En POWO Hymenopus aparece como un género aceptado, por lo que añadimos la información taxonómica manualmente:
# my.info.ranks[my.info.ranks$genus == "Hymenopus",
#               c("family","order","class")] <-
#   list("Chrysobalanaceae", "Malpighiales", "Equisetopsida")
# 
# write.csv(my.info.ranks, "data/backbone/my.info.ranks.csv")

my.info.ranks <- read.csv("data/backbone/my.info.ranks.csv")

# 3º Chequeamos las filas de nuestro data frame info
my.check <- check_info(my.info.ranks, Tree_fixed, parallelize = T, ncores = 2) # There might be misspelling errors in the species list or the phylogenetic tips. Please, check the TYPO column in the outputted data frame.
write.csv(my.check, "data/backbone/my.check.csv")
# Comprobamos los posibles errores ortográficos:
correcciones <- subset(my.check, Typo == TRUE, select = c(taxon, Typo, Typo.names))  # nos muestra las sugerencias de correción
write.csv(correcciones, "data/backbone/correciones.csv")

# Correcciones pertinentes:
my.info.ranks$taxon <- gsub("Guatteria_glauca", "Guatteria_punctata",my.info.ranks$taxon) # Sinonimo aceptado
my.info.ranks$taxon <- gsub("Psychotria_bangii", "Palicourea_attenuata",my.info.ranks$taxon)
my.info.ranks$taxon <- gsub("Dalbergia_foliosa", "Dalbergia_atropurpurea",my.info.ranks$taxon)
my.info.ranks$taxon <- gsub("Licania_guianensis", "Moquilea_guianensis",my.info.ranks$taxon)


# Vamos a ver un poco como son nuestros datos:
puts <- my.check %>% 
  dplyr::filter(PUT.status == "PUT") %>% # 714 PUTs
  dplyr::select(taxon)

duplicated_puts <- puts$taxon[duplicated(puts$taxon)]
unique(duplicated_puts) # No hay taxones duplicados

singleton <- my.check %>% 
  dplyr::filter(genus_phyletic.status == "Singleton") %>% 
  dplyr::select(genus) # 79 singleton

duplicated_singletons <- singleton$genus[duplicated(singleton$genus)]
unique(duplicated_singletons) # [1] "Morisonia"    "Dendrobangia" "Sarcaulus"    "Alibertia"    "Kutchubaea"   "Petrea" 

paraphyletic <- my.check %>% 
  dplyr::filter(genus_phyletic.status == "Paraphyletic") %>% 
  dplyr::select(genus) # 2 géneros parafilleticos


missing <- my.check %>% dplyr::filter(genus_phyletic.status == "Missing") %>% 
  dplyr::distinct(genus)


# 4º Customizamos los parámetros de la simulación

# Andira. En my.check vemos que Andira es un género PARAFILÉTICO:
# PUT: Andira_vermifuga
andira.clade <- get_clade(my.info.ranks, Tree_fixed, group = "Andira")
plot_andira <- plot_clade(andira.clade)


# Bauhinia: género PARAFILÉTICO
# PUTs: Bauhinia_brachycalyx, Bauhinia_arborea y Bauhinia_tarapotensis
bauhinia.clade <- get_clade(my.info.ranks, Tree_fixed, group = "Bauhinia")
plot_clade(bauhinia.clade)



# 5º Creamos el obeto de entrada rand_tip
my.input <- info2input(my.info.ranks, Tree_fixed)

write.csv(my.input , "data/backbone/my.input.csv")

# 6º Insertamos los PUTs y creamos un árbol solo con las especies de nuestra lista
new.tree <- rand_tip(my.input, Tree_fixed,
                     prune = TRUE, # Le pedimos que el árbol de salida solo inlcuya las especies de nuestra lista
                     verbose = FALSE)

# Tardó unas 2h

write.tree(new.tree, file="data/backbone/arbol.prueba.nwk")

save.image("script.arbol.RData")
