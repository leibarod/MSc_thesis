library(MuMIn)       # dredge
library(tidyverse)   # dplyr + ggplot2
library(readxl)      # read_excel()
library(MASS)        # glm.nb()
library(broom)       # augment()
library(ggrepel)     # geom_text_repel()
library(svglite)     # exportación SVG
library(aods3)       # gof()
library(DHARMa)      # simulateResiduals
library(car)         # Anova
library(SciViews)    # SciViews
library(visreg)
library(ggplot2)

setwd("C:/Users/Leiba/OneDrive/Escritorio/TFM/Análisis")
 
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
            by = c("Species" = "Original_species"))%>% 
  filter(str_count(Species_accepted, " ") >= 1) # Eliminamos géneros de morfoespecies

# Preparamos los datos
tabla_morphospp <- ejemplo_etno_actualizado  %>% dplyr::select(Family, Species_accepted_morphospecies, Use)  %>%   # Con "dplyr::select" le pedimos a R que ejecute la función select() del paquete dplyr, para que así no se confunda con otras funciones que se llaman igual en otros paquetes (que es lo que pasa con el paquete MASS)    
  group_by(Family) %>%
  dplyr::summarize(Species_number = n_distinct(Species_accepted_morphospecies), 
                   Use_number = n_distinct(Use))

tabla_limpia_morphospp <- na.omit(tabla_morphospp)

str(tabla_limpia_morphospp) # 108 familias

tabla_family_item <- ejemplo_etno_actualizado  %>% 
  dplyr::select(Family,Cod_item) %>%
  group_by(Family) %>%
  dplyr::summarize(Item_number = n_distinct(Cod_item)) # creo una nueva columna llamada nº de individuos (Item number)

tabla_family_item_na_omit<-na.omit(tabla_family_item)

tabla_item_sp <-merge(tabla_family_item_na_omit,tabla_limpia_morphospp, by="Family") # Agrego esta nueva columna a la tabla que habíamos hecho anteriormente, tabla_limpia_morphospecies (Familia/Nº sp/Nº usos) y las agrupo por familia

str(tabla_item_sp)

# ANÁLISIS DE LA COLINEALIDAD (se da cuando las variables explicativas están muy relacionadas linealmente y , por tanto, están relacionadas entre sí)
# Los predictores deben ser independientes
png("resultados/modelos_GLM/colinealidad.png")
pairs(tabla_item_sp[,c("Use_number", "Species_number", "Item_number")],
      upper.panel = panel_cor,
      lower.panel = panel.reg)
dev.off()

# Ajustamos el modelo (GLM distribucion de errores Poisson):
m.spp.item <- glm(Use_number ~ Species_number + Item_number, tabla_item_sp, family = poisson)

# Comprobamos los supuestos:
vif(m.spp.item) # No hay colinealidad

R.m.spp.item <- simulateResiduals(m.spp.item, n= 1000)
png("resultados/modelos_GLM/Residuos.poisson.png")
plot(R.m.spp.item) # Los residuos del modelo no se ajustan bien a los datos
dev.off()

# Ajustamos a una Binomial negativa para corregir la sobredispersión:
m.nb.spp.item <- glm.nb(Use_number ~ Species_number + Item_number, tabla_item_sp)



# Comprobamos los supuestos:
R.m.nb.spp.item <- simulateResiduals(m.nb.spp.item, n= 1000)
png("resultados/modelos_GLM/Residuos.nb.spp.item.png")
plot(R.m.nb.spp.item) # Los residuos se ajustan algo mejor, pero no del todo
dev.off()

gof.m.nb.spp.item <- extraer_gof(m.nb.spp.item) # Se corrige la sobredispersión
write.csv(gof.m.nb.spp.item, "resultados/modelos_GLM/supuestos/gof.m.nb.spp.item.csv", row.names = FALSE)


# Añadimos logaritmo:
m.nb.spp.item.log <- glm.nb(Use_number ~ log(Species_number) + log(Item_number), tabla_item_sp)

# Comprobamos los supuestos:
R.m.nb.spp.item.log <- simulateResiduals(m.nb.spp.item.log, n= 1000)
png("resultados/modelos_GLM/Residuos.nb.spp.item.log.png")
plot(R.m.nb.spp.item.log) # Los residuos se ajustan bien a los datos.
dev.off()

# Comparamos los modelos (AICc):
options(na.action = "na.fail")
mm1 <- dredge(m.nb.spp.item) # El modelo de regresión múltiple es el que mejor se ajusta. Nos fijamos en los modelos más competitivos (menor AIC).Para saber si podemos quedarnos con el primero, la diferencia entre este y el segundo (delta) ha de ser > 2 (7.49)
# (esta es otra manera de verlo sin necesidad de ajustar los otros modelos)

mm2 <- dredge(m.nb.spp.item.log)

Anova(m.nb.spp.item.log, type = "III")

summary(m.nb.spp.item.log)

# Devianza explicada por el modelo (D2)
D2.m.nb.spp.item.log <- 1 - (deviance(m.nb.spp.item.log)/m.nb.spp.item.log$null.deviance)
# 0.880828 -> El modelo explica un 89% de la variabilidad total

#### OTRA MANERA
model=m.nb.spp.item.log

plot(allEffects(model))

visreg(model, "Species_number", scale = "response", points = TRUE)
tabla_item_sp
tabla_item_sp$Species_number_log = log(tabla_item_sp$Species_number)
tabla_item_sp$Item_number_log = log(tabla_item_sp$Item_number)
table=tabla_item_sp
model = glm.nb(Use_number ~ Species_number_log + Item_number_log, data=tabla_item_sp)
summary(model)

anova_result <- Anova(model, type = "III")

anova_table <- tidy(anova_result)

write.csv(anova_table, "resultados/anova_table.csv", row.names = F)

visreg(model, "Item_number_log",
       scale = "response",
       points = list(col = "black"),
       partial = FALSE, rug=T)

#############################
####### PREDICCIONES ########

# Create prediction data - ABUNDANCE
new_species <- data.frame(
  Item_number_log = seq(min(tabla_item_sp$Item_number_log),
                        max(tabla_item_sp$Item_number_log),
                        length.out = 100),
  Species_number_log = mean(tabla_item_sp$Species_number_log)
)

# Predictions + CI
pred_species <- predict(model, new_species, type = "link", se.fit = TRUE)

new_species$fit <- exp(pred_species$fit)
new_species$lwr <- exp(pred_species$fit - 1.96 * pred_species$se.fit)
new_species$upr <- exp(pred_species$fit + 1.96 * pred_species$se.fit)

# Plot
ggplot() +
  geom_point(data = tabla_item_sp,
             aes(x = Item_number_log, y = Use_number),
             alpha = 0.5) +
  geom_line(data = new_species,
            aes(x = Item_number_log, y = fit),
            size = 1) +
  geom_ribbon(data = new_species,
              aes(x = Item_number_log, ymin = lwr, ymax = upr),
              alpha = 0.2) +
  labs(x = "Abundance (log)", y = "Use versatility") +
  theme_minimal()



# Create prediction data - SPECIES RICHNESS
new_species_it <- data.frame(
  Species_number_log = seq(min(tabla_item_sp$Species_number_log),
                           max(tabla_item_sp$Species_number_log),
                           length.out = 100),
  Item_number_log = mean(tabla_item_sp$Item_number_log)
)

# Predictions + CI
pred_species_it <- predict(model, new_species_it, type = "link", se.fit = TRUE)

new_species_it$fit <- exp(pred_species_it$fit)
new_species_it$lwr <- exp(pred_species_it$fit - 1.96 * pred_species_it$se.fit)
new_species_it$upr <- exp(pred_species_it$fit + 1.96 * pred_species_it$se.fit)

# Plot
ggplot() +
  geom_point(data = tabla_item_sp,
             aes(x = Species_number_log, y = Use_number),
             alpha = 0.5) +
  geom_line(data = new_species_it,
            aes(x = Species_number_log, y = fit),
            size = 1) +
  geom_ribbon(data = new_species_it,
              aes(x = Species_number_log, ymin = lwr, ymax = upr),
              alpha = 0.2) +
  labs(x = "Species richness (log)", y = "Use Versatility") +
  theme_minimal()

##### SPECIES RICHNESS ####
# 1. Calcular cuartil 0.75
q75 <- quantile(tabla_item_sp$Species_number_log, 0.75, na.rm = TRUE)

# 2. Seleccionar especies del cuartil alto
destacados <- subset(
  tabla_item_sp,
  Species_number_log >= q75
)

# 3. Graficar
p_s=ggplot() +
  geom_point(data = tabla_item_sp,
             aes(x = Species_number_log, y = Use_number, size=Species_number_log),
             alpha = 0.5) +
  
  # Línea del modelo
  geom_line(data = new_species_it,
            aes(x = Species_number_log, y = fit),
            size = 1) +
  
  # Banda de confianza
  geom_ribbon(data = new_species_it,
              aes(x = Species_number_log, ymin = lwr, ymax = upr),
              alpha = 0.2) +
  
  # Puntos del cuartil 0.75
  geom_point(data = destacados,
             aes(x = Species_number_log, y = Use_number),
             color = "#ACA0DC", size = 3) +
  
  # Etiquetas de las especies destacadas
  geom_text_repel(data = destacados,
                  aes(x = Species_number_log, y = Use_number, 
                      label = destacados$Family),
                  color = "#ACA0DC", size = 3) +
  
  labs(x = "Species richness (log)", y = " Use versatility") +
  theme_minimal()+
  theme(legend.position = "none")

p_s

#### ABUNDANCE ######
#summary# 1. Calcular cuartil 0.75
q75 <- quantile(tabla_item_sp$Item_number_log, 0.75, na.rm = TRUE)

# 2. Seleccionar especies del cuartil alto
destacados <- subset(
  tabla_item_sp,
  Item_number_log >= q75
)

# 3. Graficar
p_a=ggplot() +
  geom_point(data = tabla_item_sp,
             aes(x = Item_number_log, y = Use_number, size=Item_number_log),
             alpha = 0.5) +
  
  # Línea del modelo
  geom_line(data = new_species,
            aes(x = Item_number_log, y = fit),
            size = 1) +
  
  # Banda de confianza
  geom_ribbon(data = new_species,
              aes(x = Item_number_log, ymin = lwr, ymax = upr),
              alpha = 0.2) +
  
  # Puntos del cuartil 0.75
  geom_point(data = destacados,
             aes(x = Item_number_log, y = Use_number),
             color = "#41B6C4", size = 3) +
  
  # Etiquetas de las especies destacadas
  geom_text_repel(data = destacados,
                  aes(x = Item_number_log, y = Use_number, 
                      label = destacados$Family),
                  color = "#41B6C4", size = 3) +
  
  labs(x = "Abundance (log)", y = "Use versatility") + theme_minimal()+
  theme(legend.position = "none")

p_a

# Juntamos los graficos y guardamos
p_s+p_a

ggsave(filename = "resultados/modelo_aditivo.png", plot = p_s+p_a, width = 12, height = 8, dpi = 200)
ggsave(filename = "resultados/modelo_aditivo.svg", plot = p_s+p_a, width = 8, height = 6, dpi = 300)


