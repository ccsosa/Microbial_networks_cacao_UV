# ==============================================================================
# 1. PAQUETES Y CONFIGURACION GENERAL
# ==============================================================================
suppressPackageStartupMessages({
  library(igraph)
  library(phyloseq)
  library(data.table)
  library(readxl)
  library(microbiome)
  library(ggdendro)
  library(ggplot2)
  library(tidyr)
  library(dplyr)
  library(ggpubr)
  library(UpSetR)
  library(bipartite)
  library(matrixStats)
  library(visNetwork)
  library(tidytext)
  library(stringr)
  library(dplyr)
})

options(scipen = 999)

# Directorio base y carpeta de resultados
dir <- "D:/PROGRAMAS/Dropbox/IRINA"
results_dir <- file.path(dir, "RESULTS/STEP_1")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)



# ==============================================================================
# 2. CARGA DE DATOS Y CONSTRUCCION DEL OBJETO PHYLOSEQ
# ==============================================================================

f_input  <- paste0(dir,"/","INPUT_DATA/Cacao_funciones.txt")
data_func <- data.table::fread(f_input) |> as_tibble()
colnames(data_func) <- c("V1",
                         "CV_TO",
                         "CVm_T0",
                         "CV_T54",
                         "CsV_T54",
                         "CVm_T54",
                         "CsVm_T54"
)

data_func <- data_func[, c("V1",
       "CVm_T0",   # CAmT0_report
       "CV_TO",    # CAT0_report
       "CVm_T54",  # CAmT54_report
       "CsVm_T54", # CAnmT54_report
       "CsV_T54",  # CAnT54_report
       "CV_T54"    # CAT54_report
   )]

data_func_clean <- data_func %>%
  mutate(
    V1 = V1 %>%
      str_remove("^MULTISPECIES:\\s*") %>%   # Quita "MULTISPECIES:" al inicio
      str_remove(",\\s*partial\\s*$") %>%     # Quita ", partial" al final
      str_remove("\\s*\\[[^\\]]+\\]$") %>%   # Opcional: quita [Nombre de especie] al final
      str_squish()                            # Elimina espacios sobrantes
  ) %>%
  group_by(V1) %>%
  summarise(across(where(is.numeric), ~ sum(.x, na.rm = TRUE)), .groups = "drop")

data_func_clean_pres <- data_func_clean %>%
  mutate(across(where(is.numeric), ~ as.integer(.x > 0)))


# Lista de enzymes presentes por muestra
cols_muestras <- colnames(data_func_clean_pres)[2:7] # o 2:ncol(data_func_clean_pres)

write.csv(data_func_clean_pres,paste0(results_dir,"/PRES_AUS_ENZ.csv"),row.names = F)


# Convertir V1 a nombres de fila y dejar solo columnas numéricas como matriz
mat_func <- data_func_clean %>%
  tibble::column_to_rownames("V1") %>%
  as.matrix()

# Transformación composicional (proporciones entre 0 y 1 por columna/muestra)
mat_func_comp <- microbiome::transform(mat_func, transform = "compositional")

# Si lo quieres de vuelta como tibble/data.frame con la columna V1:
data_func_clean_comp <- mat_func_comp %>%
  as.data.frame() %>%
  tibble::rownames_to_column("V1") %>%
  as_tibble()

# Verificar que cada muestra (columna) sume 1
colSums(mat_func_comp)
write.csv(data_func_clean_comp,paste0(results_dir,"/COMP_ENZ.csv"),row.names = T)
umbral <-quantile(rowMeans(mat_func_comp),c(0.25))
# umbral <- 0.1
mat_func_comp_filtered <- mat_func_comp[which(rowMeans(mat_func_comp) >umbral),]
write.csv(mat_func_comp_filtered,paste0(results_dir,"/COMP_ENZ_FILTERED.csv"),row.names = T)

################################################################################################
#CARGAR INFO DE OTU
################################################################################################
# Leer tabla de abundancias y anotaciones taxonomicas desde Excel
input_file <- file.path(
  dir,
  "INPUT_DATA",
  "Tabla S1. Anotaciones taxonómicas de bacterias y hongos.xlsx"
)
OTU <- as.data.frame(readxl::read_excel(input_file))

# Asignar ID de taxon como nombre de fila
rownames(OTU) <- OTU$ID
OTU$ID <- NULL

# Renombrar columnas de muestras (columnas 8 a 13)
sample_ids <- c(
  "CVm_T0",   # CAmT0_report
  "CV_TO",    # CAT0_report
  "CVm_T54",  # CAmT54_report
  "CsVm_T54", # CAnmT54_report
  "CsV_T54",  # CAnT54_report
  "CV_T54"    # CAT54_report
)
colnames(OTU)[8:13] <- sample_ids

# Construir tabla de metadatos respetando el orden definido en sample_ids
s_Data <- data.frame(
  ID = factor(sample_ids, levels = sample_ids),
  Treatment = c(
    "Cáscara con volteo y mucilago",
    "Cáscara sin mucilago",
    "Cáscara con volteo y mucilago 54 días después de FES",
    "Cáscara sin volteo con mucilago 54 días después de FES",
    "Cáscara sin volteo sin mucilago 54 días después de FES",
    "Cáscara con volteo sin mucilago 54 días después de FES"
  ),
  row.names = sample_ids
)

s_Data$Treatment <- factor(
  s_Data$Treatment,
  levels = unique(s_Data$Treatment)
)

write.csv(s_Data,paste0(dir,"/INPUT_DATA/Sample_Data.csv"),na = "",row.names = T)
# Separar matriz taxonomica y matriz de abundancias (OTUs)
Tax_tab <- as.matrix(
  OTU[, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")]
)
OTU_tab <- OTU[, sample_ids, drop = FALSE]




####################################################################
#VENN ENZIMAS
list_venn_enz <- lapply(cols_muestras, function(col) {
  data_func_clean_pres$V1[data_func_clean_pres[[col]] > 0]
})
names(list_venn_enz) <- cols_muestras
upset_enz <- upset(
  fromList(list_venn_enz),
  nsets = length(list_venn_enz),
  keep.order = TRUE,
  order.by = "freq",
  sets.bar.color = "gray90",
  matrix.color = "#2b5c8f",
  text.scale = 1.2
)

png(
  filename = file.path(results_dir, "upset_intersecciones_enz_muestras.png"),
  width = 3500,
  height = 1800,
  res = 300
)
print(upset_enz)
dev.off()

# Calcular OTUs exclusivos por muestra
venn_by_sample_enz <- lapply(as.character(s_Data$ID), function(sample_id) {
  unique(unlist(list_venn_enz[names(list_venn_enz) == sample_id]))
})
names(venn_by_sample_enz) <- as.character(s_Data$ID)

unicos_enz_muestra <- lapply(names(venn_by_sample_enz), function(sample_id) {
  otros <- unlist(venn_by_sample_enz[names(venn_by_sample_enz) != sample_id])
  setdiff(venn_by_sample_enz[[sample_id]], otros)
})
names(unicos_enz_muestra) <- names(venn_by_sample_enz)

sapply(unicos_enz_muestra, length)
  ##########################################################################33

# Crear objeto phyloseq y filtrar taxones con abundancia total > 500
em_physeq <- phyloseq(
  otu_table(OTU_tab, taxa_are_rows = TRUE),
  sample_data(s_Data),
  tax_table(Tax_tab)
)
em_physeq <- prune_taxa(taxa_sums(em_physeq) > 500, em_physeq)

# Explorar distribucion de abundancias totales
# hist(taxa_sums(em_physeq))
# quantile(taxa_sums(em_physeq))
################################################################################
ot_sample <- otu_table(em_physeq)
# ==============================================================================
# 3. DIVERSIDAD ALFA (NIVEL TAXON FILTRADO)
# ==============================================================================

# Calcular indices de diversidad alfa y conservar SampleID en la tabla exportada
alp <- microbiome::alpha(em_physeq, "all")
alp$SampleID <- rownames(alp)
write.csv(alp, file.path(dir, "alpha.csv"), row.names = FALSE)

# Grafico de riqueza y diversidad alfa por muestra
p_alpha <- plot_richness(
  em_physeq,
  x = "ID",
  measures = c("Observed", "Shannon", "Simpson"),
  color = "Treatment"
)
p_alpha$layers <- p_alpha$layers[-1]

p_alpha <- p_alpha +
  geom_bar(stat = "identity", fill = "grey40", color = NA) +
  geom_text(
    aes(label = ifelse(variable == "Observed", round(value, 0), round(value, 2))),
    vjust = -0.4,
    size = 3,
    color = "black"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 9,
      color = "black"
    ),
    axis.title.x = element_text(size = 10, face = "bold", margin = margin(t = 8))
  )

  ggsave(
  filename = file.path(results_dir, "Alpha.png"),
  plot = p_alpha,
  dpi = 1000,
  height = 10,
  width = 15,
  units = "in",
  scale = 0.7
)

# ==============================================================================
# 4. AGLOMERACION A NIVEL DE GENERO Y ABUNDANCIA RELATIVA
# ==============================================================================

# Aglomerar a nivel de Genus y eliminar taxones sin lecturas
em_physeq2 <- tax_glom(em_physeq, "Genus")
em_physeq2 <- prune_taxa(taxa_sums(em_physeq2) > 0, em_physeq2)
saveRDS(em_physeq2, file.path(results_dir, "tax_glom_genus.RDS"))

# Grafico de riqueza de generos observados por muestra
p_alpha_genus <- plot_richness(
  em_physeq2,
  x = "ID",
  measures = c("Observed"),
  color = "ID"
)
p_alpha_genus$layers <- p_alpha_genus$layers[-1]

p_alpha_genus <- p_alpha_genus +
  geom_bar(stat = "identity", fill = "grey40", color = NA) +
  geom_text(
    aes(label = ifelse(variable == "Observed", round(value, 0), round(value, 2))),
    vjust = -0.4,
    size = 3,
    color = "black"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "") +
  theme(
    legend.position = "none",
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 9,
      color = "black"
    ),
    axis.title.x = element_text(size = 10, face = "bold", margin = margin(t = 8))
  )

ggsave(
  filename = file.path(results_dir, "Alpha_genus.png"),
  plot = p_alpha_genus,
  dpi = 1000,
  height = 10,
  width = 15,
  units = "in",
  scale = 0.7
)

# ==============================================================================
# 5A. INTERSECCIONES UPSET Y GENEROS EXCLUSIVOS POR MUESTRA
# ==============================================================================

otu_genus_mat <- as(otu_table(em_physeq2), "matrix")
if (!taxa_are_rows(em_physeq2)) {
  otu_genus_mat <- t(otu_genus_mat)
}
otu_genus_mat <- otu_genus_mat[, as.character(s_Data$ID), drop = FALSE]

tax_genus_df <- as.data.frame(tax_table(em_physeq2))[, 1:6, drop = FALSE]
genus_col <- tax_genus_df[, 6]

keep_genus <- !is.na(genus_col) &
  genus_col != "" &
  !grepl("uncultured|unknown|ambiguous|incertae", genus_col, ignore.case = TRUE)

lineage_labels <- apply(tax_genus_df[keep_genus, c(2,6), drop = FALSE], 1, paste, collapse = ";")
keep_unique_genus <- !duplicated(lineage_labels)

ot_genus_clean <- as.data.frame(otu_genus_mat[keep_genus, , drop = FALSE][keep_unique_genus, , drop = FALSE])
ot_genus_clean[ot_genus_clean > 0] <- 1
rownames(ot_genus_clean) <- lineage_labels[keep_unique_genus]

list_venn_genus <- lapply(seq_len(ncol(ot_genus_clean)), function(i) {
  rownames(ot_genus_clean)[ot_genus_clean[, i] > 0]
})
names(list_venn_genus) <- colnames(ot_genus_clean)

upset_genus <- upset(
  fromList(list_venn_genus),
  nsets = length(list_venn_genus),
  keep.order = TRUE,
  order.by = "freq",
  sets.bar.color = "gray90",
  matrix.color = "#2b5c8f",
  text.scale = 1.2
)

png(
  filename = file.path(results_dir, "upset_intersecciones_muestras.png"),
  width = 2400,
  height = 1600,
  res = 300
)
print(upset_genus)
dev.off()

# Calcular generos exclusivos por muestra respetando el orden de s_Data$ID
venn_by_sample_genus <- lapply(as.character(s_Data$ID), function(sample_id) {
  unique(unlist(list_venn_genus[names(list_venn_genus) == sample_id]))
})
names(venn_by_sample_genus) <- as.character(s_Data$ID)

unicos_generos_muestra <- lapply(names(venn_by_sample_genus), function(sample_id) {
  otros <- unlist(venn_by_sample_genus[names(venn_by_sample_genus) != sample_id])
  setdiff(venn_by_sample_genus[[sample_id]], otros)
})
names(unicos_generos_muestra) <- names(venn_by_sample_genus)

sapply(unicos_generos_muestra, length)




# ==============================================================================
#save
## compositional
em_physeq2_comp <- microbiome::transform(em_physeq2, "compositional")
otu_genus_mat_comp <- as(otu_table(em_physeq2_comp), "matrix")
if (!taxa_are_rows(em_physeq2_comp)) {
  otu_genus_mat_comp <- t(otu_genus_mat_comp)
}
otu_genus_mat_comp <- otu_genus_mat_comp[, as.character(s_Data$ID), drop = FALSE]

tax_genus_df_comp <- as.data.frame(tax_table(em_physeq2_comp))[, 1:6, drop = FALSE]
genus_col <- tax_genus_df_comp[, 6]

keep_genus <- !is.na(genus_col) &
  genus_col != "" &
  !grepl("uncultured|unknown|ambiguous|incertae", genus_col, ignore.case = TRUE)

lineage_labels <- apply(tax_genus_df_comp[keep_genus, c(1, 6), drop = FALSE], 1, paste, collapse = ";")
keep_unique_genus <- !duplicated(lineage_labels)

ot_genus_clean_comp <- as.data.frame(
  otu_genus_mat_comp[keep_genus, , drop = FALSE][keep_unique_genus, , drop = FALSE]
)

# Renombrar etiquetas: "Bacteria;X" -> "B_X", "Fungi;X" -> "F_X" (y otros dominios con su inicial)
labels_filtradas <- lineage_labels[keep_unique_genus]
partes <- strsplit(labels_filtradas, ";", fixed = TRUE)

etiquetas_cortas <- vapply(partes, function(x) {
  reino <- trimws(x[1])
  genero <- trimws(x[length(x)])
  prefijo <- if (grepl("^bacteria$", reino, ignore.case = TRUE)) {
    "B_"
  } else if (grepl("^fungi$", reino, ignore.case = TRUE)) {
    "F_"
  } else {
    paste0(toupper(substr(reino, 1, 1)), "_")
  }
  paste0(prefijo, genero)
}, character(1))

# Evitar duplicados si al quitar el linaje intermedio colisionan dos nombres
rownames(ot_genus_clean_comp) <- make.unique(etiquetas_cortas, sep = "_")

# Pasar nombres de fila a columna V1 al inicio y guardar
ot_genus_clean_comp_2 <- ot_genus_clean_comp
ot_genus_clean_comp_2$V1 <- rownames(ot_genus_clean_comp_2)
ot_genus_clean_pres <- ot_genus_clean_comp_2
ot_genus_clean_comp_2 <- ot_genus_clean_comp_2[, c(ncol(ot_genus_clean_comp_2), seq_len(ncol(ot_genus_clean_comp_2) - 1))]
umbral <-quantile(rowMeans(ot_genus_clean_comp_2[,-1]),c(0.25))
# umbral <- 0.1
ot_genus_clean_comp_3 <- ot_genus_clean_comp_2[which(rowMeans(ot_genus_clean_comp_2[,-1]) >umbral),]
write.csv(
  ot_genus_clean_comp_2,
  file.path(results_dir, "COMP_GEN.csv"),
  row.names = T
)
write.csv(
  ot_genus_clean_comp_3,
  file.path(results_dir, "COMP_GEN_FILTERED.csv"),
  row.names = T
)

ot_genus_clean_pres <- ot_genus_clean_pres %>%
  mutate(across(where(is.numeric), ~ as.integer(.x > 0)))
ot_genus_clean_pres <- ot_genus_clean_pres[,c(7,1:6)]
write.csv(
  ot_genus_clean_pres,
  file.path(results_dir, "PRES_AUS_GEN.csv"),
  row.names = FALSE
)
# ==============================================================================
# 5B. INTERSECCIONES UPSET Y OTUS EXCLUSIVOS POR MUESTRA
# ==============================================================================

otu_mat <- as(otu_table(em_physeq), "matrix")
if (!taxa_are_rows(em_physeq)) {
  otu_mat <- t(otu_mat)
}
otu_mat <- otu_mat[, as.character(s_Data$ID), drop = FALSE]

tax_df <- as.data.frame(tax_table(em_physeq))

# Extraer Genus y Species si existen (columnas 6 y 7, o por nombre si aplica)
genus_raw <- if ("Genus" %in% colnames(tax_df)) tax_df$Genus else tax_df[, 6]
species_raw <- if ("Species" %in% colnames(tax_df)) tax_df$Species else tax_df[, 7]

species_clean <- ifelse(is.na(species_raw) | species_raw == "", "sp.", species_raw)
genus_clean   <- ifelse(is.na(genus_raw)   | genus_raw == "",   "Unclassified", genus_raw)

genus_species <- ifelse(
  startsWith(species_clean, paste0(genus_clean, " ")),
  species_clean,
  paste(genus_clean, species_clean)
)

# Etiqueta única por OTU: "Genero especie (OTU_ID)"
otu_ids <- rownames(otu_mat)
otu_labels <- paste0(genus_species, " [", otu_ids, "]")

# Filtrar OTUs sin abundancia total o con ID vacío
keep_otu <- !is.na(otu_ids) & otu_ids != "" & rowSums(otu_mat, na.rm = TRUE) > 0

otu_mat_filt <- otu_mat[keep_otu, , drop = FALSE]
rownames(otu_mat_filt) <- otu_labels[keep_otu]

# Matriz binaria de presencia/ausencia por OTU (sin agrupar por especie)
ot_otu_clean <- as.data.frame((otu_mat_filt > 0) * 1)

# Lista de OTUs presentes por muestra
list_venn_otu <- lapply(seq_len(ncol(ot_otu_clean)), function(i) {
  rownames(ot_otu_clean)[ot_otu_clean[, i] > 0]
})
names(list_venn_otu) <- colnames(ot_otu_clean)

upset_otu <- upset(
  fromList(list_venn_otu),
  nsets = length(list_venn_otu),
  keep.order = TRUE,
  order.by = "freq",
  sets.bar.color = "gray90",
  matrix.color = "#2b5c8f",
  text.scale = 1.2
)

png(
  filename = file.path(results_dir, "upset_intersecciones_otu_muestras.png"),
  width = 2400,
  height = 1600,
  res = 300
)
print(upset_otu)
dev.off()

# Calcular OTUs exclusivos por muestra
venn_by_sample_otu <- lapply(as.character(s_Data$ID), function(sample_id) {
  unique(unlist(list_venn_otu[names(list_venn_otu) == sample_id]))
})
names(venn_by_sample_otu) <- as.character(s_Data$ID)

unicos_otu_muestra <- lapply(names(venn_by_sample_otu), function(sample_id) {
  otros <- unlist(venn_by_sample_otu[names(venn_by_sample_otu) != sample_id])
  setdiff(venn_by_sample_otu[[sample_id]], otros)
})
names(unicos_otu_muestra) <- names(venn_by_sample_otu)

sapply(unicos_otu_muestra, length)

# ==============================================================================
# 5C. INTERSECCIONES UPSET Y ESPECIES EXCLUSIVAS POR MUESTRA
# ==============================================================================

library(phyloseq)

# Aglomerar directamente a nivel de especie con phyloseq::tax_glom
# NArm = TRUE excluye taxones sin asignación en Species (usa NArm = FALSE si quieres conservarlos)
ps_sp <- tax_glom(em_physeq, taxrank = "Species", NArm = TRUE)

otu_sp_mat <- as(otu_table(ps_sp), "matrix")
if (!taxa_are_rows(ps_sp)) {
  otu_sp_mat <- t(otu_sp_mat)
}
otu_sp_mat <- otu_sp_mat[, as.character(s_Data$ID), drop = FALSE]

tax_sp_df <- as.data.frame(tax_table(ps_sp))

genus_clean   <- trimws(as.character(tax_sp_df$Genus))
species_clean <- trimws(as.character(tax_sp_df$Species))

genus_clean[is.na(genus_clean) | genus_clean == ""]     <- "Unclassified"
species_clean[is.na(species_clean) | species_clean == ""] <- "sp."

# Evitar duplicar el género si Species ya incluye el binomio completo
species_labels <- ifelse(
  startsWith(species_clean, paste0(genus_clean, " ")),
  species_clean,
  paste(genus_clean, species_clean)
)

# Hacer etiquetas únicas por si acaso hay nombres repetidos tras limpiar
rownames(otu_sp_mat) <- make.unique(species_labels)

# Matriz binaria de presencia/ausencia por especie aglomerada
ot_sp_clean <- as.data.frame((otu_sp_mat > 0) * 1)

# Lista de especies presentes por muestra
list_venn_sp <- lapply(seq_len(ncol(ot_sp_clean)), function(i) {
  rownames(ot_sp_clean)[ot_sp_clean[, i] > 0]
})
names(list_venn_sp) <- colnames(ot_sp_clean)

upset_sp <- upset(
  fromList(list_venn_sp),
  nsets = length(list_venn_sp),
  keep.order = TRUE,
  order.by = "freq",
  sets.bar.color = "gray90",
  matrix.color = "#2b5c8f",
  text.scale = 1.2
)

png(
  filename = file.path(results_dir, "upset_intersecciones_especies_muestras.png"),
  width = 2400,
  height = 1600,
  res = 300
)
print(upset_sp)
dev.off()

# Calcular especies exclusivas por muestra
venn_by_sample_sp <- lapply(as.character(s_Data$ID), function(sample_id) {
  unique(unlist(list_venn_sp[names(list_venn_sp) == sample_id]))
})
names(venn_by_sample_sp) <- as.character(s_Data$ID)

unicos_sp_muestra <- lapply(names(venn_by_sample_sp), function(sample_id) {
  otros <- unlist(venn_by_sample_sp[names(venn_by_sample_sp) != sample_id])
  setdiff(venn_by_sample_sp[[sample_id]], otros)
})
names(unicos_sp_muestra) <- names(venn_by_sample_sp)

sapply(unicos_sp_muestra, length)

# ==============================================================================
# 6. DIVERSIDAD BETA (CLR + DISTANCIA EUCLIDIANA: PCOA Y DENDROGRAMA)
# ==============================================================================

em_physeq3 <- microbiome::transform(em_physeq2, "clr")
dist_jaccard <- phyloseq::distance(em_physeq3, method = "euclidean")

# 2. Ordenacion (PCoA / MDS)
ord_jaccard <- phyloseq::ordinate(em_physeq3, method = "PCoA", distance = dist_jaccard)

# 3. Grafico PCoA de diversidad beta
p  <- plot_ordination(em_physeq3, ord_jaccard, type = "samples", color = "ID", label = "ID") +
  geom_point(size = 4, alpha = 0.85) +
  scale_color_brewer(palette = "Dark2") +
  theme_bw() +
  labs(
    title = "",
    color = "ID"
  )


ggsave(paste0(results_dir,"/","PCoA_CLR_EUC.png"), p, dpi = 1000, height = 10, width = 15, units = "in", scale = 0.7)




################################################################################
#grafo 1


# # ==============================================================================
# # GRAFO DESDE LA PRIMERA COLUMNA DE ot_sp_clean (BASE DE MATRIZ DE ADYACENCIA)
# # ==============================================================================
# 
# library(igraph)
# 
# # Asegurar matriz numérica binaria (0/1) con taxones en filas
# mat_bin <- as.matrix(ot_sp_clean)
# storage.mode(mat_bin) <- "numeric"
# 
# # Tomar la primera columna como vector base (presencia = 1, ausencia = 0)
# col1 <- mat_bin[, 1]
# names(col1) <- rownames(mat_bin)
# 
# # Matriz de adyacencia base a partir de la primera columna:
# # 1 si ambos taxones están presentes (1) en la primera columna; 0 en otro caso
# adj_mat <- outer(col1, col1, FUN = "*")
# diag(adj_mat) <- 0
# rownames(adj_mat) <- rownames(mat_bin)
# colnames(adj_mat) <- rownames(mat_bin)
# 
# # Crear objeto grafo no dirigido a partir de la matriz de adyacencia
# g_col1 <- graph_from_adjacency_matrix(
#   adj_mat,
#   mode = "undirected",
#   diag = FALSE,
#   add.colnames = NULL
# )
# 
# # Etiquetar nodos con su presencia (1/0) en la primera columna
# V(g_col1)$presencia_col1 <- col1[V(g_col1)$name]
# 
# # Opcional: subgrafo solo con nodos conectados (presentes en la primera columna)
# g_col1_activos <- induced_subgraph(g_col1, vids = V(g_col1)[presencia_col1 > 0])
# 
# # Revisión rápida
# cat("Nodos totales:", vcount(g_col1), "| Aristas:", ecount(g_col1), "\n")
# cat("Nodos activos (en col 1):", vcount(g_col1_activos), "| Aristas:", ecount(g_col1_activos), "\n")
# 
# # Graficar subgrafo activo
# plot(
#   g_col1_activos,
#   vertex.label.cex = 0.7,
#   vertex.size = 12,
#   main = paste("Grafo base - Primera columna:", colnames(mat_bin)[1])
# )
# 
# write_graph(
#   g_col1,
#   file = paste0(dir, "/RESULTS/grafo_Pres_ausencia.graphml"),
#   format = "graphml"
# )
# 
# 


####


# ==============================================================================
# 6.A DIVERSIDAD BETA (CLR + DISTANCIA EUCLIDIANA: PCOA Y DENDROGRAMA) (OTU)
# ==============================================================================

# em_physeq3_OTU <- microbiome::transform(em_physeq, "clr")
# dist_jaccard <- phyloseq::distance(em_physeq, method = "euclidean")
# 
# # 2. Ordenacion (PCoA / MDS)
# ord_jaccard <- phyloseq::ordinate(em_physeq3_OTU, method = "PCoA", distance = dist_jaccard)
# 
# # 3. Grafico PCoA de diversidad beta
# p  <- plot_ordination(em_physeq3_OTU, ord_jaccard, type = "samples", color = "ID", label = "ID") +
#   geom_point(size = 4, alpha = 0.85) +
#   scale_color_brewer(palette = "Dark2") +
#   theme_bw() +
#   labs(
#     title = "",
#     color = "ID"
#   )
# 
# p
# ggsave(paste0(dir, "/RESULTS/", "PCoA_CLR_EUC_OTU.png"), p, dpi = 1000, height = 10, width = 15, units = "in", scale = 0.7)

# ==============================================================================
# 6. CAMBIOS COMPOSICIONALES (DELTA: T54 - T0) POR COMPARACION
# ==============================================================================

em_physeq2_comp <- microbiome::transform(em_physeq2, "compositional")
ot_table_genus <- as.data.frame(otu_table(em_physeq2_comp))
tt_table_genus <- as.data.frame(tax_table(em_physeq2_comp))[, 1:6, drop = FALSE]

comparisons <- list(
  CVm1 = c("CVm_T54", "CVm_T0"),
  CVm2 = c("CsVm_T54", "CVm_T0"),
  CV1  = c("CsV_T54", "CV_TO"),
  CV2  = c("CV_T54", "CV_TO")
)

# Calcular diferencia de abundancia relativa (T54 - T0)
x <- as.data.frame(
  sapply(comparisons, function(pair) {
    ot_table_genus[[pair[1]]] - ot_table_genus[[pair[2]]]
  }),
  row.names = rownames(ot_table_genus)
)

# Limpiar Kingdom y Genus, y asignar prefijo B_ o F_
kingdom_clean <- ifelse(
  is.na(tt_table_genus[[1]]) | tt_table_genus[[1]] == "",
  "Unclassified",
  tt_table_genus[[1]]
)
genus_clean <- ifelse(
  is.na(tt_table_genus[[6]]) | tt_table_genus[[6]] == "",
  "Unclassified",
  tt_table_genus[[6]]
)

prefijo <- dplyr::case_when(
  grepl("^Bacteria$", kingdom_clean, ignore.case = TRUE) ~ "B_",
  grepl("^Fungi$", kingdom_clean, ignore.case = TRUE)    ~ "F_",
  TRUE ~ paste0(substr(kingdom_clean, 1, 1), "_")
)

taxa_base <- paste0(prefijo, genus_clean)

df_delta <- cbind(
  data.frame(taxa_raw = taxa_base, stringsAsFactors = FALSE),
  x
)

# Convertir a formato largo y asignar etiqueta unica por fila
df_long <- df_delta %>%
  mutate(taxa = make.unique(taxa_raw)) %>%
  select(taxa, all_of(names(comparisons))) %>%
  pivot_longer(
    cols = all_of(names(comparisons)),
    names_to = "comparacion",
    values_to = "delta"
  ) %>%
  mutate(comparacion = factor(comparacion, levels = names(comparisons)))


df_long$comparacion_long_name <- NA
df_long$comparacion_long_name[which(df_long$comparacion=="CVm1")] <- "CVm_T54 - CVm_T0"
df_long$comparacion_long_name[which(df_long$comparacion=="CVm2")] <- "CsVm_T54 - CVm_T0"
df_long$comparacion_long_name[which(df_long$comparacion=="CV1")] <- "CsV_T54 - CV_TO"
df_long$comparacion_long_name[which(df_long$comparacion=="CV2")] <- "CV_T54 - CV_TO"


write.csv(df_long, file.path(results_dir, "delta.csv"), row.names = FALSE)

# Seleccionar los top 30 taxones con mayor magnitud absoluta de cambio
top_taxa <- df_long %>%
  group_by(taxa) %>%
  summarise(max_abs_delta = max(abs(delta), na.rm = TRUE), .groups = "drop") %>%
  slice_max(order_by = max_abs_delta, n = 30)

# Ordenar de mayor ganancia (arriba) a mayor perdida (abajo) dentro de cada comparacion
df_plot <- df_long %>%
  semi_join(top_taxa, by = "taxa") %>%
  mutate(
    direccion = ifelse(delta >= 0, "T54>T0", "T54<T0"),
    y_orden = tidytext::reorder_within(taxa, delta, comparacion_long_name)
  )

p <- ggplot(df_plot, aes(x = delta, y = y_orden, fill = direccion)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.7) +
  tidytext::scale_y_reordered() +
  facet_wrap(~ comparacion_long_name, ncol = 4, scales = "free") +
  scale_fill_manual(
    values = c("T54>T0" = "#1b7837", "T54<T0" = "#762a83")
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Delta",
    y = "",
    fill = NULL
  ) +
  theme_bw(base_size = 11) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92")
  )

print(p)

ggsave(
  filename = file.path(results_dir, "Delta_top_Genus.png"),
  plot = p,
  dpi = 1000,
  height = 10,
  width = 15,
  units = "in",
  scale = 0.7
)

# ==============================================================================
# 8. GRAFO DE DIFERENCIAS (T54 - T0), VISUALIZACION Y EXPORTACION
# ==============================================================================

etiquetas_comp <- sapply(comparisons, function(x) paste(x[1], x[2], sep = " - "))

df_long$comparacion_long <- etiquetas_comp[as.character(df_long$comparacion_long_name)]

umbral_delta <- 0.01 # 1% de cambio en abundancia relativa (cambia a 0.05 si prefieres 5%)

edges_df <- df_long %>%
  filter(!is.na(delta) & abs(delta) >= umbral_delta) %>%
  transmute(
    from = taxa,
    to = as.character(comparacion_long_name),
    taxa = taxa,
    comparacion = as.character(comparacion),
    comparacion_long = as.character(comparacion_long_name),
    delta = delta,
    abs_delta = abs(delta),
    signo = ifelse(delta > 0, "Positive", "Negative"),
    color = ifelse(delta > 0, "#1b7837", "#762a83")
  )

g_diff <- graph_from_data_frame(edges_df, directed = TRUE)

comps_labels <- unique(edges_df$comparacion_long)
is_comp <- V(g_diff)$name %in% comps_labels

V(g_diff)$tipo <- ifelse(is_comp, "T54-T0", "Genus")
V(g_diff)$color <- ifelse(is_comp, "#D95F02", "#377EB8")
V(g_diff)$shape <- ifelse(is_comp, "square", "circle")
V(g_diff)$size <- ifelse(is_comp, 13, 6.5)

V(g_diff)$label.cex <- ifelse(is_comp, 0.85, 0.62)
V(g_diff)$label.font <- ifelse(is_comp, 2, 1)
V(g_diff)$label.color <- ifelse(is_comp, "#111111", "#1F3A52")
V(g_diff)$label.dist <- ifelse(is_comp, 0, 0.7)

E(g_diff)$color <- edges_df$color
E(g_diff)$width <- scales::rescale(E(g_diff)$abs_delta, to = c(0.5, 2.5))

set.seed(42)
lay_raw <- layout_with_fr(g_diff, niter = 2000)
lay <- layout.norm(lay_raw, xmin = -0.8, xmax = 0.8, ymin = -0.8, ymax = 0.8)

txt_2lineas <- function(x) {
  partes <- strsplit(x, " - ", fixed = TRUE)[[1]]
  if (length(partes) == 2) {
    paste0(partes[1], " -\n", partes[2])
  } else {
    x
  }
}

png(
  filename = paste0(results_dir, "/red_diferencias_T54_T0_600dpi.png"),
  width = 12,
  height = 8,
  units = "in",
  res = 600,
  type = "cairo" # quita o cambia a "windows"/"quartz" si en tu equipo da problemas
)

plot(
  g_diff,
  layout = lay,
  rescale = FALSE,
  xlim = c(-1.15, 1.15),
  ylim = c(-1.15, 1.15),
  vertex.color = V(g_diff)$color,
  vertex.shape = V(g_diff)$shape,
  vertex.size = ifelse(is_comp, 3.2, 2.2),
  vertex.label = ifelse(is_comp, NA, V(g_diff)$name),
  vertex.label.cex = 0.62,
  vertex.label.color = "#1F3A52",
  vertex.label.dist = 0.55,
  edge.color = E(g_diff)$color,
  edge.width = E(g_diff)$width,
  edge.arrow.size = 0.25,
  edge.arrow.width = 0.8,
  main = ""
)

for (idx in which(is_comp)) {
  x_pos <- lay[idx, 1]
  y_pos <- lay[idx, 2] + 0.08
  txt_orig <- V(g_diff)$name[idx]
  txt_show <- txt_2lineas(txt_orig)
  
  lineas <- strsplit(txt_show, "\n", fixed = TRUE)[[1]]
  max_chars <- max(nchar(lineas))
  
  w_box <- max_chars * 0.0145
  h_box <- 0.052
  
  rect(
    x_pos - w_box, y_pos - h_box,
    x_pos + w_box, y_pos + h_box,
    col = adjustcolor("white", alpha.f = 0.92),
    border = "#D95F02",
    lwd = 0.8
  )
  text(x_pos, y_pos, labels = txt_show, cex = 0.72, font = 2, col = "#111111")
}

# legend(
#   "topleft",
#   legend = c("(T54 > T0)", "(T54 < T0)", "T54-T0", "Genus"),
#   col = c("#1b7837", "#762a83", "#D95F02", "#377EB8"),
#   pch = c(NA, NA, 15, 19),
#   lwd = c(2.5, 2.5, NA, NA),
#   pt.cex = c(NA, NA, 1.5, 1.3),
#   bty = "n",
#   cex = 0.85
# )
legend(
  x = -1.02,
  y = 1.02,
  xjust = 0,
  yjust = 1,
  legend = c("(T54 > T0)", "(T54 < T0)", "T54-T0", "Genus"),
  col = c("#1b7837", "#762a83", "#D95F02", "#377EB8"),
  pch = c(NA, NA, 15, 19),
  lwd = c(2.5, 2.5, NA, NA),
  pt.cex = c(NA, NA, 1.5, 1.3),
  bg = adjustcolor("white", alpha.f = 0.85),
  box.col = "grey80",
  cex = 0.85
)

dev.off()
# Exportar GraphML y tablas de aristas y nodos
write_graph(
  g_diff,
  file = paste0(results_dir, "/grafo_diferencias_T54_T0.graphml"),
  format = "graphml"
)

write.csv(
  edges_df,
  file = paste0(results_dir, "/nodos_aristas_edges.csv"),
  row.names = FALSE
)

nodes_df <- data.frame(
  id = V(g_diff)$name,
  tipo = V(g_diff)$tipo,
  color = V(g_diff)$color,
  stringsAsFactors = FALSE
)

if (exists("em_physeq2")) {
  tax_df <- as.data.frame(tax_table(em_physeq2))
  tax_df$label_id_clean <- make.unique(as.character(tax_df$Genus))
  idx <- match(nodes_df$id, tax_df$label_id_clean)
  nodes_df <- cbind(
    nodes_df,
    tax_df[idx, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")]
  )
}

write.csv(
  nodes_df,
  file = paste0(results_dir, "/nodos_aristas_nodes.csv"),
  row.names = FALSE
)


save.image(paste0(results_dir,"/STEP_1.RData"))


# 
# # 1. Transformar el objeto aglomerado por Genus (em_physeq2) a abundancia relativa
# phy_genus_rel <- microbiome::transform(em_physeq2, "compositional")
# 
# # 2. Extraer la matriz numérica (filas = taxones/géneros, columnas = muestras)
# rel_genus_mat <- as(otu_table(phy_genus_rel), "matrix")
# if (!taxa_are_rows(phy_genus_rel)) {
#   rel_genus_mat <- t(rel_genus_mat)
# }
# 
# # 3. Usar el nombre de Genus como nombre de fila (si existe y es limpio)
# tax_g <- as.data.frame(tax_table(phy_genus_rel))
# g_clean <- ifelse(
#   is.na(tax_g$Genus) | tax_g$Genus == "" |
#     grepl("uncultured|unknown|ambiguous|incertae", tax_g$Genus, ignore.case = TRUE),
#   rownames(rel_genus_mat),
#   tax_g$Genus
# )
# rownames(rel_genus_mat) <- make.unique(as.character(g_clean))
# 
# 
# library(igraph)
# 
# bloques <- list(
#   T0         = c("CVm_T0", "CV_TO"),
#   T54_mucil  = c("CVm_T54", "CsVm_T54"),
#   T54_sinmuc = c("CsV_T54", "CV_T54")
# )
# 
# # Matriz presencia/ausencia género x bloque
# pa <- sapply(bloques, function(s) as.numeric(rowSums(rel_genus_mat[, s, drop = FALSE] > 0) > 0))
# rownames(pa) <- rownames(rel_genus_mat)
# pa <- pa[rowSums(pa) > 0, ]
# 
# # Grafo bipartito género - bloque
# edges <- data.frame(
#   from = rep(rownames(pa), ncol(pa))[as.vector(pa) == 1],
#   to   = rep(colnames(pa), each = nrow(pa))[as.vector(pa) == 1]
# )
# g_pa <- graph_from_data_frame(edges, directed = FALSE)
# V(g_pa)$type <- V(g_pa)$name %in% colnames(pa)   # TRUE = bloque
# 
# # Comparación por pares: Jaccard + partición de Sørensen (Baselga)
# pares <- combn(colnames(pa), 2, simplify = FALSE)
# comp <- do.call(rbind, lapply(pares, function(p) {
#   a <- sum(pa[, p[1]] == 1 & pa[, p[2]] == 1)   # compartidos
#   b <- sum(pa[, p[1]] == 1 & pa[, p[2]] == 0)   # solo en p1
#   c <- sum(pa[, p[1]] == 0 & pa[, p[2]] == 1)   # solo en p2
#   sor <- (b + c) / (2 * a + b + c)
#   sim <- min(b, c) / (a + min(b, c))             # recambio puro
#   data.frame(bloque1 = p[1], bloque2 = p[2],
#              compartidos = a, solo_1 = b, solo_2 = c,
#              jaccard = a / (a + b + c),
#              sorensen = sor, recambio = sim, anidamiento = sor - sim)
# }))
# comp
# 
# # Perfil de cada género: en qué bloques aparece (útil para ver pérdidas/ganancias)
# perfil <- apply(pa, 1, function(x) paste(colnames(pa)[x == 1], collapse = "+"))
# table(perfil)
# 
# # Visualización: bipartito
# lay <- layout_as_bipartite(g_pa)
# plot(g_pa, layout = lay[, 2:1],
#      vertex.color = ifelse(V(g_pa)$type, "#D95F02", "#377EB8"),
#      vertex.shape = ifelse(V(g_pa)$type, "square", "circle"),
#      vertex.size  = ifelse(V(g_pa)$type, 18, 3),
#      vertex.label = ifelse(V(g_pa)$type, V(g_pa)$name, NA))
# 
# 
# 
# 
# # library(igraph)
# # library(ranger)
# # library(dplyr)
# 
# # ==============================================================================
# # GRAFO T0 (UNIÓN CVm_T0 | CV_TO), PESO MIN/MAX Y 4 MODELOS (SOLO GÉNEROS COMUNES)
# # ==============================================================================
# # 
# # ab_cvm0 <- as.numeric(rel_genus_mat[, "CVm_T0"])
# # ab_cv0  <- as.numeric(rel_genus_mat[, "CV_TO"])
# # names(ab_cvm0) <- rownames(rel_genus_mat)
# # names(ab_cv0)  <- rownames(rel_genus_mat)
# # 
# # # 1. Nodos del grafo T0: presentes en CVm_T0 O en CV_TO
# # t0_nodes <- rownames(rel_genus_mat)[(ab_cvm0 > 0) | (ab_cv0 > 0)]
# # 
# # min_t0 <- pmin(ab_cvm0[t0_nodes], ab_cv0[t0_nodes])
# # max_t0 <- pmax(ab_cvm0[t0_nodes], ab_cv0[t0_nodes])
# # minmax_ratio_t0 <- ifelse(max_t0 > 0, min_t0 / max_t0, 0)
# # 
# # # 2. Grafo T0 con peso min/max entre pares de géneros de T0
# # if (length(t0_nodes) >= 2) {
# #   pairs_t0 <- t(combn(t0_nodes, 2))
# #   a1 <- max_t0[pairs_t0[, 1]]
# #   a2 <- max_t0[pairs_t0[, 2]]
# #   
# #   w_mm <- ifelse(pmax(a1, a2) > 0, pmin(a1, a2) / pmax(a1, a2), 0)
# #   
# #   edges_t0 <- data.frame(
# #     from   = pairs_t0[, 1],
# #     to     = pairs_t0[, 2],
# #     weight = w_mm,
# #     stringsAsFactors = FALSE
# #   )
# #   
# #   g_t0 <- igraph::graph_from_data_frame(
# #     edges_t0,
# #     directed = FALSE,
# #     vertices = t0_nodes
# #   )
# # } else {
# #   g_t0 <- igraph::make_empty_graph(n = length(t0_nodes), directed = FALSE)
# #   if (length(t0_nodes) > 0) igraph::V(g_t0)$name <- t0_nodes
# #   igraph::E(g_t0)$weight <- numeric(0)
# # }
# # 
# # w_e <- if (igraph::ecount(g_t0) > 0) igraph::E(g_t0)$weight else NULL
# # 
# # df_t0 <- data.frame(
# #   genus           = t0_nodes,
# #   min_t0          = min_t0,
# #   max_t0          = max_t0,
# #   minmax_ratio_t0 = minmax_ratio_t0,
# #   deg_t0          = as.numeric(igraph::degree(g_t0, mode = "all")),
# #   str_t0          = as.numeric(igraph::strength(g_t0, weights = w_e, mode = "all")),
# #   stringsAsFactors = FALSE
# # )
# # 
# # # 3. Un modelo por cada T54 usando solo géneros presentes en T0 y en ese T54
# # t54_cols  <- c("CVm_T54", "CsVm_T54", "CsV_T54", "CV_T54")
# # pred_vars <- c("min_t0", "max_t0", "minmax_ratio_t0", "deg_t0", "str_t0")
# # 
# # set.seed(42)
# # modelos_t54 <- lapply(t54_cols, function(s54) {
# #   y_s54 <- as.numeric(rel_genus_mat[, s54])
# #   names(y_s54) <- rownames(rel_genus_mat)
# #   
# #   # Solo géneros presentes en T0 (> 0 en CVm_T0 o CV_TO) Y presentes en esta T54 (> 0)
# #   generos_comunes <- intersect(t0_nodes, names(y_s54)[y_s54 > 0])
# #   
# #   df_s54 <- df_t0 %>%
# #     filter(genus %in% generos_comunes) %>%
# #     mutate(y_t54 = y_s54[genus])
# #   
# #   rf_fit <- ranger(
# #     formula = as.formula(paste("y_t54 ~", paste(pred_vars, collapse = " + "))),
# #     data = df_s54[, c("y_t54", pred_vars), drop = FALSE],
# #     num.trees = 500,
# #     importance = "impurity"
# #   )
# #   
# #   df_s54$pred_t54 <- as.numeric(predict(rf_fit, data = df_s54[, pred_vars, drop = FALSE])$predictions)
# #   
# #   list(
# #     muestra_T54 = s54,
# #     n_comunes   = nrow(df_s54),
# #     data        = df_s54,
# #     model       = rf_fit,
# #     importance  = rf_fit$variable.importance,
# #     rmse        = sqrt(mean((df_s54$y_t54 - df_s54$pred_t54)^2))
# #   )
# # })
# # names(modelos_t54) <- t54_cols
# # 
# # # Resumen rápido de cuántos géneros comunes entraron en cada modelo y su RMSE
# # data.frame(
# #   muestra_T54 = names(modelos_t54),
# #   n_generos   = sapply(modelos_t54, function(x) x$n_comunes),
# #   rmse        = sapply(modelos_t54, function(x) x$rmse),
# #   row.names   = NULL
# # )
# 
# 
# ################################################################################
# # red de coocurrencias
# # ==============================================================================
# # 5b. LISTA DE ARISTAS GENERO-GENERO (una arista por par y muestra)
# # ==============================================================================
# 
# 
# 
# 
# 
# 
# # # Abundancia relativa por genero, con los mismos filtros y nombres (linaje) de la seccion 5.
# # # Se cierra con el total de cada muestra (incluye los taxones excluidos), igual que
# # # microbiome::transform(..., "compositional").
# # 
# # # Aglomerar a nivel de Genus y eliminar taxones sin lecturas
# # em_physeq_otu <- tax_glom(em_physeq, "Species")
# # em_physeq_otu <- prune_taxa(taxa_sums(em_physeq_otu) > 0, em_physeq_otu)
# # em_physeq_sp_comp <- microbiome::transform(em_physeq_otu, "compositional")
# # 
# # otu_mat <- as(otu_table(em_physeq_sp_comp), "matrix")
# # if (!taxa_are_rows(em_physeq_sp_comp)) {
# #   otu_mat <- t(otu_mat)
# # }
# # 
# # tax_df <- as.data.frame(tax_table(em_physeq_sp_comp))[, 1:7, drop = FALSE]
# # sp_col <- tax_df[, 7]
# # 
# # keep <- !is.na(sp_col) &
# #   sp_col != "" &
# #   !grepl("uncultured|unknown|ambiguous|incertae", sp_col, ignore.case = TRUE)
# # 
# # tax_labels <- apply(tax_df[keep, c(1,6,7), drop = FALSE], 1, paste, collapse = " ")
# # tax_labels <- gsub("\\bBacteria\\b\\s*", "B_", tax_labels)
# # tax_labels <- gsub("\\bFungi\\b\\s*", "F_", tax_labels)
# # 
# # ab <- otu_mat [keep, , drop = FALSE]
# # rownames(ab) <- tax_labels
# # ab <- sweep(ab, 2, colSums(otu_mat), "/")
# 
# # # Para cada muestra: todos los pares de generos presentes (abundancia > 0).
# # # Si un genero vale 0 en la muestra, no genera ninguna arista.
# # edges_gg <- rbindlist(lapply(colnames(ab), function(s) {
# #   v   <- ab[, s]
# #   idx <- which(v > 0)
# #   if (length(idx) < 2) return(NULL)
# #   pr  <- as.data.table(t(combn(idx, 2)))
# #   a   <- v[pr$V1]
# #   b   <- v[pr$V2]
# #   data.table(
# #     from        = names(v)[pr$V1],
# #     to          = names(v)[pr$V2],
# #     weight      = pmin(a, b) / pmax(a, b),   # simetrico, en (0, 1]; = exp(-|log(a/b)|)
# #     # muestra     = s,
# #     tratamiento = as.character(s_Data[s, "ID"])
# #   )
# # }))
# # 
# # # Etiquetas cortas (genero) para Cytoscape/Gephi
# # edges_gg[, from_genus := sub(".*;", "", from)]
# # edges_gg[, to_genus   := sub(".*;", "", to)]
# # 
# # edges_gg <- edges_gg[edges_gg$weight!=0,]
# # 
# # q10 <- quantile(edges_gg$weight,0.1)
# # edges_gg <- edges_gg[edges_gg$weight>q10,]
# # 
# # g    <- graph_from_data_frame(unique(edges_gg[, .(from, to)]), directed = FALSE)
# # comp <- igraph::components(g)
# # comp$no                                   # número de componentes
# # 
# # # # Revisiones
# # # nrow(edges_gg)
# # # # edges_gg[, .N, by = .(muestra, tratamiento)]
# # # summary(edges_gg$weight)
# # 
# # # Aristas: .edg tabulado, sin encabezado (from, to, weight, tratamiento)
# # fwrite(edges_gg[, .(from, to, weight, tratamiento)],
# #        paste0(dir, "/RESULTS/red_genero_genero.edg"),
# #        sep = "\t", col.names = FALSE)
# # 
# # 
# # 
# # 
# # path <- "D:/PROGRAMAS/Dropbox/IRINA/RESULTS/red.emb"
# # 
# # # Skip line 1 ("1253 128") and read each row as a single string
# # dt_raw <- fread(path, skip = 1L, sep = "\n", header = FALSE)
# # 
# # # Split into taxon (first token) and the 128 embedding numbers
# # parts <- tstrsplit(trimws(dt_raw$V1), "[[:space:]]+", type.convert = FALSE)
# # taxa  <- parts[[1]]
# # emb   <- as.matrix(as.data.table(parts[-1])[, lapply(.SD, as.numeric)])
# # rownames(emb) <- taxa 
# # 
# # 
# # 
# # # 1. Define los 4 tratamientos/muestras que vas a modelar (ajusta los nombres si usas otros)
# # trts_4 <- c("CVm_T0", "CV_TO", "CVm_T54", "CsVm_T54","CsV_T54","CV_T54")
# # y_net_df <- as.data.frame(sapply(trts_4, function(trt) {
# #   nodos_trt <- unique(c(
# #     edges_gg[tratamiento == trt, from],
# #     edges_gg[tratamiento == trt, to]
# #   ))
# #   as.integer(rownames(emb) %in% nodos_trt)
# # }))
# # y_net_df <- cbind(taxon = rownames(emb), y_net_df)
# # 
# # emb_clean <- as.data.frame(emb)
# # colnames(emb_clean) <- paste0("dim_", seq_len(ncol(emb_clean)))
# # 
# # datasets_4 <- lapply(trts_4, function(trt) {
# #   data.frame(
# #     taxon = y_net_df$taxon,
# #     y = factor(y_net_df[[trt]], levels = c("0", "1")),
# #     emb_clean,
# #     check.names = FALSE
# #   )
# # })
# # names(datasets_4) <- trts_4
# # ################################################################################
# ###ML
# library(ranger)
# library(data.table)
# library(dplyr)
# library(rsample)
# library(yardstick)
# 
# # ---- Parámetros (modificables) ----
# N_CORES <- 6     # núcleos fijos
# V       <- 5     # folds
# REPEATS <- 10     # repeticiones de la CV
# THR     <- 0.7   # umbral de clasificación
# # -----------------------------------
# 
# pred_cols <- colnames(emb_clean)
# lv <- c("0", "1")   # "1" = clase positiva (event_level = "second")
# 
# metricas_clase <- metric_set(accuracy, bal_accuracy, sens, spec,
#                              precision, f_meas, mcc)
# 
# oof <- lapply(names(datasets_4), function(trt) {
#   df_i  <- datasets_4[[trt]]
#   folds <- vfold_cv(df_i, v = V, repeats = REPEATS, strata = y)
#   
#   rbindlist(lapply(seq_len(nrow(folds)), function(i) {
#     s        <- folds$splits[[i]]
#     train_df <- analysis(s)[,   c("y", pred_cols)]
#     test_df  <- assessment(s)
#     
#     n_tab  <- table(train_df$y)
#     case_w <- ifelse(train_df$y == "1",
#                      sum(n_tab) / (2 * n_tab[["1"]]),
#                      sum(n_tab) / (2 * n_tab[["0"]]))
#     
#     rf <- ranger(
#       y ~ ., data = train_df,
#       num.trees = 500,
#       mtry = floor(sqrt(length(pred_cols))),
#       probability = TRUE,
#       case.weights = case_w,
#       seed = 123,
#       num.threads = N_CORES
#     )
#     p1 <- predict(rf, data = test_df[, pred_cols])$predictions[, "1"]
#     
#     data.table(
#       tratamiento = trt,
#       rep    = folds$id[i],
#       fold   = folds$id2[i],
#       taxon  = test_df$taxon,
#       truth  = factor(as.character(test_df$y), levels = lv),
#       prob_1 = p1,
#       pred   = factor(ifelse(p1 >= THR, "1", "0"), levels = lv)
#     )
#   }))
# })
# oof <- rbindlist(oof)
# 
# # Métricas por repetición y muestra (cada repetición usa todos los nodos como test)
# met_clase <- oof %>%
#   group_by(tratamiento, rep) %>%
#   metricas_clase(truth = truth, estimate = pred, event_level = "second")
# 
# met_prob <- oof %>%
#   group_by(tratamiento, rep) %>%
#   bind_rows(.) %>%
#   { bind_rows(
#     roc_auc(., truth, prob_1, event_level = "second"),
#     pr_auc( ., truth, prob_1, event_level = "second")
#   ) }
# 
# resumen <- bind_rows(met_clase, met_prob) %>%
#   group_by(tratamiento, .metric) %>%
#   summarise(media = mean(.estimate, na.rm = TRUE),
#             sd    = sd(.estimate,   na.rm = TRUE), .groups = "drop") %>%
#   tidyr::pivot_wider(names_from = .metric, values_from = c(media, sd))
# 
# write.csv(resumen,paste0(dir,"/RESULTS/","RF.csv"))
# # Prevalencia de la clase 1 por muestra (para interpretar accuracy y PR-AUC)
# prev <- oof[rep == "Repeat1", .(prevalencia = mean(truth == "1")), by = tratamiento]
# print(left_join(prev, resumen, by = "tratamiento"))
# 
# # Ranking de géneros: probabilidad out-of-fold promediada entre repeticiones
# top_generos_net <- lapply(split(oof, oof$tratamiento), function(d) {
#   d[, .(prob_1 = round(mean(prob_1), 4),
#         y_real = as.character(truth[1])), by = taxon
#   ][, genus := sub(".*;", "", taxon)][order(-prob_1)]
# })
# 
# #(pecanpy_env) D:\edge2vec-master>pecanpy --input D:/PROGRAMAS/Dropbox/IRINA/RESULTS/red_genero_genero.edg --output D:/PROGRAMAS/Dropbox/IRINA/RESULTS/red.emb --mode SparseOTF --extend
# # ==============================================================================
# # 5.c  PRESENCIA/AUSENCIA, GRAFICO UPSET Y OTU Exclusivos
# # ==============================================================================
# # Asegurar que los taxones estén en filas
# otu_mat <- as(otu_table(em_physeq), "matrix")
# if (!taxa_are_rows(em_physeq)) {
#   otu_mat <- t(otu_mat)
# }
# 
# tax_df <- as.data.frame(tax_table(em_physeq))[, 1:7, drop = FALSE]
# genus_col <- tax_df[, 7]
# 
# keep <- !is.na(genus_col) &
#   genus_col != "" &
#   !grepl("uncultured|unknown|ambiguous|incertae", genus_col, ignore.case = TRUE)
# 
# ot_clean <- as.data.frame(otu_mat[keep, , drop = FALSE])
# ot_clean[ot_clean > 0] <- 1
# 
# # Usar nombre completo del linaje o género único para evitar duplicados ambiguos
# tax_labels <- apply(tax_df[keep, 1:7, drop = FALSE], 1, paste, collapse = ";")
# keep_unique <- !duplicated(tax_labels)
# ot_clean <- ot_clean[keep_unique, , drop = FALSE]
# rownames(ot_clean) <- tax_labels[keep_unique]
# 
# list_venn <- lapply(seq_len(ncol(ot_clean)), function(i) {
#   rownames(ot_clean)[ot_clean[, i] > 0]
# })
# names(list_venn) <- colnames(ot_clean) # o s_Data$ID si ya verificaste el orden
# 
# # Grafico UpSet de intersecciones entre muestras
# upR <- upset(
#   fromList(list_venn),
#   # nsets = length(list_venn),
#   keep.order = T,
#   # nintersects = 100,
#   order.by = "freq",
#   # main.bar.color = "",
#   sets.bar.color = "gray90",
#   matrix.color = "#2b5c8f",
#   # shade.color = "#e8eef5",
#   text.scale = 1.2
# )
# png(
#   filename = paste0(dir, "/RESULTS/upset_intersecciones_muestras_OTU.png"),
#   width = 2400,
#   height = 1600,
#   res = 300
# )
# print(upR)
# dev.off()
# 
# # Unir taxones por tratamiento (si hubiera nombres repetidos) y calcular unicos
# venn_by_trt <- lapply(unique(names(list_venn)), function(trt) {
#   unique(unlist(list_venn[names(list_venn) == trt]))
# })
# names(venn_by_trt) <- unique(names(list_venn))
# 
# unicos_por_tratamiento <- lapply(names(venn_by_trt), function(trt) {
#   otros <- unlist(venn_by_trt[names(venn_by_trt) != trt])
#   setdiff(venn_by_trt[[trt]], otros)
# })
# names(unicos_por_tratamiento) <- names(venn_by_trt)
# 
# # Cantidad de generos exclusivos por tratamiento/muestra
# sapply(unicos_por_tratamiento, length)
# s
# 
# 
# # Nodos: tabulado, con encabezado (id, linaje, genus)
# # fwrite(nodos,
# #        paste0(dir, "/RESULTS/red_genero_genero_nodos.tsv"),
# #        sep = "\t")
# ################################################################################
# # library(UpSetR)
# # library(igraph)
# # 
# mat_bin <- as.matrix(fromList(list_venn))
# coex_mat <- mat_bin %*% t(mat_bin)
# diag(coex_mat) <- 0
# 
# g <- graph_from_adjacency_matrix(
#   coex_mat,
#   mode = "undirected",
#   weighted = TRUE,
#   diag = FALSE
# )
# 
# # Simplificación por percentil sin borrar vértices aislados si quieres conservarlos
# cutoff <- quantile(E(g)$weight, probs = 0.9, na.rm = TRUE)
# g_sub <- subgraph_from_edges(g, which(E(g)$weight >= cutoff), delete.vertices = FALSE)
# 
# # Quitar géneros que quedaron sin conexiones tras el corte (opcional; cambia a FALSE para no borrar ninguno)
# g_sub <- delete_vertices(g_sub, which(degree(g_sub) == 0))
# 
# # Muestras a las que pertenece cada género (vértice)
# sample_names <- colnames(mat_bin)
# 
# v_samples <- vapply(V(g_sub)$name, function(tx) {
#   present <- sample_names[mat_bin[tx, ] > 0]
#   paste(present, collapse = ";")
# }, character(1))
# 
# v_group <- vapply(V(g_sub)$name, function(tx) {
#   present <- sample_names[mat_bin[tx, ] > 0]
#   if (length(present) == 1) present else "Compartida"
# }, character(1))
# 
# V(g_sub)$samples <- v_samples
# V(g_sub)$sample_group <- v_group
# V(g_sub)$n_samples <- vapply(V(g_sub)$name, function(tx) sum(mat_bin[tx, ] > 0), integer(1))
# 
# # Muestras compartidas por cada arista
# edge_ends <- ends(g_sub, E(g_sub), names = TRUE)
# E(g_sub)$shared_samples <- vapply(seq_len(nrow(edge_ends)), function(i) {
#   shared <- sample_names[(mat_bin[edge_ends[i, 1], ] > 0) & (mat_bin[edge_ends[i, 2], ] > 0)]
#   paste(shared, collapse = ";")
# }, character(1))
# 
# E(g_sub)$width <- scales::rescale(E(g_sub)$weight, to = c(0.8, 4))
# V(g_sub)$size <- scales::rescale(degree(g_sub), to = c(4, 12))
# 
# write_graph(
#   g_sub,
#   file = paste0(dir, "/RESULTS/generos_graph.graphml"),
#   format = "graphml"
# )
# 
# # library(ComplexHeatmap)
# # m <- make_comb_mat(list_venn)
# # UpSet(
# #   m,
# #   comb_col = ifelse(comb_degree(m) == 1, "#4c9a2a", "#2b5c8f"),
# #   top_annotation = upset_top_annotation(m, gp = gpar(fill = "#2b5c8f")),
# #   right_annotation = upset_right_annotation(m, gp = gpar(fill = "#4c9a2a"))
# # )
# 
# 
# # ==============================================================================
# # 8.1 GRAFO DE DIFERENCIAS (T54 - T0) SIN UMBRAL, VISUALIZACION Y EXPORTACION
# # ==============================================================================
# 
# etiquetas_comp <- sapply(comparisons, function(x) paste(x[1], x[2], sep = " - "))
# 
# df_long$comparacion_long <- etiquetas_comp[as.character(df_long$comparacion)]
# 
# # Sin umbral: se conservan todas las diferencias no NA (y distintas de 0 si aplica)
# edges_df <- df_long %>%
#   filter(!is.na(delta) & delta != 0) %>%
#   transmute(
#     from = label_id,
#     to = as.character(comparacion_long),
#     taxa = taxa,
#     comparacion = as.character(comparacion),
#     comparacion_long = as.character(comparacion_long),
#     delta = delta,
#     abs_delta = abs(delta),
#     signo = ifelse(delta > 0, "Positive", "Negative"),
#     color = ifelse(delta > 0, "#1b7837", "#762a83")
#   )
# 
# g_diff <- graph_from_data_frame(edges_df, directed = TRUE)
# 
# comps_labels <- unique(edges_df$comparacion_long)
# is_comp <- V(g_diff)$name %in% comps_labels
# 
# V(g_diff)$tipo <- ifelse(is_comp, "T54-T0", "Genus")
# V(g_diff)$color <- ifelse(is_comp, "#D95F02", "#377EB8")
# V(g_diff)$shape <- ifelse(is_comp, "square", "circle")
# V(g_diff)$size <- ifelse(is_comp, 13, 6.5)
# 
# V(g_diff)$label.cex <- ifelse(is_comp, 0.85, 0.45)
# V(g_diff)$label.font <- ifelse(is_comp, 2, 1)
# V(g_diff)$label.color <- ifelse(is_comp, "#111111", "#1F3A52")
# V(g_diff)$label.dist <- ifelse(is_comp, 0, 0.55)
# 
# # Evitar NaN si todos los valores absolutos son iguales
# edge_widths <- if (length(unique(edges_df$abs_delta)) > 1) {
#   scales::rescale(edges_df$abs_delta, to = c(0.2, 1.5))
# } else {
#   rep(0.6, nrow(edges_df))
# }
# 
# E(g_diff)$color <- edges_df$color
# E(g_diff)$width <- edge_widths
# 
# set.seed(42)
# lay_raw <- layout_with_fr(g_diff, niter = 2000)
# lay <- layout.norm(lay_raw, xmin = -0.8, xmax = 0.8, ymin = -0.8, ymax = 0.8)
# 
# txt_2lineas <- function(x) {
#   partes <- strsplit(x, " - ", fixed = TRUE)[[1]]
#   if (length(partes) == 2) {
#     paste0(partes[1], " -\n", partes[2])
#   } else {
#     x
#   }
# }
# 
# png(
#   filename = paste0(dir, "/RESULTS/red_diferencias_T54_T0_sin_umbral_600dpi.png"),
#   width = 14,
#   height = 10,
#   units = "in",
#   res = 600,
#   type = "cairo"
# )
# 
# plot(
#   g_diff,
#   layout = lay,
#   rescale = FALSE,
#   xlim = c(-1.15, 1.15),
#   ylim = c(-1.15, 1.15),
#   vertex.color = V(g_diff)$color,
#   vertex.shape = V(g_diff)$shape,
#   vertex.size = ifelse(is_comp, 3.0, 1.8),
#   vertex.label = ifelse(is_comp, NA, V(g_diff)$name),
#   vertex.label.cex = 0.45,
#   vertex.label.color = "#1F3A52",
#   vertex.label.dist = 0.45,
#   edge.color = E(g_diff)$color,
#   edge.width = E(g_diff)$width,
#   edge.arrow.size = 0.2,
#   edge.arrow.width = 0.7,
#   main = ""
# )
# 
# for (idx in which(is_comp)) {
#   x_pos <- lay[idx, 1]
#   y_pos <- lay[idx, 2] + 0.08
#   txt_orig <- V(g_diff)$name[idx]
#   txt_show <- txt_2lineas(txt_orig)
#   
#   lineas <- strsplit(txt_show, "\n", fixed = TRUE)[[1]]
#   max_chars <- max(nchar(lineas))
#   
#   w_box <- max_chars * 0.0145
#   h_box <- 0.052
#   
#   rect(
#     x_pos - w_box, y_pos - h_box,
#     x_pos + w_box, y_pos + h_box,
#     col = adjustcolor("white", alpha.f = 0.92),
#     border = "#D95F02",
#     lwd = 0.8
#   )
#   text(x_pos, y_pos, labels = txt_show, cex = 0.72, font = 2, col = "#111111")
# }
# 
# legend(
#   x = -1.08,
#   y = 1.08,
#   xjust = 0,
#   yjust = 1,
#   legend = c("(T54 > T0)", "(T54 < T0)", "T54-T0", "Genus"),
#   col = c("#1b7837", "#762a83", "#D95F02", "#377EB8"),
#   pch = c(NA, NA, 15, 19),
#   lwd = c(2.5, 2.5, NA, NA),
#   pt.cex = c(NA, NA, 1.5, 1.3),
#   bg = adjustcolor("white", alpha.f = 0.85),
#   box.col = "grey80",
#   cex = 0.85
# )
# 
# dev.off()
# 
# # Exportar GraphML y tablas de aristas y nodos
# write_graph(
#   g_diff,
#   file = paste0(dir, "/RESULTS/grafo_diferencias_T54_T0_sin_umbral.graphml"),
#   format = "graphml"
# )
# 
# write.csv(
#   edges_df,
#   file = paste0(dir, "/RESULTS/nodos_aristas_edges_sin_umbral.csv"),
#   row.names = FALSE
# )
# 
# nodes_df <- data.frame(
#   id = V(g_diff)$name,
#   tipo = V(g_diff)$tipo,
#   color = V(g_diff)$color,
#   stringsAsFactors = FALSE
# )
# 
# 
# #pecanpy --input D:/PROGRAMAS/Dropbox/IRINA/RESULTS/nodos_aristas_edges_sin_umbral.edg --output D:/PROGRAMAS/Dropbox/IRINA/RESULTS/edge_emb.emb --mode SparseOTF --extend
# if (exists("em_physeq2")) {
#   tax_df <- as.data.frame(tax_table(em_physeq2))
#   tax_df$label_id_clean <- make.unique(as.character(tax_df$Genus))
#   idx <- match(nodes_df$id, tax_df$label_id_clean)
#   nodes_df <- cbind(
#     nodes_df,
#     tax_df[idx, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")]
#   )
# }
# 
# write.csv(
#   nodes_df,
#   file = paste0(dir, "/RESULTS/nodos_aristas_nodes_sin_umbral.csv"),
#   row.names = FALSE
# )
# 
# # ==============================================================================
# # 9. MEDIDAS RESUMEN DEL GRAFO Y DETECCION DE COMUNIDADES
# # ==============================================================================
# 
# # Asignar peso explícito a las aristas usando abs_delta
# E(g_diff)$weight <- E(g_diff)$abs_delta
# 
# # --- A) MEDIDAS RESUMEN GLOBALES ---
# g_undir <- as.undirected(
#   g_diff,
#   mode = "collapse",
#   edge.attr.comb = list(weight = "sum", "ignore")
# )
# 
# resumen_global <- data.frame(
#   n_nodos = vcount(g_diff),
#   n_generos = sum(V(g_diff)$tipo == "Genus"),
#   n_comparaciones = sum(V(g_diff)$tipo == "T54-T0"),
#   n_aristas = ecount(g_diff),
#   aristas_positivas = sum(E(g_diff)$delta > 0),
#   aristas_negativas = sum(E(g_diff)$delta < 0),
#   densidad_dirigida = round(edge_density(g_diff, loops = FALSE), 4),
#   densidad_no_dirigida = round(edge_density(g_undir, loops = FALSE), 4),
#   reciprocidad = round(reciprocity(g_diff), 4),
#   transitividad_global = round(transitivity(g_undir, type = "global"), 4),
#   longitud_camino_prom = round(mean_distance(g_undir, directed = FALSE), 4),
#   diametro_no_dirigido = diameter(g_undir, directed = FALSE, weights = NA)
#   # grado_medio = round(mean(degree(g_diff)), 4) #,
#   # fuerza_media_ponderada = round(mean(strength(g_diff, mode = "all", weights = E(g_diff)$weight)), 4)
# )
# write.csv(resumen_global,paste0(dir,"/RESULTS/resumen_grafo.csv"))
# print(resumen_global)
# 
# # --- B) MEDIDAS A NIVEL DE NODO ---
# metricas_nodos <- data.frame(
#   id = V(g_diff)$name,
#   tipo = V(g_diff)$tipo,
#   grado_total = igraph::degree(g_diff, mode = "all"),
#   grado_in = igraph::degree(g_diff, mode = "in"),
#   grado_out = igraph::degree(g_diff, mode = "out"),
#   fuerza_total = round(igraph::strength(g_diff, mode = "all", weights = E(g_diff)$weight), 4),
#   fuerza_in = round(igraph::strength(g_diff, mode = "in", weights = E(g_diff)$weight), 4),
#   fuerza_out = round(igraph::strength(g_diff, mode = "out", weights = E(g_diff)$weight), 4),
#   betweenness_dir = round(igraph::betweenness(g_diff, directed = TRUE, normalized = TRUE), 4),
#   closeness_all = round(igraph::closeness(g_undir, mode = "all", normalized = TRUE), 4),
#   eigenvector_undir = round(igraph::eigen_centrality(g_undir, directed = T, weights = E(g_undir)$weight)$vector, 4),
#   stringsAsFactors = FALSE
# )
# 
# write.csv(metricas_nodos,paste0(dir,"/RESULTS/resumen_nodos_grafo.csv"))
# 
# 
# # --- C) DETECCION DE COMUNIDADES ---
# # set.seed(42)
# # 
# # # 1. Louvain (optimización jerárquica de modularidad sobre grafo colapsado ponderado)
# # com_louvain <- cluster_louvain(g_undir, weights = E(g_undir)$weight)
# # mod_louvain <- round(modularity(com_louvain), 4)
# # 
# # # 2. Walktrap (caminatas aleatorias sobre grafo dirigido ponderado)
# # com_walktrap <- cluster_walktrap(g_diff, weights = E(g_diff)$weight, steps = 4)
# # mod_walktrap <- round(modularity(g_diff, membership(com_walktrap), weights = E(g_diff)$weight), 4)
# # 
# # message("Modularidad Louvain (no dirigido ponderado): ", mod_louvain,
# #         " | Comunidades: ", length(unique(membership(com_louvain))))
# # message("Modularidad Walktrap (dirigido ponderado): ", mod_walktrap,
# #         " | Comunidades: ", length(unique(membership(com_walktrap))))
# # 
# # metricas_nodos$com_louvain <- membership(com_louvain)[match(metricas_nodos$id, names(membership(com_louvain)))]
# # metricas_nodos$com_walktrap <- membership(com_walktrap)[match(metricas_nodos$id, names(membership(com_walktrap)))]
# # 
# # # --- D) EXPORTAR TABLAS RESUMEN ---
# # write.csv(
# #   resumen_global,
# #   file = paste0(dir, "/RESULTS/resumen_grafo_global.csv"),
# #   row.names = FALSE
# # )
# # 
# # write.csv(
# #   metricas_nodos,
# #   file = paste0(dir, "/RESULTS/metricas_nodos_comunidades.csv"),
# #   row.names = FALSE
# # )
# 
# 
# 
# # 
# # # --- C) DETECCION DE COMUNIDADES ---
# # set.seed(42)
# # 
# # N_RUNS   <- 100                  # corridas por algoritmo estocastico
# # RES_GRID <- c(1, 1.5, 2)         # resoluciones a explorar en Leiden
# # # En igraph viejo el argumento es resolution_parameter en vez de resolution
# # 
# # # Utilidades
# # mod_w <- function(r, g) modularity(g, membership(r), weights = E(g)$weight)
# # ari <- function(runs, ref) mean(sapply(runs, function(r)
# #   igraph::compare(membership(ref), membership(r), method = "adjusted.rand")))
# # asignar <- function(com) {
# #   m <- as.integer(membership(com))
# #   names(m) <- V(g_undir)$name            # mismo orden que V(g_diff)
# #   m[metricas_nodos$id]
# # }
# # 
# # # 1. Louvain (grafo colapsado ponderado)
# # com_louvain <- cluster_louvain(g_undir, weights = E(g_undir)$weight)
# # mod_louvain <- round(mod_w(com_louvain, g_undir), 4)
# # 
# # # 2. Walktrap (grafo dirigido ponderado)
# # com_walktrap <- cluster_walktrap(g_diff, weights = E(g_diff)$weight, steps = 4)
# # mod_walktrap <- round(modularity(g_diff, membership(com_walktrap),
# #                                  weights = E(g_diff)$weight), 4)
# # 
# # # 3. Leiden: barrido de resolucion, 100 corridas por valor
# # leiden_res <- lapply(RES_GRID, function(res) {
# #   runs <- lapply(seq_len(N_RUNS), function(i)
# #     cluster_leiden(g_undir, objective_function = "modularity",
# #                    weights = E(g_undir)$weight,
# #                    resolution = res, n_iterations = -1))
# #   mods <- sapply(runs, mod_w, g = g_undir)
# #   best <- runs[[which.max(mods)]]
# #   list(res = res, runs = runs, best = best, mod = max(mods),
# #        k = length(unique(membership(best))), ari = ari(runs, best))
# # })
# # 
# # tab_leiden <- data.frame(
# #   resolution = sapply(leiden_res, `[[`, "res"),
# #   k          = sapply(leiden_res, `[[`, "k"),
# #   modularidad = round(sapply(leiden_res, `[[`, "mod"), 4),
# #   ARI_estabilidad = round(sapply(leiden_res, `[[`, "ari"), 3)
# # )
# # print(tab_leiden)
# # write.csv(tab_leiden, paste0(dir, "/RESULTS/leiden_barrido_resolucion.csv"), row.names = FALSE)
# # 
# # # Elegir la resolucion final (cambia el indice segun la tabla: 1 = res 1, 2 = 1.5, 3 = 2)
# # IDX_FINAL   <- 1
# # com_leiden  <- leiden_res[[IDX_FINAL]]$best
# # 
# # message("Modularidad Louvain: ", mod_louvain,
# #         " | Comunidades: ", length(unique(membership(com_louvain))))
# # message("Modularidad Walktrap: ", mod_walktrap,
# #         " | Comunidades: ", length(unique(membership(com_walktrap))))
# # message("Modularidad Leiden (res=", RES_GRID[IDX_FINAL], "): ",
# #         round(leiden_res[[IDX_FINAL]]$mod, 4),
# #         " | Comunidades: ", leiden_res[[IDX_FINAL]]$k,
# #         " | ARI: ", round(leiden_res[[IDX_FINAL]]$ari, 3), "\n")
# # 
# # # Concordancia entre algoritmos
# # message("ARI Louvain vs Leiden:   ",
# #         round(igraph::compare(membership(com_louvain), membership(com_leiden), method = "adjusted.rand"), 3))
# # message("ARI Walktrap vs Leiden:  ",
# #         round(igraph::compare(membership(com_walktrap), membership(com_leiden), method = "adjusted.rand"), 3), "\n")
# # 
# # # Asignar comunidades a la tabla de nodos
# # metricas_nodos$com_louvain  <- asignar(com_louvain)
# # metricas_nodos$com_walktrap <- asignar(com_walktrap)
# # metricas_nodos$com_leiden   <- asignar(com_leiden)
# # 
# # # Composicion de cada comunidad Leiden (generos y comparaciones)
# # print(table(metricas_nodos$tipo, metricas_nodos$com_leiden))
# # 
# # # --- D) EXPORTAR TABLAS RESUMEN ---
# # write.csv(
# #   resumen_global,
# #   file = paste0(dir, "/RESULTS/resumen_grafo_global.csv"),
# #   row.names = FALSE
# # )
# # 
# # write.csv(
# #   metricas_nodos,
# #   file = paste0(dir, "/RESULTS/metricas_nodos_comunidades.csv"),
# #   row.names = FALSE
# # )
# 
# 
# 
# set.seed(42)
# N_RUNS   <- 260
# TAU      <- 0.1    # co-asociaciones < TAU se descartan (decisión tuya, repórtala)
# MAX_ITER <- 10
# 
# coasoc <- function(g, n_runs) {
#   memb <- sapply(seq_len(n_runs), function(i)
#     membership(cluster_leiden(g, objective_function = "modularity",
#                               weights = E(g)$weight,
#                               resolution = 1, n_iterations = -1)))
#   rownames(memb) <- V(g)$name
#   C <- Reduce(`+`, lapply(seq_len(n_runs), function(i)
#     outer(memb[, i], memb[, i], "="))) / n_runs
#   diag(C) <- 0
#   C
# }
# 
# g_it <- g_undir
# C0 <- NULL
# for (it in seq_len(MAX_ITER)) {
#   C <- coasoc(g_it, N_RUNS)
#   if (is.null(C0)) C0 <- C                 # co-asociación de la 1ª ronda: estabilidad por nodo
#   C[C < TAU] <- 0
#   g_it <- graph_from_adjacency_matrix(C, mode = "undirected",
#                                       weighted = TRUE, diag = FALSE)
#   message("Iteración ", it, ": aristas = ", ecount(g_it),
#           " | todas con peso 1: ", all(E(g_it)$weight == 1))
#   if (all(E(g_it)$weight == 1)) break      # convergió: todas las corridas coinciden
# }
# 
# cons <- components(g_it)$membership        # al converger, los componentes son las comunidades
# metricas_nodos$com_consenso <- cons[metricas_nodos$id]
# 
# # estabilidad por nodo (primera ronda, antes de iterar)
# estab <- sapply(rownames(C0), function(n) {
#   m <- setdiff(names(cons)[cons == cons[n]], n)
#   if (length(m)) mean(C0[n, m]) else NA })
# metricas_nodos$estab_nodo <- estab[metricas_nodos$id]
# 
# table(metricas_nodos$tipo, metricas_nodos$com_consenso)
# 
# 
# # ==============================================================================
# # 10. LABEL PROPAGATION HACIA GRUPOS T54 SOBRE g_diff
# # ==============================================================================
# 
# 
# 
#   # ==============================================================================
# # 9. GRAFOS BIPARTITOS DE DELTAS POSITIVOS (> 0.1) Y NEGATIVOS (< -0.1)
# # ==============================================================================
# # 
# # df_delta_matrix <- df_delta
# # df_delta_matrix$taxa <- NULL
# # rownames(df_delta_matrix) <- make.unique(as.character(tt_table_genus$Genus))
# # 
# # umbral_pos <- 0.1
# # umbral_neg <- -0.1
# # 
# # # 1. Grafo bipartito para deltas positivos (delta > 0.1)
# # incidencia_pos <- sweep(df_delta_matrix, 1, umbral_pos, FUN = ">") * 1L
# # g_bip_pos <- graph_from_incidence_matrix(incidencia_pos, directed = FALSE)
# # 
# # V(g_bip_pos)$tipo <- ifelse(V(g_bip_pos)$type, "Comparacion", "Genero")
# # V(g_bip_pos)$color <- ifelse(V(g_bip_pos)$tipo == "Comparacion", "#1b7837", "#377EB8")
# # V(g_bip_pos)$shape <- ifelse(V(g_bip_pos)$tipo == "Comparacion", "square", "circle")
# # V(g_bip_pos)$size <- ifelse(V(g_bip_pos)$tipo == "Comparacion", 14, 8)
# # 
# # plot(
# #   g_bip_pos,
# #   vertex.label.cex = 0.75,
# #   main = "Grafo bipartito Género-Comparación (Delta > 0.1)"
# # )
# # 
# # write_graph(
# #   g_bip_pos,
# #   file = paste0(dir, "/RESULTS/delta_pos.graphml"),
# #   format = "graphml"
# # )
# # # 2. Grafo bipartito para deltas negativos (delta < -0.1)
# # incidencia_neg <- sweep(df_delta_matrix, 1, umbral_neg, FUN = "<") * 1L
# # g_bip_neg <- graph_from_incidence_matrix(incidencia_neg, directed = FALSE)
# # 
# # V(g_bip_neg)$tipo <- ifelse(V(g_bip_neg)$type, "Comparacion", "Genero")
# # V(g_bip_neg)$color <- ifelse(V(g_bip_neg)$tipo == "Comparacion", "#762a83", "#377EB8")
# # V(g_bip_neg)$shape <- ifelse(V(g_bip_neg)$tipo == "Comparacion", "square", "circle")
# # V(g_bip_neg)$size <- ifelse(V(g_bip_neg)$tipo == "Comparacion", 14, 8)
# # 
# # plot(
# #   g_bip_neg,
# #   vertex.label.cex = 0.75,
# #   main = "Grafo bipartito Género-Comparación (Delta < -0.1)"
# # )
# # 
# # 
# # write_graph(
# #   g_bip_neg,
# #   file = paste0(dir, "/RESULTS/delta_neg.graphml"),
# #   format = "graphml"
# # )
# # 
# # # ==============================================================================
# # # 9.1 GRAFO BIPARTITO CON PESOS POSITIVOS Y NEGATIVOS (|DELTA| > 0.1)
# # # ==============================================================================
# # 
# # # Convertir a matriz numerica y conservar solo valores con magnitud > 0.1
# # mat_delta <- as.matrix(df_delta_matrix)
# # storage.mode(mat_delta) <- "numeric"
# # mat_delta[is.na(mat_delta) | abs(mat_delta) <= 0.1] <- 0
# # 
# # # Crear grafo bipartito ponderado (weighted = TRUE asigna el valor de delta a E(g)$weight)
# # g_bip_delta <- graph_from_incidence_matrix(
# #   mat_delta,
# #   directed = T,
# #   weighted = TRUE
# # )
# # 
# # # Atributos visuales de nodos (Comparacion vs. Genero)
# # V(g_bip_delta)$tipo <- ifelse(V(g_bip_delta)$type, "Comparacion", "Genero")
# # V(g_bip_delta)$color <- ifelse(V(g_bip_delta)$tipo == "Comparacion", "#2b5c8f", "#377EB8")
# # V(g_bip_delta)$shape <- ifelse(V(g_bip_delta)$tipo == "Comparacion", "square", "circle")
# # V(g_bip_delta)$size <- ifelse(V(g_bip_delta)$tipo == "Comparacion", 14, 8)
# # 
# # # Atributos visuales y descriptivos de aristas segun signo y magnitud del delta
# # E(g_bip_delta)$direccion <- ifelse(E(g_bip_delta)$weight > 0, "Aumenta (> 0.1)", "Disminuye (< -0.1)")
# # E(g_bip_delta)$color <- ifelse(E(g_bip_delta)$weight > 0, "#1b7837", "#762a83")
# # E(g_bip_delta)$width <- pmax(1, abs(E(g_bip_delta)$weight) * 15)
# # 
# # plot(
# #   g_bip_delta,
# #   edge.color = E(g_bip_delta)$color,
# #   edge.width = E(g_bip_delta)$width,
# #   vertex.label.cex = 0.75,
# #   main = "Grafo bipartito Género-Comparación con pesos Delta (|Delta| > 0.1)"
# # )
# # 
# # # Exportar grafo ponderado en formato GraphMLhttp://127.0.0.1:17864/graphics/97806e1e-ba2f-400b-94da-99f10fea5822.png
# # write_graph(
# #   g_bip_delta,
# #   file = paste0(dir, "/RESULTS/delta_pesos_abs01.graphml"),
# #   format = "graphml"
# # )
# # 
# 
# # # ==============================================================================
# # # 11. GRAFO CON ETIQUETAS CV/T54, NODE2VEC Y MODELO PREDICTIVO (T54)
# # # ==============================================================================
# # 
# # library(igraph)
# # library(dplyr)
# # library(tidyr)
# # library(randomForest)
# # 
# # # 1. Preparar matriz de deltas (generos x comparaciones) y conservar taxonomía
# # df_delta_mat <- df_delta
# # df_delta_mat$taxa <- NULL
# # rownames(df_delta_mat) <- make.unique(as.character(tt_table_genus$Genus))
# # 
# # mat_d <- as.matrix(df_delta_mat)
# # storage.mode(mat_d) <- "numeric"
# # mat_d[is.na(mat_d)] <- 0
# # 
# # # Filtrar cambios relevantes (|delta| > 0.05; ajusta este umbral segun tu distribucion)
# # umbral_d <- 0.05
# # mat_d_filt <- mat_d
# # mat_d_filt[abs(mat_d_filt) <= umbral_d] <- 0
# # 
# # # 2. Construir grafo bipartito Genero - Comparacion (CVm1, CVm2, CV1, CV2)
# # g_d <- graph_from_incidence_matrix(mat_d_filt, directed = FALSE, weighted = TRUE)
# # 
# # # Mapear cada comparacion a sus etiquetas de tiempo/tratamiento (T0 y T54)
# # meta_comp <- data.frame(
# #   comp = c("CVm1", "CVm2", "CV1", "CV2"),
# #   muestra_t0 = c("CVm_T0", "CVm_T0", "CV_TO", "CV_TO"),
# #   muestra_t54 = c("CVm_T54", "CsVm_T54", "CsV_T54", "CV_T54"),
# #   grupo_cv = c("CVm", "CVm", "CV", "CV"),
# #   stringsAsFactors = FALSE
# # )
# # 
# # V(g_d)$tipo <- ifelse(V(g_d)$type, "Comparacion", "Genero")
# # V(g_d)$grupo_cv <- ifelse(
# #   V(g_d)$tipo == "Comparacion",
# #   meta_comp$grupo_cv[match(V(g_d)$name, meta_comp$comp)],
# #   "Genero"
# # )
# # V(g_d)$etiqueta_t54 <- ifelse(
# #   V(g_d)$tipo == "Comparacion",
# #   meta_comp$muestra_t54[match(V(g_d)$name, meta_comp$comp)],
# #   NA_character_
# # )
# # 
# # # Conservar delta con signo y magnitud positiva para caminatas aleatorias
# # E(g_d)$delta_signo <- E(g_d)$weight
# # E(g_d)$peso_walk <- abs(E(g_d)$weight)
# # 
# # # Quitar nodos aislados para generar embeddings limpios
# # g_d_conn <- induced_subgraph(g_d, vids = V(g_d)[degree(g_d) > 0])
# # 
# # # 3. Generar embeddings node2vec
# # # Opcion A: si tienes el paquete `node2vec` instalado
# # if (requireNamespace("node2vec", quietly = TRUE)) {
# #   # node2vec espera aristas en data.frame (origen, destino, peso)
# #   ed_df <- igraph::as_data_frame(g_d_conn, what = "edges")[, c("from", "to", "peso_walk")]
# #   emb_raw <- node2vec::node2vecR(
# #     ed_df,
# #     p = 1,
# #     q = 1,
# #     walk_length = 20,
# #     num_walks = 50,
# #     dim = 16
# #   )
# #   emb_df <- as.data.frame(emb_raw)
# #   emb_df$nodo <- rownames(emb_raw)
# # } else {
# #   # Opcion B (fallback en R base + igraph): caminatas aleatorias ponderadas + SVD
# #   set.seed(42)
# #   n_walks <- 40
# #   walk_len <- 15
# #   n_nodes <- vcount(g_d_conn)
# #   co_mat <- matrix(0, nrow = n_nodes, ncol = n_nodes,
# #                    dimnames = list(V(g_d_conn)$name, V(g_d_conn)$name))
# #   
# #   for (v in seq_len(n_nodes)) {
# #     for (w in seq_len(n_walks)) {
# #       rw <- as.integer(random_walk(g_d_conn, start = v, steps = walk_len, weights = E(g_d_conn)$peso_walk))
# #       for (idx in seq_along(rw)) {
# #         a <- rw[idx]
# #         for (win in max(1, idx - 2):min(length(rw), idx + 2)) {
# #           if (idx != win) {
# #             b <- rw[win]
# #             co_mat[a, b] <- co_mat[a, b] + 1
# #           }
# #         }
# #       }
# #     }
# #   }
# #   
# #   k_dim <- min(8, n_nodes - 1)
# #   svd_res <- svd(log1p(co_mat), nu = k_dim, nv = k_dim)
# #   emb_mat <- svd_res$u %*% diag(sqrt(svd_res$d[seq_len(k_dim)]), nrow = k_dim)
# #   rownames(emb_mat) <- rownames(co_mat)
# #   colnames(emb_mat) <- paste0("emb_", seq_len(k_dim))
# #   
# #   emb_df <- as.data.frame(emb_mat)
# #   emb_df$nodo <- rownames(emb_mat)
# # }
# # 
# # # 4. Construir dataset a nivel de GENERO para predecir respuesta a 54 dias (T54)
# # # Ejemplo de etiqueta objetivo: si el genero aumenta claramente (delta > 0.05) en al menos una comparacion a T54
# # umbral_t54 <- 0.05
# # y_t54 <- ifelse(rowSums(mat_d[, c("CVm1", "CVm2", "CV1", "CV2"), drop = FALSE] > umbral_t54) > 0,
# #                 "Aumenta_T54", "No_Aumenta_T54")
# # 
# # # Unir deltas, embeddings de generos y etiqueta objetivo a 54 dias
# # feat_generos <- as.data.frame(mat_d)
# # feat_generos$nodo <- rownames(feat_generos)
# # feat_generos$target_T54 <- factor(y_t54)
# # 
# # df_ml_t54 <- feat_generos %>%
# #   inner_join(emb_df, by = "nodo")
# # 
# # # Filtrar filas completas para el modelo
# # pred_cols <- setdiff(colnames(df_ml_t54), c("nodo", "target_T54"))
# # df_ml_clean <- df_ml_t54[complete.cases(df_ml_t54[, c(pred_cols, "target_T54")]), ]
# # 
# # # 5. Entrenar Random Forest y evaluar con Leave-One-Out (LOOCV) por tamano de muestra
# # set.seed(42)
# # n_obs <- nrow(df_ml_clean)
# # preds_loo <- rep(NA_character_, n_obs)
# # 
# # if (n_obs >= 5 && length(unique(df_ml_clean$target_T54)) == 2) {
# #   for (i in seq_len(n_obs)) {
# #     train_data <- df_ml_clean[-i, c(pred_cols, "target_T54"), drop = FALSE]
# #     test_data  <- df_ml_clean[i, pred_cols, drop = FALSE]
# #     
# #     rf_mod <- randomForest(
# #       x = train_data[, pred_cols, drop = FALSE],
# #       y = train_data$target_T54,
# #       ntree = 200
# #     )
# #     preds_loo[i] <- as.character(predict(rf_mod, newdata = test_data))
# #   }
# #   
# #   acc_loo <- mean(preds_loo == as.character(df_ml_clean$target_T54))
# #   print(paste("Exactitud (LOOCV) prediciendo respuesta a T54:", round(acc_loo, 3)))
# #   print(table(Real = df_ml_clean$target_T54, Predicho = preds_loo))
# # }
# 
# 
