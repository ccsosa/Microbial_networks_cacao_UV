
library(dplyr)
library(tidyr)
library(igraph)
library(scales)

results_dir <- "D:/PROGRAMAS/Dropbox/IRINA/RESULTS"
dir <- "D:/PROGRAMAS/Dropbox/IRINA"
results_dir <- file.path(dir, "RESULTS/STEP_3")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

setwd(results_dir)

# 1. Leer archivos y estandarizar columnas -------------------------------------
gen_df <- read.csv(paste0(dir,"/RESULTS/STEP_1/","COMP_GEN.csv"), stringsAsFactors = FALSE, check.names = FALSE)
enz_df <- read.csv(paste0(dir,"/RESULTS/STEP_1/","COMP_ENZ.csv"), stringsAsFactors = FALSE, check.names = FALSE)

gen_df[, 1] <- NULL
enz_df[, 1] <- NULL
names(gen_df)[1] <- "feature"
names(enz_df)[1] <- "feature"

cond_cols <- setdiff(names(gen_df), "feature")
gen_df[cond_cols] <- lapply(gen_df[cond_cols], as.numeric)
enz_df[cond_cols] <- lapply(enz_df[cond_cols], as.numeric)

# 2. Definir comparaciones y calcular deltas de abundancia relativa ------------
comparisons <- list(
  CVm1 = c("CVm_T54", "CVm_T0"),
  CVm2 = c("CsVm_T54", "CVm_T0"),
  CV1  = c("CsV_T54", "CV_TO"),
  CV2  = c("CV_T54", "CV_TO")
)

calc_long_delta <- function(df, comps, feat_type) {
  out <- sapply(names(comps), function(nm) {
    df[[comps[[nm]][1]]] - df[[comps[[nm]][2]]]
  })
  out <- as.data.frame(out, stringsAsFactors = FALSE)
  out$feature <- df$feature
  out$feature_type <- feat_type
  
  out %>%
    pivot_longer(
      cols = names(comps),
      names_to = "treatment",
      values_to = "delta_rel"
    ) %>%
    filter(!is.na(delta_rel), delta_rel != 0)
}

gen_long <- calc_long_delta(gen_df, comparisons, "genus")
enz_long <- calc_long_delta(enz_df, comparisons, "Enzyme")

# 3. Construir pares género-enzima por tratamiento usando umbral de delta ------
# Opción A: por cuantil de |delta_rel| dentro de cada tratamiento (ej. 0.90 = top 10% de magnitud)
# Opción B: umbral numérico fijo en abundancia relativa (ej. 0.01 = 1%)
usar_cuantil <- TRUE
prob_cutoff  <- 0.99
min_abs_del  <- 0.001

edges_fe <- bind_rows(lapply(names(comparisons), function(trt) {
  g_sub <- gen_long[gen_long$treatment == trt, , drop = FALSE]
  e_sub <- enz_long[enz_long$treatment == trt, , drop = FALSE]
  if (nrow(g_sub) == 0 || nrow(e_sub) == 0) return(NULL)
  
  if (usar_cuantil) {
    thr_gen <- quantile(abs(g_sub$delta_rel), probs = prob_cutoff, na.rm = TRUE)
    thr_enz <- quantile(abs(e_sub$delta_rel), probs = prob_cutoff, na.rm = TRUE)
  } else {
    thr_gen <- min_abs_del
    thr_enz <- min_abs_del
  }
  
  g_sub <- g_sub[abs(g_sub$delta_rel) >= thr_gen, , drop = FALSE]
  e_sub <- e_sub[abs(e_sub$delta_rel) >= thr_enz, , drop = FALSE]
  if (nrow(g_sub) == 0 || nrow(e_sub) == 0) return(NULL)
  
  grid_idx <- expand.grid(g_i = seq_len(nrow(g_sub)), e_i = seq_len(nrow(e_sub)))
  d_gen <- g_sub$delta_rel[grid_idx$g_i]
  d_enz <- e_sub$delta_rel[grid_idx$e_i]
  
  pat <- ifelse(d_gen > 0 & d_enz > 0, "gen_up_enz_up",
                ifelse(d_gen < 0 & d_enz > 0, "gen_down_enz_up",
                       ifelse(d_gen > 0 & d_enz < 0, "gen_up_enz_down", "gen_down_enz_down")))
  
  # Reglas incluidas: ambos suben, o uno baja y el otro sube
  keep <- pat %in% c("gen_up_enz_up", "gen_down_enz_up", "gen_up_enz_down")
  if (!any(keep)) return(NULL)
  
  data.frame(
    from          = g_sub$feature[grid_idx$g_i[keep]],
    to            = e_sub$feature[grid_idx$e_i[keep]],
    treatment     = trt,
    pattern       = pat[keep],
    delta_rel_gen = d_gen[keep],
    delta_rel_enz = d_enz[keep],
    w_abs         = (abs(d_gen[keep]) + abs(d_enz[keep])) / 2,
    w_signed      = d_gen[keep] * d_enz[keep],
    stringsAsFactors = FALSE
  )
}))

# 4. Construir nodos (solo géneros y enzimas) y crear el grafo ----------------
nodes_fe <- bind_rows(
  distinct(edges_fe, name = from) %>% mutate(feature_type = "genus"),
  distinct(edges_fe, name = to)   %>% mutate(feature_type = "Enzyme")
) %>%
  distinct(name, .keep_all = TRUE)

g_fe <- graph_from_data_frame(
  d = edges_fe,
  directed = FALSE,
  vertices = nodes_fe
)

summary(g_fe)
igraph::edge_density(g_fe)
igraph::diameter(g_fe)
igraph::betweenness(g_fe)
igraph::closeness(g_fe)

# Obtener nombres de nodos (si no tienen atributo 'name', usa su índice numérico)
nodos <- if (!is.null(igraph::V(g_fe)$name)) igraph::V(g_fe)$name else as.character(igraph::V(g_fe))

# Crear tabla con nodo y ambas métricas
df_centralidad <- data.frame(
  nodo = nodos,
  betweenness = igraph::betweenness(g_fe),
  closeness = igraph::closeness(g_fe),
  row.names = NULL
)

# Exportar a CSV
write.csv(df_centralidad, file = "centralidad_g_fe.csv", row.names = FALSE)

# 5. Exportar tablas y grafo ---------------------------------------------------
write.csv(edges_fe, file.path(results_dir, "edges_gen_enz_trt.csv"), row.names = FALSE)
write.csv(nodes_fe, file.path(results_dir, "nodes_gen_enz_trt.csv"), row.names = FALSE)
write_graph(g_fe, file = file.path(results_dir, "grafo_gen_enz_trt.graphml"), format = "graphml")

# 6. Detección de comunidades (Louvain ponderado por magnitud de delta) --------
set.seed(42)
com_louvain <- cluster_louvain(g_fe, weights = E(g_fe)$w_abs)
mod_louvain <- round(modularity(g_fe, membership(com_louvain), weights = E(g_fe)$w_abs), 4)

message("Red género-enzima | Modularidad Louvain: ", mod_louvain,
        " | Comunidades: ", length(unique(membership(com_louvain))))

nodes_comm <- nodes_fe %>%
  mutate(
    louvain_comm = as.integer(membership(com_louvain)[name]),
    strength     = igraph::strength(g_fe, weights = E(g_fe)$w_abs)[name],
    degree       = igraph::degree(g_fe)[name]
  )

write.csv(nodes_comm, file.path(results_dir, "nodos_comunidades_gen_enz.csv"), row.names = FALSE)

# 7. Visualización de la red (aristas coloreadas por tratamiento) --------------
V(g_fe)$color_plot <- ifelse(V(g_fe)$feature_type == "Enzyme", "#1F78B4", "#6A3D9A")

trt_cols <- c(
  CVm1 = "#D95F02",
  CVm2 = "#1B9E77",
  CV1  = "#7570B3",
  CV2  = "#E7298A"
)
E(g_fe)$color_plot <- trt_cols[E(g_fe)$treatment]

# Etiquetar solo los 30 nodos con mayor fuerza para mantener legibilidad
top_nodes <- nodes_comm %>%
  arrange(desc(strength)) %>%
  # slice_head(n = 30) %>%
  pull(name)

node_labels <- ifelse(V(g_fe)$name %in% top_nodes, V(g_fe)$name, NA)

set.seed(42)
lay_fr <- layout_with_fr(g_fe, weights = E(g_fe)$w_abs, niter = 300, grid = "nogrid")
lay_clean <- layout.norm(lay_fr, xmin = -0.9, xmax = 0.9, ymin = -0.9, ymax = 0.9)

png(
  filename = file.path(results_dir, "red_gen_enz_tratamientos_600dpi.png"),
  width    = 14,
  height   = 9,
  units    = "in",
  res      = 600,
  type     = "cairo"
)

par(mar = c(2, 2, 2, 2))
plot(
  g_fe,
  layout             = lay_clean,
  rescale            = FALSE,
  xlim               = c(-1.15, 1.15),
  ylim               = c(-1.15, 1.15),
  vertex.color       = V(g_fe)$color_plot,
  vertex.shape       = "circle",
  vertex.size        = 2.0,
  vertex.label       = node_labels,
  vertex.label.cex   = 0.55,
  vertex.label.color = "#1A1A1A",
  vertex.label.dist  = 0.4,
  edge.color         = adjustcolor(E(g_fe)$color_plot, alpha.f = 0.45),
  edge.width         = scales::rescale(E(g_fe)$w_abs, to = c(0.3, 2.2)),
  main               = ""
)

legend(
  x       = -1.10,
  y       = 1.10,
  xjust   = 0,
  yjust   = 1,
  legend  = c("Enzyme", "Genus", names(trt_cols)),
  col     = c("#1F78B4", "#6A3D9A", unname(trt_cols)),
  pch     = c(19, 19, rep(NA, length(trt_cols))),
  lwd     = c(NA, NA, rep(2.5, length(trt_cols))),
  pt.cex  = c(1.2, 1.2, rep(NA, length(trt_cols))),
  bg      = adjustcolor("white", alpha.f = 0.9),
  box.col = "grey80",
  cex     = 0.82
)

dev.off()
# 10. Analizar aristas donde género y enzima pertenecen a la MISMA comunidad ----
comm_lookup <- setNames(nodes_comm$louvain_comm, nodes_comm$name)

edges_same_comm <- edges_fe %>%
  mutate(
    comm_gen  = comm_lookup[from],
    comm_enz  = comm_lookup[to],
    same_comm = (comm_gen == comm_enz)
  ) %>%
  filter(same_comm) %>%
  rename(louvain_comm = comm_gen) %>%
  select(-comm_enz, -same_comm)

# Resumen por comunidad, comparación (treatment) y patrón de cambio
resumen_patrones_com_trt <- edges_same_comm %>%
  group_by(louvain_comm, treatment, pattern) %>%
  summarise(
    n_aristas      = n(),
    n_generos      = n_distinct(from),
    n_enzimas      = n_distinct(to),
    mean_delta_gen = round(mean(delta_rel_gen, na.rm = TRUE), 5),
    mean_delta_enz = round(mean(delta_rel_enz, na.rm = TRUE), 5),
    mean_w_abs     = round(mean(w_abs, na.rm = TRUE), 5),
    .groups = "drop"
  ) %>%
  arrange(louvain_comm, treatment, desc(n_aristas))

print(resumen_patrones_com_trt)

# Top pares específicos (género - enzima) por comunidad y comparación
top_pares_com_trt <- edges_same_comm %>%
  arrange(louvain_comm, treatment, desc(w_abs)) %>%
  group_by(louvain_comm, treatment) %>%
  # slice_head(n = 10) %>%
  ungroup()

print(top_pares_com_trt)

# Exportar tablas desglosadas por comparación
write.csv(
  edges_same_comm,
  file.path(results_dir, "aristas_misma_comunidad.csv"),
  row.names = FALSE
)
write.csv(
  resumen_patrones_com_trt,
  file.path(results_dir, "resumen_patrones_comunidad_por_comparacion.csv"),
  row.names = FALSE
)
write.csv(
  top_pares_com_trt,
  file.path(results_dir, "top_pares_comunidad_por_comparacion.csv"),
  row.names = FALSE
)


# Tabla aparte: relación de cada nodo con las comparaciones (treatment)
tabla_nodos_comparaciones <- bind_rows(
  edges_fe %>%
    transmute(
      nodo          = from,
      feature_type  = "genus",
      treatment,
      pattern,
      w_abs
    ),
  edges_fe %>%
    transmute(
      nodo          = to,
      feature_type  = "Enzyme",
      treatment,
      pattern,
      w_abs
    )
) %>%
  left_join(
    nodes_comm %>% select(name, louvain_comm),
    by = c("nodo" = "name")
  ) %>%
  group_by(nodo, feature_type, louvain_comm, treatment) %>%
  summarise(
    n_aristas    = n(),
    strength_trt = sum(w_abs, na.rm = TRUE),
    patrones     = paste(sort(unique(pattern)), collapse = "; "),
    .groups      = "drop"
  ) %>%
  arrange(louvain_comm, nodo, treatment)

# Exportar tabla aparte a CSV
write.csv(
  tabla_nodos_comparaciones,
  file.path(results_dir, "tabla_nodos_por_comparacion.csv"),
  row.names = FALSE
)

####################3
# Tabla independiente de nodos y comparaciones ---------------------------------
nodos_comp_resumen <- bind_rows(
  edges_fe %>%
    transmute(nodo = from, feature_type = "genus", treatment),
  edges_fe %>%
    transmute(nodo = to, feature_type = "Enzyme", treatment)
) %>%
  distinct(nodo, feature_type, treatment) %>%
  left_join(
    nodes_comm %>% select(name, louvain_comm),
    by = c("nodo" = "name")
  ) %>%
  group_by(nodo, feature_type, louvain_comm) %>%
  summarise(
    treatment = paste(sort(unique(treatment)), collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(louvain_comm, feature_type, nodo)

write.csv(
  nodos_comp_resumen,
  file = file.path(results_dir, "resumen_nodos_comparaciones.csv"),
  row.names = FALSE
)
################################################################################
# Tabla independiente en formato ancho: 1 si el nodo aparece en la comparación, 0 si no
nodos_comp_binaria <- bind_rows(
  edges_fe %>%
    transmute(nodo = from, feature_type = "genus", treatment),
  edges_fe %>%
    transmute(nodo = to, feature_type = "Enzyme", treatment)
) %>%
  distinct(nodo, feature_type, treatment) %>%
  left_join(
    nodes_comm %>% select(name, louvain_comm),
    by = c("nodo" = "name")
  ) %>%
  mutate(presente = 1L) %>%
  pivot_wider(
    id_cols     = c(nodo, feature_type, louvain_comm),
    names_from  = treatment,
    values_from = presente,
    values_fill = 0L
  ) %>%
  arrange(louvain_comm, feature_type, nodo)

write.csv(
  nodos_comp_binaria,
  file = file.path(results_dir, "nodos_comparaciones_binaria.csv"),
  row.names = FALSE
)
# Conteo de 1s por comparación (treatment), agrupado por comunidad y tipo de nodo
conteo_1s_comp <- nodos_comp_binaria %>%
  group_by(louvain_comm, feature_type) %>%
  summarise(
    across(any_of(c("CVm1", "CVm2", "CV1", "CV2")), ~ sum(.x == 1L, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  arrange(louvain_comm, feature_type)

write.csv(
  conteo_1s_comp,
  file = file.path(results_dir, "conteo_1s_comunidades_comparaciones.csv"),
  row.names = FALSE
)


edges_same_comm %>%
  group_by(louvain_comm, pattern) %>%
  summarise(n_aristas = n(),
            n_generos = n_distinct(from),
            n_enzimas = n_distinct(to), .groups = "drop")
save.image(paste0(results_dir,"/STEP3.RData"))
