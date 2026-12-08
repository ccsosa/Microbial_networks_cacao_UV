library(dplyr)
library(tidyr)
library(igraph)
library(scales)

results_dir <- "D:/PROGRAMAS/Dropbox/IRINA/RESULTS"
dir <- "D:/PROGRAMAS/Dropbox/IRINA"
results_dir <- file.path(dir, "RESULTS/STEP_2")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)


setwd(results_dir)

# 1. Leer archivos y estandarizar columnas -------------------------------------
gen_df <- read.csv(paste0(dir,"/RESULTS/STEP_1/","COMP_GEN.csv"), stringsAsFactors = FALSE, check.names = FALSE)
enz_df <- read.csv(paste0(dir,"/RESULTS/STEP_1/","COMP_ENZ.csv"), stringsAsFactors = FALSE, check.names = FALSE)

gen_df[, 1] <- NULL
enz_df[, 1] <- NULL
names(gen_df)[1] <- "V1"
names(enz_df)[1] <- "V1"

cond_cols <- setdiff(names(gen_df), "V1")
gen_df[cond_cols] <- lapply(gen_df[cond_cols], as.numeric)
enz_df[cond_cols] <- lapply(enz_df[cond_cols], as.numeric)

# 2. Calcular deltas por comparación ------------------------------------------
# Verifica que "CV_TO" exista tal cual en los nombres de columna (letra O vs. cero 0)
comparisons <- list(
  CVm1 = c("CVm_T54", "CVm_T0"),
  CVm2 = c("CsVm_T54", "CVm_T0"),
  CV1  = c("CsV_T54", "CV_TO"),
  CV2  = c("CV_T54", "CV_TO")
)

calcular_deltas <- function(df, comps) {
  out <- data.frame(
    matrix(nrow = nrow(df), ncol = length(comps)),
    row.names = df$V1,
    stringsAsFactors = FALSE
  )
  colnames(out) <- names(comps)
  for (i in seq_along(comps)) {
    out[, i] <- df[[comps[[i]][1]]] - df[[comps[[i]][2]]]
  }
  out[rowSums(abs(out), na.rm = TRUE) > 0, , drop = FALSE]
}

gen_df_new <- calcular_deltas(gen_df, comparisons)
enz_df_new <- calcular_deltas(enz_df, comparisons)

treatments <- names(comparisons)

# 3. Construir aristas filtrando el percentil 90 (top 10%) de |w| por comparación
construir_aristas <- function(df_delta, feature_label, source_label, trts, prob_cutoff = 0.90) {
  bind_rows(lapply(trts, function(trt) {
    idx <- which(df_delta[[trt]] > 0)
    if (length(idx) == 0) return(NULL)
    
    w_vals <- df_delta[[trt]][idx]
    p_cut  <- quantile(abs(w_vals), probs = prob_cutoff, na.rm = TRUE)
    keep   <- which(!is.na(w_vals) & abs(w_vals) >= p_cut)
    if (length(keep) == 0) return(NULL)
    
    data.frame(
      from         = row.names(df_delta)[idx][keep],
      to           = trt,
      w            = w_vals[keep],
      w_abs        = abs(w_vals[keep]),
      feature_type = feature_label,
      source_table = source_label,
      stringsAsFactors = FALSE
    )
  }))
}

enz_edges <- construir_aristas(enz_df_new, "Enzyme", "COMP_ENZ_FILTERED", treatments, prob_cutoff = 0.90)
gen_edges <- construir_aristas(gen_df_new, "genus",  "COMP_GEN_FILTERED", treatments, prob_cutoff = 0.5)
edges     <- bind_rows(enz_edges, gen_edges)

# 4. Construir tabla de nodos --------------------------------------------------
all_enz_nodes <- unique(c(enz_edges$from, enz_edges$to))
enz_nodes <- data.frame(
  name         = all_enz_nodes,
  feature_type = ifelse(all_enz_nodes %in% treatments, "Treatment", "Enzyme"),
  stringsAsFactors = FALSE
)

all_gen_nodes <- unique(c(gen_edges$from, gen_edges$to))
gen_nodes <- data.frame(
  name         = all_gen_nodes,
  feature_type = ifelse(all_gen_nodes %in% treatments, "Treatment", "genus"),
  stringsAsFactors = FALSE
)
gen_nodes <- gen_nodes[gen_nodes$feature_type == "genus", , drop = FALSE]

nodes <- rbind(enz_nodes, gen_nodes)

# 5. Crear grafo en igraph, simplificar y extraer tablas -----------------------
g <- graph_from_data_frame(
  d = edges,
  directed = TRUE,
  vertices = nodes
)

g_simp <- igraph::simplify(
  g,
  remove.multiple = TRUE,
  remove.loops    = TRUE,
  edge.attr.comb  = list(
    w            = "sum",
    w_abs        = "sum",
    feature_type = "first",
    source_table = "first"
  )
)
summary(g_simp)

edges_simp <- igraph::as_data_frame(g_simp, what = "edges")
nodes_simp <- igraph::as_data_frame(g_simp, what = "vertices")

# 6. Exportar tablas y grafo ---------------------------------------------------
write.csv(edges_simp, file.path(results_dir, "edges_simplificado_P90.csv"), row.names = FALSE)
write.csv(nodes_simp, file.path(results_dir, "nodes_simplificado_P90.csv"), row.names = FALSE)
write_graph(g_simp, file = file.path(results_dir, "grafo_simplificado_P90.graphml"), format = "graphml")

# 7. Plot de g_simp ------------------------------------------------------------
is_trt <- V(g_simp)$name %in% treatments

V(g_simp)$tipo_plot <- ifelse(
  is_trt,
  "Comparison",
  ifelse(V(g_simp)$feature_type == "Enzyme", "Enzyme", "genus")
)

V(g_simp)$color_plot <- dplyr::case_when(
  V(g_simp)$tipo_plot == "Comparison" ~ "#D95F02",
  V(g_simp)$tipo_plot == "Enzyme"     ~ "#1F78B4",
  TRUE                                ~ "#6A3D9A"
)

V(g_simp)$shape_plot <- ifelse(is_trt, "square", "circle")

E(g_simp)$color_plot <- ifelse(E(g_simp)$w >= 0, "#1b7837", "#762a83")
E(g_simp)$width_plot <- scales::rescale(E(g_simp)$w_abs, to = c(0.6, 3.0))

feat_strength <- igraph::strength(g_simp, mode = "all", weights = E(g_simp)$w_abs)
feat_names    <- V(g_simp)$name[!is_trt]
top_labels    <- names(sort(feat_strength[feat_names], decreasing = TRUE))[seq_len(min(30, length(feat_names)))]

node_labels <- ifelse(
  is_trt,
  NA,
  ifelse(V(g_simp)$name %in% top_labels, V(g_simp)$name, NA)
)

set.seed(42)
lay_fr <- igraph::layout_with_fr(
  g_simp,
  weights = E(g_simp)$w_abs,
  niter   = 300,
  grid    = "nogrid"
)
lay_clean <- igraph::layout.norm(lay_fr, xmin = -0.85, xmax = 0.85, ymin = -0.85, ymax = 0.85)

png(
  filename = file.path(results_dir, "red_P90_separada_600dpi.png"),
  width    = 14,
  height   = 9,
  units    = "in",
  res      = 600,
  type     = "cairo"
)

par(mar = c(2, 2, 2, 2))
plot(
  g_simp,
  layout             = lay_clean,
  rescale            = FALSE,
  xlim               = c(-1.15, 1.15),
  ylim               = c(-1.15, 1.15),
  vertex.color       = V(g_simp)$color_plot,
  vertex.shape       = V(g_simp)$shape_plot,
  vertex.size        = ifelse(is_trt, 4.2, 1.6),
  vertex.label       = node_labels,
  vertex.label.cex   = 0.55,
  vertex.label.color = "#1A1A1A",
  vertex.label.dist  = 0.45,
  edge.color         = adjustcolor(E(g_simp)$color_plot, alpha.f = 0.45),
  edge.width         = scales::rescale(E(g_simp)$w_abs, to = c(0.3, 2.2)),
  edge.arrow.size    = 0.2,
  edge.arrow.width   = 0.7,
  main               = ""
)

offsets_x <- c(-0.10, 0.10, -0.10, 0.10)
offsets_y <- c(0.09, 0.09, -0.09, -0.09)
trt_idx   <- which(is_trt)

for (k in seq_along(trt_idx)) {
  idx      <- trt_idx[k]
  ox       <- offsets_x[(k - 1) %% length(offsets_x) + 1]
  oy       <- offsets_y[(k - 1) %% length(offsets_y) + 1]
  x_pos    <- lay_clean[idx, 1] + ox
  y_pos    <- lay_clean[idx, 2] + oy
  txt_show <- V(g_simp)$name[idx]
  
  w_box <- max(nchar(txt_show), 4) * 0.015
  h_box <- 0.038
  
  rect(
    x_pos - w_box, y_pos - h_box,
    x_pos + w_box, y_pos + h_box,
    col    = adjustcolor("white", alpha.f = 0.94),
    border = "#D95F02",
    lwd    = 0.9
  )
  text(x_pos, y_pos, labels = txt_show, cex = 0.75, font = 2, col = "#111111")
}

legend(
  x       = -1.10,
  y       = 1.10,
  xjust   = 0,
  yjust   = 1,
  legend  = c("Delta positivo (w > 0)", "Comparison", "Enzyme", "Genus"),
  col     = c("#1b7837", "#D95F02", "#1F78B4", "#6A3D9A"),
  pch     = c(NA, 15, 19, 19),
  lwd     = c(2.5, NA, NA, NA),
  pt.cex  = c(NA, 1.5, 1.2, 1.2),
  bg      = adjustcolor("white", alpha.f = 0.9),
  box.col = "grey80",
  cex     = 0.82
)

dev.off()


set.seed(42)
g_undirected <- as_undirected(
  g_simp,
  mode = "collapse",
  edge.attr.comb = list(w = "sum", w_abs = "sum", feature_type = "first", source_table = "first")
)



# ==============================================================================
# 6. CAMBIOS COMPOSICIONALES (DELTA: T54 - T0) POR COMPARACION
# ==============================================================================
enz_df_comp_table <- enz_df
row.names(enz_df_comp_table) <- enz_df_comp_table$V1

comparisons <- list(
  CVm1 = c("CVm_T54", "CVm_T0"),
  CVm2 = c("CsVm_T54", "CVm_T0"),
  CV1  = c("CsV_T54", "CV_TO"),
  CV2  = c("CV_T54", "CV_TO")
)

# Calcular diferencia de abundancia relativa (T54 - T0) para proteínas
x <- as.data.frame(
  sapply(comparisons, function(pair) {
    enz_df_comp_table[[pair[1]]] - enz_df_comp_table[[pair[2]]]
  }),
  row.names = rownames(enz_df_comp_table)
)

df_delta <- cbind(
  data.frame(proteina_raw = rownames(x), stringsAsFactors = FALSE),
  x
)

# Convertir a formato largo y asignar etiqueta única por fila
df_long <- df_delta %>%
  mutate(proteina = make.unique(proteina_raw)) %>%
  select(proteina, all_of(names(comparisons))) %>%
  pivot_longer(
    cols = all_of(names(comparisons)),
    names_to = "comparacion",
    values_to = "delta"
  ) %>%
  mutate(
    comparacion = factor(comparacion, levels = names(comparisons)),
    comparacion_long_name = dplyr::recode(
      as.character(comparacion),
      "CVm1" = "CVm_T54 - CVm_T0",
      "CVm2" = "CsVm_T54 - CVm_T0",
      "CV1"  = "CsV_T54 - CV_TO",
      "CV2"  = "CV_T54 - CV_TO"
    )
  )

write.csv(df_long, file.path(results_dir, "delta_proteinas.csv"), row.names = FALSE)

# Seleccionar las top 30 proteínas con mayor magnitud absoluta de cambio
top_proteinas <- df_long %>%
  group_by(proteina) %>%
  summarise(max_abs_delta = max(abs(delta), na.rm = TRUE), .groups = "drop") %>%
  slice_max(order_by = max_abs_delta, n = 30)

# Limpiar/truncar etiquetas largas para no quitar ancho a las barras
df_plot <- df_long %>%
  semi_join(top_proteinas, by = "proteina") %>%
  mutate(
    proteina_label = stringr::str_trunc(proteina, width = 42, side = "right"),
    direccion      = ifelse(delta >= 0, "T54>T0", "T54<T0"),
    y_orden        = tidytext::reorder_within(proteina_label, delta, comparacion_long_name)
  )
write.csv(df_plot, file.path(results_dir, "delta_proteinas_top30.csv"), row.names = FALSE)

  p <- ggplot(df_plot, aes(x = delta, y = y_orden, fill = direccion)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.72) +
  tidytext::scale_y_reordered() +
  facet_wrap(~ comparacion_long_name, ncol = 2, scales = "free_y") +
  scale_fill_manual(
    values = c("T54>T0" = "#1b7837", "T54<T0" = "#762a83")
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Delta (T54 - T0)",
    y = NULL,
    fill = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey92"),
    strip.text = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 8.5),
    axis.text.x = element_text(size = 8.5),
    panel.spacing.x = unit(1.2, "lines"),
    panel.spacing.y = unit(1.0, "lines")
  )

print(p)

ggsave(
  filename = file.path(results_dir, "Delta_top_Proteinas.png"),
  plot = p,
  dpi = 600,
  height = 12,
  width = 16,
  units = "in"
)
