# =============================================================================
# SCRIPT 4d - Graficos de rutas KEGG (NIVEL DE GEN)
# -----------------------------------------------------------------------------
# Usa tablas ya generadas por el Script 5 (sensibilidad):
#   sensibilidad/ORA_significativo_agrupado_con_PPR.csv   (o _sin_PPR)
#   enriquecimiento/GSEA_completo.csv                      (opcional)
# Genera (carpeta anotacion/enriquecimiento/KEGG_graficos):
#   1. Plot_KEGG_dotplot_<contraste>.png   dotplot ORA, paneles UP / DOWN
#   2. Plot_KEGG_resumen_por_contraste.png + tabla CSV: n. de rutas significativas
#   3. Plot_KEGG_GSEA_NES_<contraste>.png  barras de NES (si existe GSEA_completo.csv)
# USO EN RSTUDIO: abrir y pulsar "Source".
# =============================================================================

base           <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_enr    <- file.path(carpeta_salida, "anotacion", "enriquecimiento")
carpeta_sens   <- file.path(carpeta_enr, "sensibilidad")
carpeta_kegg   <- file.path(carpeta_enr, "KEGG_graficos")
dir.create(carpeta_kegg, showWarnings = FALSE, recursive = TRUE)

# ---- Opciones ----
base_kegg  <- "KEGG_tcc"   # "KEGG_tcc" (rutas de Theobroma cacao, con nombre) o "KEGG_eggNOG" (etiquetas ko#####)
version_ppr <- "con"       # "con" = ORA con todos los genes; "sin" = ORA sin genes PPR
n_rutas    <- 15           # rutas mostradas por panel (las de menor p ajustado)
alfa       <- 0.05
contrastes_graficar <- NULL   # NULL = todos los que tengan rutas significativas
ancho_etiqueta <- 45

library(ggplot2)
envolver <- function(x, w) vapply(strwrap(x, width = w, simplify = FALSE), paste, character(1), collapse = "\n")
limpiar_ruta <- function(desc, id) {
  r <- sub(" - Theobroma cacao.*$", "", desc)
  r[is.na(r) | !nzchar(r)] <- id[is.na(r) | !nzchar(r)]
  envolver(r, ancho_etiqueta)
}

# ---- 1. ORA: dotplots por contraste ----
f_ora <- file.path(carpeta_sens, sprintf("ORA_significativo_agrupado_%s_PPR.csv", version_ppr))
if (!file.exists(f_ora)) stop("No encuentro ", f_ora, ": corre antes el Script 5.")
ora <- read.csv(f_ora, stringsAsFactors = FALSE)
cat("Bases presentes en el ORA:\n"); print(table(ora$base))
kg <- ora[ora$base == base_kegg, ]
if (!nrow(kg)) stop("No hay filas con base = '", base_kegg, "'. Bases disponibles: ",
                    paste(unique(ora$base), collapse = ", "))
kg$ruta <- limpiar_ruta(kg$Description, kg$ID)
kg$GeneRatioNum <- vapply(strsplit(kg$GeneRatio, "/", fixed = TRUE),
                          function(v) as.numeric(v[1]) / as.numeric(v[2]), numeric(1))
kg$direccion <- factor(kg$direccion, levels = c("UP", "DOWN"))

cts <- if (is.null(contrastes_graficar)) sort(unique(kg$contraste)) else contrastes_graficar
for (cn in cts) {
  d <- kg[kg$contraste == cn, ]
  if (!nrow(d)) { message("Sin rutas significativas: ", cn); next }
  d <- do.call(rbind, lapply(split(d, d$direccion, drop = TRUE),
                             function(x) head(x[order(x$p.adjust), ], n_rutas)))
  d$ruta <- factor(d$ruta, levels = unique(d$ruta[order(d$GeneRatioNum)]))
  p <- ggplot(d, aes(GeneRatioNum, ruta, size = Count, colour = p.adjust)) +
    geom_point() +
    facet_grid(direccion ~ ., scales = "free_y", space = "free_y") +
    scale_colour_gradient(low = "#C0392B", high = "#2C5AA0", name = "p ajustado\n(BH)") +
    scale_size_continuous(name = "N\u00ba de DEGs", range = c(2.5, 8)) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.12))) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), axis.text.y = element_text(lineheight = 0.85)) +
    labs(title = paste("Rutas KEGG enriquecidas (ORA) -", cn),
         subtitle = paste0(base_kegg, ", ", version_ppr, " PPR; p.adjust < ", alfa),
         x = "GeneRatio (DEGs de la ruta / DEGs anotados)", y = NULL)
  ggsave(file.path(carpeta_kegg, paste0("Plot_KEGG_dotplot_", cn, ".png")), p,
         width = 9, height = max(3.5, 1.5 + 0.42 * nrow(d)), dpi = 300)
}

# ---- 2. Resumen: n. de rutas significativas por contraste y direccion ----
res_n <- aggregate(ID ~ contraste + direccion, data = kg, FUN = function(x) length(unique(x)))
colnames(res_n)[3] <- "n_rutas"
write.csv(res_n, file.path(carpeta_kegg, "resumen_rutas_KEGG_por_contraste.csv"), row.names = FALSE)
cat("\nRutas KEGG significativas por contraste y direccion:\n"); print(res_n, row.names = FALSE)
p_res <- ggplot(res_n, aes(contraste, n_rutas, fill = direccion)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = c(UP = "tomato", DOWN = "steelblue"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme_classic(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top") +
  labs(title = "Rutas KEGG significativas por contraste",
       subtitle = "Los contrastes sin rutas significativas no aparecen en la tabla del ORA",
       x = NULL, y = paste0("N\u00famero de rutas (p.adjust < ", alfa, ")"))
ggsave(file.path(carpeta_kegg, "Plot_KEGG_resumen_por_contraste.png"), p_res,
       width = max(7, 0.8 * length(unique(res_n$contraste)) + 3), height = 5.5, dpi = 300)

# ---- 3. GSEA: barras de NES por contraste (opcional) ----
f_gsea <- file.path(carpeta_enr, "GSEA_completo.csv")
if (file.exists(f_gsea)) {
  gs <- read.csv(f_gsea, stringsAsFactors = FALSE)
  gs <- gs[gs$base == base_kegg & gs$p.adjust < alfa, ]
  if (nrow(gs)) {
    gs$ruta <- limpiar_ruta(gs$Description, gs$ID)
    gs$signo <- factor(ifelse(gs$NES > 0, "NES > 0", "NES < 0"), levels = c("NES > 0", "NES < 0"))
    for (cn in intersect(cts, unique(gs$contraste)) ) {
      g <- gs[gs$contraste == cn, ]
      g <- head(g[order(-abs(g$NES)), ], n_rutas)
      g$ruta <- factor(g$ruta, levels = g$ruta[order(g$NES)])
      p <- ggplot(g, aes(NES, ruta, fill = signo)) + geom_col() +
        scale_fill_manual(values = c("NES > 0" = "firebrick", "NES < 0" = "steelblue"), name = NULL, drop = FALSE) +
        theme_bw(base_size = 10) + theme(legend.position = "top") +
        labs(title = paste("Rutas KEGG (GSEA) -", cn),
             subtitle = paste0(base_kegg, "; p.adjust < ", alfa), x = "NES", y = NULL)
      ggsave(file.path(carpeta_kegg, paste0("Plot_KEGG_GSEA_NES_", cn, ".png")), p,
             width = 9, height = max(3.5, 1.5 + 0.35 * nrow(g)), dpi = 300)
    }
  } else message("GSEA: sin rutas significativas para ", base_kegg)
} else message("No hay GSEA_completo.csv: se omiten las barras de NES.")

cat("\nListo. Figuras en: ", carpeta_kegg, "\n", sep = "")
