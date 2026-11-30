# =============================================================================
# SCRIPT 4c (v2) - Dos figuras de terminos GO significativos por dominio (BP/MF/CC)
# -----------------------------------------------------------------------------
#   Figura 1: contrastes respecto al Control
#   Figura 2: contrastes del Combinado respecto a P. palmivora y a Trichoderma
# Para cada figura genera: grafico (PNG + PDF), tabla (CSV) y figura combinada
# grafico + tabla (PNG, si esta instalado gridExtra).
#
# Entradas (anotacion/enriquecimiento/topGO, generadas por el Script 4b):
#   topGO_consolidado_todos.csv, topGO_resumen.csv
# USO EN RSTUDIO: abrir y pulsar "Source".
# =============================================================================

base           <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_tg     <- file.path(carpeta_salida, "anotacion", "enriquecimiento", "topGO")

# "unicos"        = cada termino GO cuenta una vez por contraste y dominio (UP y DOWN juntos)
# "por_direccion" = UP y DOWN se cuentan por separado y se suman
modo_conteo <- "unicos"

# ---- Definicion de las dos figuras (orden = orden de las barras) ----
# Si en tus datos la especie de Trichoderma esta definida, cambia "Trichoderma" por el nombre.
fig_control <- c(
  "Ppal_24h_vs_Control"      = "P. palmivora\n24h",
  "Ppal_48h_vs_Control"      = "P. palmivora\n48h",
  "Tricho_d7_vs_Control"     = "Trichoderma\nd7",
  "Tricho_d8_vs_Control"     = "Trichoderma\nd8",
  "Tricho_d9_vs_Control"     = "Trichoderma\nd9",
  "Combinado_24h_vs_Control" = "Combinado\n24h",
  "Combinado_48h_vs_Control" = "Combinado\n48h"
)
fig_combinado <- c(
  "Combinado_24h_vs_Ppal_24h"  = "Combinado 24h\nvs P. palmivora 24h",
  "Combinado_48h_vs_Ppal_48h"  = "Combinado 48h\nvs P. palmivora 48h",
  "Combinado_24h_vs_Tricho_d8" = "Combinado 24h\nvs Trichoderma d8",
  "Combinado_48h_vs_Tricho_d9" = "Combinado 48h\nvs Trichoderma d9"
)

subtitulo <- "topGO classic, Fisher; universo = genes codificantes con GO; BH sobre todos los t\u00e9rminos evaluados"
nota_poder <- "Barra vac\u00eda = 0 t\u00e9rminos significativos. Con pocos DEGs el ORA tiene poco poder estad\u00edstico (ver columna DEGs con GO)."

# ---- Lectura ----
library(ggplot2)
f_cons <- file.path(carpeta_tg, "topGO_consolidado_todos.csv")
f_res  <- file.path(carpeta_tg, "topGO_resumen.csv")
if (!file.exists(f_res)) stop("No encuentro topGO_resumen.csv: corre antes el Script 4b.")
res  <- read.csv(f_res, stringsAsFactors = FALSE)
cons <- if (file.exists(f_cons)) read.csv(f_cons, stringsAsFactors = FALSE, check.names = FALSE) else NULL

dominios <- c("BP", "MF", "CC")
cols <- if (modo_conteo == "unicos") c("contraste", "ontologia", "GO.ID") else
  c("contraste", "direccion", "ontologia", "GO.ID")
u <- if (!is.null(cons) && nrow(cons)) unique(cons[, cols]) else NULL
cnt_all <- if (!is.null(u)) {
  x <- aggregate(GO.ID ~ contraste + ontologia, data = u, FUN = length); colnames(x)[3] <- "n"; x
} else NULL

# DEGs con GO por contraste (UP + DOWN; es el mismo valor en las tres ontologias)
degs_go <- aggregate(DEGs_en_universo ~ contraste, data = res[res$ontologia == "BP", ], FUN = sum)

# ---- Funcion que arma una figura ----
hacer_figura <- function(etiq, titulo, prefijo, caption = NULL) {
  cts <- names(etiq)
  faltan <- setdiff(cts, unique(res$contraste))
  if (length(faltan)) { warning("Contrastes no encontrados (se omiten): ", paste(faltan, collapse = ", "))
                        cts <- setdiff(cts, faltan); etiq <- etiq[cts] }

  rej <- expand.grid(contraste = cts, ontologia = dominios, stringsAsFactors = FALSE)
  rej$n <- 0L
  if (!is.null(cnt_all)) {
    k <- match(paste(rej$contraste, rej$ontologia), paste(cnt_all$contraste, cnt_all$ontologia))
    rej$n[!is.na(k)] <- cnt_all$n[k[!is.na(k)]]
  }
  rej$etiqueta  <- factor(etiq[rej$contraste], levels = unique(unname(etiq)))
  rej$ontologia <- factor(rej$ontologia, levels = dominios)

  # Tabla
  mm <- as.data.frame.matrix(xtabs(n ~ contraste + ontologia, data = rej))
  tabla <- data.frame(contraste = cts, mm[cts, dominios], row.names = NULL)
  tabla$Total <- rowSums(tabla[, dominios])
  tabla$DEGs_con_GO <- degs_go$DEGs_en_universo[match(cts, degs_go$contraste)]
  write.csv(tabla, file.path(carpeta_tg, paste0("tabla_GO_", prefijo, ".csv")), row.names = FALSE)
  cat("\n==", prefijo, "==\n"); print(tabla, row.names = FALSE)

  # Grafico
  tot <- aggregate(n ~ etiqueta, data = rej, FUN = sum)
  p <- ggplot(rej, aes(etiqueta, n, fill = ontologia)) +
    geom_col(width = 0.75) +
    geom_text(data = tot, aes(etiqueta, n, label = n), inherit.aes = FALSE, vjust = -0.5, size = 3) +
    scale_fill_manual(values = c(BP = "#4472C4", MF = "#ED7D31", CC = "#70AD47"),
                      labels = c("Proceso biol\u00f3gico (BP)", "Funci\u00f3n molecular (MF)",
                                 "Componente celular (CC)")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.12))) +
    theme_classic(base_size = 10) +
    theme(legend.position = "top", legend.title = element_blank(),
          plot.caption = element_text(hjust = 0, size = 8)) +
    labs(title = titulo, subtitle = subtitulo, caption = caption, x = NULL,
         y = "N\u00famero de t\u00e9rminos GO significativos (p.adjust < 0.05)")
  ancho <- max(7, 1.2 * length(cts) + 2.5)
  ggsave(file.path(carpeta_tg, paste0("Plot_GO_", prefijo, ".png")), p, width = ancho, height = 5.5, dpi = 300)
  ggsave(file.path(carpeta_tg, paste0("Plot_GO_", prefijo, ".pdf")), p, width = ancho, height = 5.5)

  # Figura combinada grafico + tabla
  if (requireNamespace("gridExtra", quietly = TRUE)) {
    tb <- tabla; tb$contraste <- gsub("\n", " ", unname(etiq[tb$contraste]))
    colnames(tb) <- c("Comparaci\u00f3n", dominios, "Total", "DEGs con GO")
    tg <- gridExtra::tableGrob(tb, rows = NULL, theme = gridExtra::ttheme_minimal(base_size = 9))
    alto_t <- 0.3 * (nrow(tb) + 1)
    png(file.path(carpeta_tg, paste0("Figura_GO_", prefijo, "_grafico_y_tabla.png")),
        width = ancho, height = 5.5 + alto_t, units = "in", res = 300)
    gridExtra::grid.arrange(p, tg, ncol = 1, heights = c(5.5, alto_t))
    dev.off()
  }
  invisible(tabla)
}

# ---- Ejecutar las dos figuras ----
hacer_figura(fig_control,
             "T\u00e9rminos GO enriquecidos respecto al Control",
             "vs_Control", caption = nota_poder)
hacer_figura(fig_combinado,
             "T\u00e9rminos GO enriquecidos: Combinado vs P. palmivora y vs Trichoderma",
             "Combinado_vs_Ppal_Tricho", caption = nota_poder)

cat("\nListo. Archivos en: ", carpeta_tg, "\n", sep = "")
