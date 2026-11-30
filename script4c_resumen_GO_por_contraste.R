# =============================================================================
# SCRIPT 4c - Resumen de terminos GO significativos por contraste y dominio
# -----------------------------------------------------------------------------
# Toma los resultados del Script 4b (topGO v4, NIVEL DE GEN) y genera:
#   - Tabla BP / MF / CC por contraste (CSV)
#   - Grafico de barras apiladas con el total sobre cada barra (PNG y PDF)
#   - Figura combinada grafico + tabla (PNG), si esta instalado gridExtra
#
# Entradas (carpeta anotacion/enriquecimiento/topGO):
#   topGO_consolidado_todos.csv  (terminos significativos)
#   topGO_resumen.csv            (todas las combinaciones evaluadas, incluso con 0)
# USO EN RSTUDIO: abrir y pulsar "Source". Correr antes el Script 4b.
# =============================================================================

base           <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_tg     <- file.path(carpeta_salida, "anotacion", "enriquecimiento", "topGO")

# ---- Opciones ----
# "unicos"        = cada termino GO se cuenta una vez por contraste y dominio,
#                   aunque salga en UP y en DOWN
# "por_direccion" = UP y DOWN se cuentan por separado y se suman
modo_conteo <- "unicos"

# Etiquetas para el eje x. Ajusta los nombres a los de tus contrastes
# (se imprimen al correr el script). Los que no definas quedan con su nombre original.
etiquetas <- c(
  # "Ppal_24h_vs_Control" = "P. palmivora\n24h",
  # "Ppal_48h_vs_Control" = "P. palmivora\n48h"
)
# Orden de los contrastes en el grafico (vacio = orden alfabetico)
orden_contrastes <- character()

titulo <- paste0("T\u00e9rminos GO enriquecidos por contraste y dominio\n",
                 "(topGO classic, Fisher; universo = genes codificantes con GO; ",
                 "BH sobre todos los t\u00e9rminos evaluados)")

# ---- Lectura ----
f_cons <- file.path(carpeta_tg, "topGO_consolidado_todos.csv")
f_res  <- file.path(carpeta_tg, "topGO_resumen.csv")
if (!file.exists(f_res)) stop("No encuentro topGO_resumen.csv: corre antes el Script 4b.")
res <- read.csv(f_res, stringsAsFactors = FALSE)
cons <- if (file.exists(f_cons)) read.csv(f_cons, stringsAsFactors = FALSE, check.names = FALSE) else NULL

contrastes <- sort(unique(res$contraste))
if (length(orden_contrastes)) contrastes <- orden_contrastes[orden_contrastes %in% contrastes]
cat("Contrastes encontrados:\n"); print(contrastes)

dominios <- c("BP", "MF", "CC")
rejilla  <- expand.grid(contraste = contrastes, ontologia = dominios, stringsAsFactors = FALSE)

# ---- Conteo ----
if (is.null(cons) || !nrow(cons)) {
  rejilla$n <- 0L
} else {
  cols <- if (modo_conteo == "unicos") c("contraste", "ontologia", "GO.ID") else
    c("contraste", "direccion", "ontologia", "GO.ID")
  u <- unique(cons[, cols])
  cnt <- aggregate(GO.ID ~ contraste + ontologia, data = u, FUN = length)
  colnames(cnt)[3] <- "n"
  rejilla <- merge(rejilla, cnt, by = c("contraste", "ontologia"), all.x = TRUE)
  rejilla$n[is.na(rejilla$n)] <- 0L
}

etq <- function(x) {
  out <- x
  m <- match(x, names(etiquetas))          # funciona tambien si etiquetas esta vacio (NULL)
  out[!is.na(m)] <- unname(etiquetas)[m[!is.na(m)]]
  out
}
rejilla$etiqueta  <- factor(etq(rejilla$contraste), levels = unique(etq(contrastes)))
rejilla$ontologia <- factor(rejilla$ontologia, levels = dominios)

# ---- Tabla ----
tabla <- reshape(rejilla[, c("contraste", "ontologia", "n")], idvar = "contraste",
                 timevar = "ontologia", direction = "wide")
colnames(tabla) <- sub("^n\\.", "", colnames(tabla))
tabla <- tabla[match(contrastes, tabla$contraste), c("contraste", dominios)]
tabla$Total <- rowSums(tabla[, dominios])
write.csv(tabla, file.path(carpeta_tg, "resumen_terminos_GO_por_contraste.csv"), row.names = FALSE)
print(tabla, row.names = FALSE)

# ---- Grafico ----
library(ggplot2)
tot <- aggregate(n ~ etiqueta, data = rejilla, FUN = sum)
p <- ggplot(rejilla, aes(etiqueta, n, fill = ontologia)) +
  geom_col(width = 0.75) +
  geom_text(data = tot, aes(etiqueta, n, label = n), inherit.aes = FALSE, vjust = -0.5, size = 3) +
  scale_fill_manual(values = c(BP = "#4472C4", MF = "#ED7D31", CC = "#70AD47"),
                    labels = c("Proceso biol\u00f3gico (BP)", "Funci\u00f3n molecular (MF)",
                               "Componente celular (CC)")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme_classic(base_size = 10) +
  theme(legend.position = "top", legend.title = element_blank()) +
  labs(title = titulo, x = NULL, y = "N\u00famero de t\u00e9rminos GO significativos (p.adjust < 0.05)")

ancho <- max(7, 1.3 * length(contrastes) + 2)
ggsave(file.path(carpeta_tg, "Plot_resumen_terminos_GO_por_contraste.png"), p, width = ancho, height = 5.5, dpi = 300)
ggsave(file.path(carpeta_tg, "Plot_resumen_terminos_GO_por_contraste.pdf"), p, width = ancho, height = 5.5)

# ---- Figura combinada grafico + tabla (opcional) ----
if (requireNamespace("gridExtra", quietly = TRUE)) {
  tb <- tabla; tb$contraste <- etq(tb$contraste); colnames(tb)[1] <- "Comparaci\u00f3n"
  tg <- gridExtra::tableGrob(tb, rows = NULL,
                             theme = gridExtra::ttheme_minimal(base_size = 10))
  png(file.path(carpeta_tg, "Figura_resumen_GO_grafico_y_tabla.png"),
      width = ancho, height = 5.5 + 0.35 * (nrow(tb) + 1), units = "in", res = 300)
  gridExtra::grid.arrange(p, tg, ncol = 1, heights = c(5.5, 0.35 * (nrow(tb) + 1)))
  dev.off()
}
cat("\nListo. Archivos en: ", carpeta_tg, "\n", sep = "")
