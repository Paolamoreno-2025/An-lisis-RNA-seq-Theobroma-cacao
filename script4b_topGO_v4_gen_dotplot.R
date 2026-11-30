# =============================================================================
# SCRIPT 4b (v4, NIVEL DE GEN) - Enriquecimiento GO con topGO + DOTPLOTS
# -----------------------------------------------------------------------------
# Mismo analisis estadistico que la v3 (topGO, algoritmo "classic", prueba exacta
# de Fisher, nodeSize = 5, BH sobre TODOS los terminos evaluados, filtro de
# terminos GO exclusivos de metazoos, universo = genes codificantes analizados
# por DESeq2 con al menos un GO en eggNOG). Los resultados (tablas) NO cambian.
#
# Cambios de la v4 (solo presentacion):
#   - Los graficos pasan de barras a DOTPLOT:
#       eje x   = GeneRatio (DEGs del termino / DEGs con GO)  [o enriquecimiento]
#       tamano  = numero de DEGs en el termino
#       color   = p ajustado (BH)
#   - Las tablas incluyen dos columnas nuevas: GeneRatio y enriquecimiento
#     (= Significant / Expected, veces sobre lo esperado por azar).
#   - Opcion solo_graficos = TRUE: rehace los graficos a partir de
#     topGO_consolidado_todos.csv y topGO_resumen.csv SIN volver a correr topGO.
# Salidas (anotacion/enriquecimiento/topGO):
#   topGO_<ONT>_<UP|DOWN>_<contraste>.csv, topGO_consolidado_todos.csv,
#   topGO_resumen.csv, Plot_topGO_dotplot_<ONT>_<UP|DOWN>_<contraste>.png
# USO EN RSTUDIO: abrir y pulsar "Source".
# =============================================================================

base           <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_anot   <- file.path(carpeta_salida, "anotacion")
archivo_eggnog <- file.path(carpeta_anot, "eggNOG_proteoma_completo_annotations.tabular")
carpeta_tg     <- file.path(carpeta_anot, "enriquecimiento", "topGO")
dir.create(carpeta_tg, showWarnings = FALSE, recursive = TRUE)

algoritmo <- "classic"   # igual que la v3; "weight01" es la alternativa de topGO
nodeSize  <- 5
alfa      <- 0.05
min_deg   <- 3

# ---- Opciones de los graficos ----
solo_graficos <- FALSE        # TRUE = solo rehacer graficos desde los CSV ya generados (rapido)
tipo_grafico  <- "dotplot"    # "dotplot", "barras" o "ambos"
eje_x         <- "GeneRatio"  # "GeneRatio" o "enriquecimiento" (veces sobre lo esperado)
orden_terminos <- "eje_x"     # "eje_x" (como clusterProfiler) o "p.adjust"
n_terminos    <- 15           # terminos mostrados por grafico (los de menor p ajustado)
ancho_etiqueta <- 50          # caracteres por linea en el nombre del termino

for (p in c("ggplot2", if (!solo_graficos) c("topGO", "GO.db", "AnnotationDbi")))
  if (!requireNamespace(p, quietly = TRUE))
    stop("Instala ", p, ": BiocManager::install('", p, "')  (o install.packages para ggplot2)")
suppressPackageStartupMessages({ library(ggplot2); if (!solo_graficos) library(topGO) })

# ---------------------------- Funciones de graficos ----------------------------
col_ont <- c(BP = "seagreen", MF = "steelblue", CC = "goldenrod")

envolver <- function(x, w) vapply(strwrap(x, width = w, simplify = FALSE), paste, character(1), collapse = "\n")

# tb: tabla significativa de un contraste x direccion x ontologia (con columnas de topGO)
# n_deg: DEGs de ese contraste/direccion dentro del universo GO (denominador del GeneRatio)
preparar_top <- function(tb, n_deg) {
  tb$GeneRatio <- tb$Significant / n_deg
  tb$enriquecimiento <- tb$Significant / tb$Expected
  top <- head(tb[order(tb$p.adjust), ], n_terminos)
  top$etiqueta <- envolver(top$Term, ancho_etiqueta)
  xv <- if (eje_x == "enriquecimiento") top$enriquecimiento else top$GeneRatio
  o <- if (orden_terminos == "p.adjust") order(-top$p.adjust) else order(xv, -top$p.adjust)
  # etiquetas repetidas (terminos GO con el mismo nombre) se hacen unicas para no fusionar filas
  top$etiqueta <- make.unique(top$etiqueta, sep = " ")
  top$etiqueta <- factor(top$etiqueta, levels = top$etiqueta[o])
  top
}

grafico_dotplot <- function(tb, n_deg, titulo, archivo) {
  top <- preparar_top(tb, n_deg)
  x_var <- if (eje_x == "enriquecimiento") "enriquecimiento" else "GeneRatio"
  x_lab <- if (eje_x == "enriquecimiento") "Enriquecimiento (observado / esperado)" else
    sprintf("GeneRatio (DEGs del t\u00e9rmino / %d DEGs con GO)", n_deg)
  p <- ggplot(top, aes(x = .data[[x_var]], y = etiqueta, size = Significant, colour = p.adjust)) +
    geom_point() +
    scale_colour_gradient(low = "#C0392B", high = "#2C5AA0", name = "p ajustado\n(BH)") +
    scale_size_continuous(name = "N\u00ba de DEGs", range = c(2.5, 8)) +
    scale_x_continuous(expand = expansion(mult = c(0.08, 0.12))) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(), axis.text.y = element_text(lineheight = 0.85)) +
    labs(title = titulo, x = x_lab, y = NULL)
  alto <- max(3.5, 1.2 + 0.42 * nrow(top))
  ggsave(archivo, p, width = 9, height = alto, dpi = 300)
}

grafico_barras <- function(tb, n_deg, ont, titulo, archivo) {
  top <- head(tb[order(tb$p.adjust), ], n_terminos)
  p <- ggplot(top, aes(x = reorder(Term, -p.adjust), y = -log10(p.adjust))) +
    geom_col(fill = col_ont[[ont]]) + coord_flip() + theme_bw(base_size = 10) +
    labs(title = titulo, x = NULL, y = "-log10(p.adjust)")
  ggsave(archivo, p, width = 9, height = 6, dpi = 300)
}

graficar <- function(tb, n_deg, cn, dn, ont) {
  titulo <- sprintf("topGO %s - %s (%s)", ont, cn, dn)
  if (tipo_grafico %in% c("dotplot", "ambos"))
    grafico_dotplot(tb, n_deg, titulo, file.path(carpeta_tg, sprintf("Plot_topGO_dotplot_%s_%s_%s.png", ont, dn, cn)))
  if (tipo_grafico %in% c("barras", "ambos"))
    grafico_barras(tb, n_deg, ont, titulo, file.path(carpeta_tg, sprintf("Plot_topGO_%s_%s_%s.png", ont, dn, cn)))
}

# ---------------------------- MODO SOLO GRAFICOS ------------------------------
if (solo_graficos) {
  f_cons <- file.path(carpeta_tg, "topGO_consolidado_todos.csv")
  f_res  <- file.path(carpeta_tg, "topGO_resumen.csv")
  if (!file.exists(f_cons) || !file.exists(f_res))
    stop("Faltan topGO_consolidado_todos.csv o topGO_resumen.csv: corre antes el script con solo_graficos <- FALSE.")
  cons <- read.csv(f_cons, stringsAsFactors = FALSE, check.names = FALSE)
  res  <- read.csv(f_res,  stringsAsFactors = FALSE)
  claves <- unique(cons[, c("contraste", "direccion", "ontologia")])
  for (i in seq_len(nrow(claves))) {
    cn <- claves$contraste[i]; dn <- claves$direccion[i]; ont <- claves$ontologia[i]
    tb <- cons[cons$contraste == cn & cons$direccion == dn & cons$ontologia == ont, ]
    n_deg <- res$DEGs_en_universo[res$contraste == cn & res$direccion == dn & res$ontologia == ont][1]
    graficar(tb, n_deg, cn, dn, ont)
  }
  cat("\nListo (solo graficos). Figuras en: ", carpeta_tg, "\n", sep = "")
} else {

vacio <- function(x) is.na(x) | x %in% c("", "-")
if (!file.exists(archivo_eggnog)) stop("No encuentro: ", archivo_eggnog)

# ---------------------------- 1. eggNOG -> gene2GO ----------------------------
lin <- readLines(archivo_eggnog, warn = FALSE)
lin <- lin[grepl("^#query", lin) | !grepl("^#", lin)]; lin <- lin[nzchar(lin)]
ann <- read.delim(text = lin, sep = "\t", header = TRUE, quote = "", comment.char = "",
                  stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
colnames(ann)[1] <- "query"; ann <- ann[!duplicated(ann$query), ]

tx <- read.csv(file.path(carpeta_anot, "tabla_transcrito_gen_proteina.csv"), stringsAsFactors = FALSE)
prot2gen <- unique(tx[!is.na(tx$protein_id), c("protein_id", "gene_id")])
ann$gene_id <- prot2gen$gene_id[match(ann$query, prot2gen$protein_id)]
ann <- ann[!is.na(ann$gene_id), ]
univ <- read.csv(file.path(carpeta_anot, "universo_genes_analizados.csv"), stringsAsFactors = FALSE)
universo_cod <- univ$gene_id[univ$codificante]
ann <- ann[ann$gene_id %in% universo_cod, ]

sp <- strsplit(ifelse(vacio(ann$GOs), "", ann$GOs), ",", fixed = TRUE)
go_long <- unique(data.frame(gene = rep(ann$gene_id, lengths(sp)), GO = trimws(unlist(sp)), stringsAsFactors = FALSE))
go_long <- go_long[grepl("^GO:[0-9]{7}$", go_long$GO), ]
gene2GO <- lapply(split(go_long$GO, go_long$gene), unique)
universo_go <- names(gene2GO)
cat(sprintf("Universo topGO: %d genes codificantes analizados con al menos un GO\n", length(universo_go)))

# ---------------------------- 2. Filtro de terminos no vegetales --------------
patrones_no_vegetales_GO <- paste(c(
  "nervous system", "neuron", "synap", "axon", "dendrite", "glial", "\\bbrain\\b", "forebrain",
  "hindbrain", "midbrain", "spinal cord", "peripheral nervous", "myelin", "compound eye",
  "camera-type eye", "retina", "photoreceptor cell", "cochlea", "inner ear", "olfactory", "taste bud",
  "cardiac", "\\bheart\\b", "blood vessel", "vascular smooth muscle", "erythrocyte", "hemoglobin",
  "hemostasis", "blood coagulation", "platelet", "megakaryocyte", "\\bT cell\\b", "\\bB cell\\b",
  "natural killer cell", "macrophage", "leukocyte", "lymphocyte", "neutrophil", "antigen presentation",
  "antibody", "immunoglobulin", "\\bMHC\\b", "complement activation", "adaptive immune", "myofibril",
  "sarcomere", "skeletal muscle", "smooth muscle contraction", "osteoblast", "osteoclast",
  "cartilage development", "bone development", "hepatocyte", "nephron", "kidney development",
  "lung development", "alveol", "trachea development", "mammary gland", "spermatogenesis", "placenta",
  "genitalia development", "wing disc", "vertebrate", "mammalian", "metazoan"), collapse = "|")

# ---------------------------- 3. topGO por contraste x direccion x ontologia --
archivos <- list.files(carpeta_anot, pattern = "^resultados_gen_.*\\.csv$", full.names = TRUE)
if (!length(archivos)) stop("No hay resultados_gen_*.csv en ", carpeta_anot, ": corre el Script 3 v5.")
contrastes <- gsub("^resultados_gen_|\\.csv$", "", basename(archivos)); names(archivos) <- contrastes

todos <- list(); resumen <- list()
for (cn in contrastes) {
  g <- read.csv(archivos[[cn]], stringsAsFactors = FALSE)
  for (dn in c("UP", "DOWN")) {
    deg <- intersect(g$gene_id[g$categoria_gen == dn & g$codificante], universo_go)
    message(sprintf("\n%s (%s): %d genes DEG dentro del universo GO", cn, dn, length(deg)))
    if (length(deg) < min_deg) next
    lista <- factor(as.integer(universo_go %in% deg)); names(lista) <- universo_go

    for (ont in c("BP", "MF", "CC")) {
      GOdata <- tryCatch(new("topGOdata", ontology = ont, allGenes = lista, annot = annFUN.gene2GO,
                             gene2GO = gene2GO, nodeSize = nodeSize), error = function(e) NULL)
      if (is.null(GOdata)) next
      res <- tryCatch(runTest(GOdata, algorithm = algoritmo, statistic = "fisher"), error = function(e) NULL)
      if (is.null(res)) next
      n_t <- length(usedGO(GOdata))
      tb <- GenTable(GOdata, pvalue_fisher = res, orderBy = "pvalue_fisher", topNodes = n_t)
      tb$pvalue_fisher <- as.numeric(gsub("<", "", tb$pvalue_fisher))
      tb$p.adjust <- p.adjust(tb$pvalue_fisher, method = "BH")      # BH sobre TODOS los terminos
      tb <- tb[tb$p.adjust < alfa & tb$Significant >= min_deg, ]
      if (nrow(tb)) {
        nv <- grepl(patrones_no_vegetales_GO, tb$Term, ignore.case = TRUE)
        if (any(nv)) message("    Excluidos terminos no vegetales: ", paste(tb$Term[nv], collapse = "; "))
        tb <- tb[!nv, ]
      }
      resumen[[length(resumen) + 1]] <- data.frame(contraste = cn, direccion = dn, ontologia = ont,
        terminos_evaluados = n_t, terminos_significativos = nrow(tb), DEGs_en_universo = length(deg))
      message(sprintf("    %s: %d terminos significativos de %d evaluados", ont, nrow(tb), n_t))
      if (!nrow(tb)) next
      tb$GeneRatio <- tb$Significant / length(deg)              # columnas nuevas (solo informativas)
      tb$enriquecimiento <- tb$Significant / tb$Expected
      tb$contraste <- cn; tb$direccion <- dn; tb$ontologia <- ont
      write.csv(tb, file.path(carpeta_tg, sprintf("topGO_%s_%s_%s.csv", ont, dn, cn)), row.names = FALSE)
      todos[[length(todos) + 1]] <- tb

      graficar(tb, length(deg), cn, dn, ont)
    }
  }
}
if (length(todos)) write.csv(do.call(rbind, todos), file.path(carpeta_tg, "topGO_consolidado_todos.csv"), row.names = FALSE)
if (length(resumen)) write.csv(do.call(rbind, resumen), file.path(carpeta_tg, "topGO_resumen.csv"), row.names = FALSE)
sink(file.path(carpeta_tg, "versiones_software.txt")); print(sessionInfo()); sink()
cat("\nListo. topGO (", algoritmo, ", Fisher, nodeSize ", nodeSize, ") en: ", carpeta_tg, "\n", sep = "")
}
