# =============================================================================
# SCRIPT 1c - DESeq2 A NIVEL DE GEN (cacao, respuesta del hospedero)
# -----------------------------------------------------------------------------
# Diferencia con el Script 1 + 1b: la unidad de analisis es el GEN (gene_id del
# GTF), no el transcrito. Los conteos de Salmon (por transcrito) se resumen a gen
# con tximport::summarizeToGene y se importan con DESeqDataSetFromTximport, que
# corrige por cambios en la longitud media de las isoformas (forma recomendada
# por los autores de tximport/DESeq2).
# Se mantiene TODO lo demas: 24 muestras, modelo ~grupo, filtro (>=10 conteos en
# >=3 muestras), lfcShrink "normal", DEG = padj<0.05 y |log2FC encogido|>1, BH,
# y los 11 contrastes (7 vs Control + 4 exploratorios).
# Salida en una carpeta NUEVA para no pisar el analisis a nivel de transcrito.
# SCRIPT UNICO de expresion diferencial a nivel de gen. Hace TODO en una corrida:
#   1) tximport + resumen a gen + DESeq2 (11 contrastes) + PCA + volcanos + MA plots
#   2) graficos de barras UP/DOWN (7 vs Control y 4 exploratorios) y tabla de los 11 contrastes
#   3) mapas de calor (top variables, DEGs vs Control, uno por contraste)
#   4) analisis de sensibilidad: excluir T82 (Tricho_d8_vs_Control y Combinado_24h_vs_Tricho_d8)
# Reemplaza a los scripts 1c, 1d, 1e y 1f (que ya no hace falta correr por separado).
# USO EN RSTUDIO: abrir y pulsar "Source".
# =============================================================================

suppressPackageStartupMessages({
  library(tximport); library(DESeq2); library(rtracklayer)
  library(ggplot2); library(ggrepel); library(EnhancedVolcano)
  library(pheatmap); library(RColorBrewer)
})

# ------------------------------ 1. Muestras y grupos --------------------------
samples <- c("C1","C2","C3","T71","T72","T73","T81","T82","T83","T91","T92","T93",
             "PP241","PP242","PP243","PP481","PP482","PP483",
             "PXT241","PXT242","PXT243","PXT481","PXT482","PXT483")
grupo <- c(rep("Control",3), rep("Tricho_d7",3), rep("Tricho_d8",3), rep("Tricho_d9",3),
           rep("Ppal_24h",3), rep("Ppal_48h",3), rep("Combinado_24h",3), rep("Combinado_48h",3))
stopifnot(length(samples) == length(grupo))
coldata <- data.frame(sample = samples, grupo = factor(grupo, levels = unique(grupo)),
                      row.names = samples)

# ------------------------------ 2. Rutas --------------------------------------
base <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
carpeta <- file.path(base, "Scripts para R Galaxy 2026",
                     "Salmon quant on collection 1998_ transcript quantification")
gtf_cacao <- file.path(base, "cocoa genomic.gtf")
carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_graficos <- file.path(carpeta_salida, "graficos_DESeq2")
dir.create(carpeta_graficos, showWarnings = FALSE, recursive = TRUE)

files <- file.path(carpeta, paste0(samples, "_trimmed.tabular")); names(files) <- samples
if (any(!file.exists(files))) stop("Faltan archivos de Salmon: ", paste(files[!file.exists(files)], collapse = "; "))
if (!file.exists(gtf_cacao)) stop("No encuentro el GTF de cacao: ", gtf_cacao)

# ------------------------------ 3. tximport (transcrito) y filtro de cacao ----
txi <- tximport(files, type = "salmon", txOut = TRUE)
txi$counts[is.na(txi$counts)] <- 0
txi$abundance[is.na(txi$abundance)] <- 0
txi$length[is.na(txi$length) | txi$length <= 0] <- 1

gtf_c <- import(gtf_cacao)
es_tx <- gtf_c$type == "transcript"
tx2gene <- unique(data.frame(transcript_id = gtf_c$transcript_id[es_tx],
                             gene_id = gtf_c$gene_id[es_tx], stringsAsFactors = FALSE))
tx2gene <- tx2gene[!is.na(tx2gene$transcript_id) & !is.na(tx2gene$gene_id), ]
if (anyDuplicated(tx2gene$transcript_id)) stop("Hay transcript_id con mas de un gene_id en el GTF.")

id_cacao <- rownames(txi$counts) %in% tx2gene$transcript_id
message("Transcritos de cacao en el indice: ", sum(id_cacao), " (", length(unique(tx2gene$gene_id)), " genes en el GTF)")
sub_txi <- function(x, k) list(counts = x$counts[k, , drop = FALSE],
                               abundance = x$abundance[k, , drop = FALSE],
                               length = x$length[k, , drop = FALSE],
                               countsFromAbundance = x$countsFromAbundance)
txi_cacao <- sub_txi(txi, id_cacao)

# ------------------------------ 4. Resumen a GEN ------------------------------
tx2gene_use <- tx2gene[tx2gene$transcript_id %in% rownames(txi_cacao$counts), ]
txi_gen <- summarizeToGene(txi_cacao, tx2gene_use[, c("transcript_id", "gene_id")])
message("Genes de cacao con conteos: ", nrow(txi_gen$counts), " x ", ncol(txi_gen$counts), " muestras")

# Tabla de expresion por muestra (conteos y TPM a nivel de gen)
dir.create(file.path(carpeta_salida, "tablas_expresion"), showWarnings = FALSE)
write.csv(data.frame(gene_id = rownames(txi_gen$counts), txi_gen$counts, check.names = FALSE),
          file.path(carpeta_salida, "tablas_expresion", "conteos_gen_cacao.csv"), row.names = FALSE)
write.csv(data.frame(gene_id = rownames(txi_gen$abundance), txi_gen$abundance, check.names = FALSE),
          file.path(carpeta_salida, "tablas_expresion", "TPM_gen_cacao.csv"), row.names = FALSE)

# ------------------------------ 5. DESeq2 a nivel de gen ----------------------
dds <- DESeqDataSetFromTximport(txi_gen, colData = coldata, design = ~ grupo)
keep <- rowSums(counts(dds) >= 10) >= 3
message("Genes antes del filtro: ", nrow(dds), " | despues (>=10 conteos en >=3 muestras): ", sum(keep))
dds <- dds[keep, ]
dds <- DESeq(dds)
saveRDS(dds, file.path(carpeta_salida, "dds_cacao_gen.rds"))

vsd <- vst(dds, blind = TRUE)
saveRDS(vsd, file.path(carpeta_salida, "vsd_cacao_gen.rds"))
pca <- plotPCA(vsd, intgroup = "grupo", returnData = TRUE)
pv <- round(100 * attr(pca, "percentVar"))
p_pca <- ggplot(pca, aes(PC1, PC2, color = grupo, label = name)) + geom_point(size = 3) +
  geom_text_repel(size = 3, max.overlaps = 20) + theme_bw() +
  xlab(paste0("PC1: ", pv[1], "% varianza")) + ylab(paste0("PC2: ", pv[2], "% varianza")) +
  ggtitle("PCA - Genes de cacao, todas las muestras") + theme(plot.title = element_text(hjust = 0.5))
ggsave(file.path(carpeta_graficos, "PCA_cacao_gen.png"), p_pca, width = 8, height = 6, dpi = 300)

# ------------------------------ 6. Los 11 contrastes --------------------------
contrastes <- list(
  "Tricho_d7_vs_Control"       = c("grupo", "Tricho_d7", "Control"),
  "Tricho_d8_vs_Control"       = c("grupo", "Tricho_d8", "Control"),
  "Tricho_d9_vs_Control"       = c("grupo", "Tricho_d9", "Control"),
  "Ppal_24h_vs_Control"        = c("grupo", "Ppal_24h", "Control"),
  "Ppal_48h_vs_Control"        = c("grupo", "Ppal_48h", "Control"),
  "Combinado_24h_vs_Control"   = c("grupo", "Combinado_24h", "Control"),
  "Combinado_48h_vs_Control"   = c("grupo", "Combinado_48h", "Control"),
  # exploratorios
  "Combinado_24h_vs_Ppal_24h"  = c("grupo", "Combinado_24h", "Ppal_24h"),
  "Combinado_48h_vs_Ppal_48h"  = c("grupo", "Combinado_48h", "Ppal_48h"),
  "Combinado_24h_vs_Tricho_d8" = c("grupo", "Combinado_24h", "Tricho_d8"),
  "Combinado_48h_vs_Tricho_d9" = c("grupo", "Combinado_48h", "Tricho_d9")
)
padj_umbral <- 0.05; lfc_umbral <- 1
resumen <- data.frame()
lista_res <- list()

for (nombre in names(contrastes)) {
  spec <- contrastes[[nombre]]
  message("\nContraste: ", nombre)
  res <- results(dds, contrast = spec, alpha = padj_umbral)
  res <- tryCatch(lfcShrink(dds, contrast = spec, type = "normal", res = res),
                  error = function(e) { message("  lfcShrink fallo; se usa el LFC sin encoger."); res })
  d <- as.data.frame(res); d$gene <- rownames(d)
  d$categoria <- "NS"
  d$categoria[d$padj < padj_umbral & d$log2FoldChange >  lfc_umbral] <- "UP"
  d$categoria[d$padj < padj_umbral & d$log2FoldChange < -lfc_umbral] <- "DOWN"
  nu <- sum(d$categoria == "UP", na.rm = TRUE); nd <- sum(d$categoria == "DOWN", na.rm = TRUE)
  message("  Genes UP: ", nu, " | DOWN: ", nd)
  resumen <- rbind(resumen, data.frame(contraste = nombre, UP = nu, DOWN = nd))
  write.csv(d, file.path(carpeta_graficos, paste0("resultados_gen_DESeq2_", nombre, ".csv")), row.names = FALSE)
  lista_res[[nombre]] <- d

  pv <- EnhancedVolcano(d, lab = d$gene, x = "log2FoldChange", y = "padj",
    pCutoff = padj_umbral, FCcutoff = lfc_umbral, title = nombre,
    subtitle = paste("Genes UP:", nu, "| DOWN:", nd), caption = NULL,
    labSize = 2.5, pointSize = 1.5, drawConnectors = FALSE, legendPosition = "right")
  ggsave(file.path(carpeta_graficos, paste0("volcano_gen_", nombre, ".png")), pv, width = 9, height = 7, dpi = 300)
  png(file.path(carpeta_graficos, paste0("MAplot_gen_", nombre, ".png")), width = 1600, height = 1200, res = 200)
  plotMA(res, alpha = padj_umbral, main = nombre); dev.off()
}

write.csv(resumen, file.path(carpeta_salida, "resumen_UP_DOWN_genes.csv"), row.names = FALSE)

# ------------------------------ 7. Graficos de barras y tabla de los 11 contrastes ----
# Bloque A: 7 contrastes frente a Control. Bloque B: 4 contrastes exploratorios.
comp <- data.frame(
  contraste = c("Ppal_24h_vs_Control", "Ppal_48h_vs_Control", "Tricho_d7_vs_Control", "Tricho_d8_vs_Control",
                "Tricho_d9_vs_Control", "Combinado_24h_vs_Control", "Combinado_48h_vs_Control",
                "Combinado_24h_vs_Ppal_24h", "Combinado_48h_vs_Ppal_48h",
                "Combinado_24h_vs_Tricho_d8", "Combinado_48h_vs_Tricho_d9"),
  bloque = c(rep("Frente al control", 7), rep("Contrastes exploratorios", 4)),
  # expresion para el eje del grafico (dos lineas) y para la tabla (una linea); la especie en cursiva
  eje = c('atop(italic("P. palmivora"),"24h")', 'atop(italic("P. palmivora"),"48h")',
          'atop(italic("T. uncinatum"),"d7")', 'atop(italic("T. uncinatum"),"d8")', 'atop(italic("T. uncinatum"),"d9")',
          'atop("Combinado","24h")', 'atop("Combinado","48h")',
          'atop("Combinado 24h vs",italic("P. palmivora")~"24h")', 'atop("Combinado 48h vs",italic("P. palmivora")~"48h")',
          'atop("Combinado 24h vs",italic("T. uncinatum")~"d8")', 'atop("Combinado 48h vs",italic("T. uncinatum")~"d9")'),
  tabla = c('italic("P. palmivora")~"24h"', 'italic("P. palmivora")~"48h"',
            'italic("T. uncinatum")~"d7"', 'italic("T. uncinatum")~"d8"', 'italic("T. uncinatum")~"d9"',
            '"Combinado 24h"', '"Combinado 48h"',
            '"Combinado 24h vs"~italic("P. palmivora")~"24h"', '"Combinado 48h vs"~italic("P. palmivora")~"48h"',
            '"Combinado 24h vs"~italic("T. uncinatum")~"d8"', '"Combinado 48h vs"~italic("T. uncinatum")~"d9"'),
  texto = c("P. palmivora 24h", "P. palmivora 48h", "T. uncinatum d7", "T. uncinatum d8", "T. uncinatum d9",
            "Combinado 24h", "Combinado 48h", "Combinado 24h vs P. palmivora 24h", "Combinado 48h vs P. palmivora 48h",
            "Combinado 24h vs T. uncinatum d8", "Combinado 48h vs T. uncinatum d9"),
  stringsAsFactors = FALSE)
comp$UP   <- resumen$UP[match(comp$contraste, resumen$contraste)]
comp$DOWN <- resumen$DOWN[match(comp$contraste, resumen$contraste)]
if (anyNA(comp$UP)) stop("Faltan contrastes en el resumen: ", paste(comp$contraste[is.na(comp$UP)], collapse = ", "))
comp$Total <- comp$UP + comp$DOWN
write.csv(data.frame(Bloque = comp$bloque, Comparacion = comp$texto, UP = comp$UP, DOWN = comp$DOWN, Total_DEG = comp$Total),
          file.path(carpeta_salida, "tabla_DEGs_11_contrastes.csv"), row.names = FALSE)

grafico_barras <- function(d, titulo, archivo, ancho) {
  d$x <- factor(d$contraste, levels = d$contraste)
  df_b <- rbind(data.frame(x = d$x, n = d$UP,   dir = "Sobreexpresados (UP)", y = d$UP),
                data.frame(x = d$x, n = d$DOWN, dir = "Subexpresados (DOWN)", y = -d$DOWN))
  p <- ggplot(df_b, aes(x, y, fill = dir)) + geom_col(width = 0.8) + geom_hline(yintercept = 0) +
    geom_text(aes(label = n, vjust = ifelse(y >= 0, -0.4, 1.3), colour = dir), size = 3.5, show.legend = FALSE) +
    scale_fill_manual(values = c("Sobreexpresados (UP)" = "#C0504D", "Subexpresados (DOWN)" = "#4472C4")) +
    scale_colour_manual(values = c("Sobreexpresados (UP)" = "#C0504D", "Subexpresados (DOWN)" = "#4472C4")) +
    scale_x_discrete(labels = parse(text = d$eje)) +
    scale_y_continuous(expand = expansion(mult = 0.12)) +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom", legend.title = element_blank(), plot.title = element_text(hjust = 0.5)) +
    labs(title = titulo, x = NULL, y = "Número de genes diferencialmente expresados")
  ggsave(file.path(carpeta_graficos, archivo), p, width = ancho, height = 5.8, dpi = 300)
}
grafico_barras(comp[comp$bloque == "Frente al control", ],
  "Genes diferencialmente expresados por comparación vs. control\n(padj < 0.05, |log2FC| > 1)",
  "barras_DEGs_por_comparacion_vs_Control.png", 10)
grafico_barras(comp[comp$bloque != "Frente al control", ],
  "Contrastes exploratorios: Combinado vs. cada tratamiento individual\n(padj < 0.05, |log2FC| > 1; UP = mayor en el primer grupo)",
  "barras_DEGs_contrastes_exploratorios.png", 9)

# tabla de los 11 contrastes como imagen (dos bloques, especie en cursiva)
filas <- list(); y <- 0
for (b in unique(comp$bloque)) {
  y <- y + 1; filas[[length(filas) + 1]] <- data.frame(tipo = "banda", y = y, c1 = paste0('"', b, '"'), c2 = "", c3 = "", c4 = "")
  for (i in which(comp$bloque == b)) {
    y <- y + 1
    filas[[length(filas) + 1]] <- data.frame(tipo = "dato", y = y, c1 = comp$tabla[i],
      c2 = paste0('"', comp$UP[i], '"'), c3 = paste0('"', comp$DOWN[i], '"'), c4 = paste0('"', comp$Total[i], '"'))
  }
}
filas <- do.call(rbind, filas); ny <- nrow(filas); filas$yy <- ny + 1 - filas$y
cab <- data.frame(x = 1:4, yy = ny + 1, txt = c("Comparación", "UP", "DOWN", "Total DEG"))
celdas <- do.call(rbind, lapply(1:4, function(k) data.frame(x = k, yy = filas$yy, tipo = filas$tipo, txt = filas[[paste0("c", k)]])))
anch <- c(3.4, 1, 1, 1.2); xc <- cumsum(anch) - anch / 2
celdas$xc <- xc[celdas$x]; cab$xc <- xc[cab$x]; celdas$w <- anch[celdas$x]; cab$w <- anch[cab$x]
p_tab <- ggplot() +
  geom_tile(data = cab, aes(xc, yy, width = w), fill = "#D9E2F3", colour = "black", height = 1) +
  geom_tile(data = celdas, aes(xc, yy, width = w, fill = tipo), colour = "black", height = 1) +
  scale_fill_manual(values = c(banda = "#EDEDED", dato = "white"), guide = "none") +
  geom_text(data = cab, aes(xc, yy, label = txt), fontface = "bold", size = 4.5) +
  geom_text(data = celdas[celdas$tipo == "dato" | celdas$x == 1, ], aes(xc, yy, label = txt), parse = TRUE, size = 4.5) +
  theme_void()
ggsave(file.path(carpeta_graficos, "tabla_DEGs_11_contrastes.png"), p_tab, width = 9.5, height = 0.42 * (ny + 1) + 0.3, dpi = 300)

# ------------------------------ 8. Mapas de calor --------------------------------
carpeta_hm <- file.path(carpeta_graficos, "mapas_de_calor"); dir.create(carpeta_hm, showWarnings = FALSE)
mat <- assay(vsd); meta <- as.data.frame(colData(vsd)); grupos <- levels(meta$grupo)

prod_tx <- if ("product" %in% colnames(mcols(gtf_c))) gtf_c$product[es_tx] else rep(NA_character_, sum(es_tx))
pr <- tapply(prod_tx, gtf_c$gene_id[es_tx], function(v) { v <- v[!is.na(v) & nzchar(v)]; if (length(v)) v[1] else "" })
pr_g <- pr[rownames(mat)]; pr_g[is.na(pr_g)] <- ""
etiqueta <- setNames(ifelse(pr_g == "", rownames(mat), paste0(rownames(mat), " | ", substr(pr_g, 1, 40))), rownames(mat))

ann_col <- data.frame(grupo = meta$grupo, row.names = rownames(meta))
ann_col_colors <- list(grupo = setNames(colorRampPalette(brewer.pal(8, "Set2"))(length(grupos)), grupos))
col_hm <- colorRampPalette(c("steelblue", "white", "tomato"))(100)
zsc <- function(m) { z <- t(scale(t(m))); z[is.na(z)] <- 0; z }
orden_muestras <- rownames(meta)[order(meta$grupo)]

hacer_hm <- function(genes, muestras, archivo, titulo, cluster_cols = FALSE, h = 10) {
  genes <- intersect(genes, rownames(mat)); if (length(genes) < 2) return(invisible(NULL))
  m <- zsc(mat[genes, muestras, drop = FALSE]); rownames(m) <- etiqueta[genes]
  pheatmap(m, annotation_col = ann_col[muestras, , drop = FALSE], annotation_colors = ann_col_colors,
           color = col_hm, cluster_cols = cluster_cols, show_rownames = TRUE, show_colnames = TRUE,
           fontsize_row = 6, fontsize_col = 8, main = titulo,
           filename = file.path(carpeta_hm, archivo), width = 11, height = h)
}
top_deg <- function(d, n_up, n_dn) {
  d <- d[d$categoria %in% c("UP", "DOWN") & !is.na(d$padj), ]
  u <- d[d$categoria == "UP", ];   u <- u[order(-u$log2FoldChange), ]
  w <- d[d$categoria == "DOWN", ]; w <- w[order(w$log2FoldChange), ]
  c(head(u$gene, n_up), head(w$gene, n_dn))
}
var_g <- apply(mat, 1, var)
hacer_hm(names(sort(var_g, decreasing = TRUE))[1:50], rownames(meta), "heatmap_top50_genes_mas_variables.png",
         "Top 50 genes mas variables - Cacao", cluster_cols = TRUE)
vs_ctrl <- grep("_vs_Control$", names(lista_res), value = TRUE)
genes_union <- unique(unlist(lapply(lista_res[vs_ctrl], top_deg, n_up = 10, n_dn = 10)))
hacer_hm(genes_union, orden_muestras, "heatmap_DEGs_vs_Control_top.png",
         "Top DEGs (10 UP + 10 DOWN por contraste vs Control) - 24 muestras",
         h = max(10, 0.12 * length(genes_union) + 3))
for (cn in names(lista_res)) {
  g2 <- strsplit(cn, "_vs_")[[1]]
  ms <- rownames(meta)[meta$grupo %in% g2]; ms <- ms[order(meta[ms, "grupo"])]
  hacer_hm(top_deg(lista_res[[cn]], 25, 25), ms, paste0("heatmap_", cn, ".png"),
           paste("Top 50 DEGs por |log2FC| -", cn))
}

# ------------------------------ 9. Sensibilidad: excluir T82 ---------------------------
# Equivale a la seccion 17 del Script 1 original, a nivel de gen. Repite DESeq2 sin T82
# (23 muestras; mismo modelo, filtro, normalizacion y encogimiento) y compara CON vs SIN T82
# los contrastes que involucran a Tricho_d8.
carpeta_sens <- file.path(carpeta_salida, "sensibilidad_T82"); dir.create(carpeta_sens, showWarnings = FALSE)
excluir <- "T82"
if (!excluir %in% colnames(dds)) stop("No esta la muestra ", excluir, " en el dds.")

# --- DESeq2 sin T82 (se reconstruye para recalcular normalizacion y dispersiones) ---
keep_s <- colnames(dds) != excluir
cd <- as.data.frame(colData(dds))[keep_s, c("sample", "grupo"), drop = FALSE]
cd$grupo <- droplevels(cd$grupo)
dds2 <- DESeqDataSetFromMatrix(countData = counts(dds)[, keep_s], colData = cd, design = ~ grupo)
if ("avgTxLength" %in% assayNames(dds)) assays(dds2)[["avgTxLength"]] <- assays(dds)[["avgTxLength"]][, keep_s]
dds2 <- dds2[rowSums(counts(dds2) >= 10) >= 3, ]
dds2 <- DESeq(dds2)
message("Genes en el analisis sin ", excluir, ": ", nrow(dds2), " | muestras: ", ncol(dds2))

clasificar <- function(res) {
  d <- as.data.frame(res); d$gene <- rownames(d); d$categoria <- "NS"
  d$categoria[d$padj < padj_umbral & d$log2FoldChange >  lfc_umbral] <- "UP"
  d$categoria[d$padj < padj_umbral & d$log2FoldChange < -lfc_umbral] <- "DOWN"
  d
}
correr <- function(obj, spec) {
  r <- results(obj, contrast = spec, alpha = padj_umbral)
  r <- tryCatch(lfcShrink(obj, contrast = spec, type = "normal", res = r), error = function(e) r)
  clasificar(r)
}

contrastes <- list("Tricho_d8_vs_Control"       = c("grupo", "Tricho_d8", "Control"),
                   "Combinado_24h_vs_Tricho_d8" = c("grupo", "Combinado_24h", "Tricho_d8"))
resumen_sens <- data.frame()
for (cn in names(contrastes)) {
  a <- correr(dds,  contrastes[[cn]]); b <- correr(dds2, contrastes[[cn]])
  m <- merge(a[, c("gene", "log2FoldChange", "padj", "categoria")],
             b[, c("gene", "log2FoldChange", "padj", "categoria")], by = "gene", suffixes = c("_con_T82", "_sin_T82"))
  r <- cor(m$log2FoldChange_con_T82, m$log2FoldChange_sin_T82, use = "complete.obs")
  m$cambio_categoria <- m$categoria_con_T82 != m$categoria_sin_T82
  n_cambio <- sum(m$cambio_categoria, na.rm = TRUE)
  comun <- function(k) sum(m$categoria_con_T82 == k & m$categoria_sin_T82 == k, na.rm = TRUE)
  tab <- data.frame(contraste = cn,
    UP_con = sum(m$categoria_con_T82 == "UP", na.rm = TRUE), UP_sin = sum(m$categoria_sin_T82 == "UP", na.rm = TRUE), UP_comun = comun("UP"),
    DOWN_con = sum(m$categoria_con_T82 == "DOWN", na.rm = TRUE), DOWN_sin = sum(m$categoria_sin_T82 == "DOWN", na.rm = TRUE), DOWN_comun = comun("DOWN"),
    correlacion_log2FC = round(r, 4), genes_comparados = nrow(m), genes_que_cambian_categoria = n_cambio)
  resumen_sens <- rbind(resumen_sens, tab)
  write.csv(m, file.path(carpeta_sens, paste0("comparacion_con_sin_T82_", cn, ".csv")), row.names = FALSE)
  write.csv(m[m$cambio_categoria %in% TRUE, ][order(m$padj_con_T82[m$cambio_categoria %in% TRUE]), ],
            file.path(carpeta_sens, paste0("genes_sensibles_a_T82_", cn, ".csv")), row.names = FALSE)
  p <- ggplot(m, aes(log2FoldChange_con_T82, log2FoldChange_sin_T82)) + geom_point(alpha = 0.4, size = 1) +
    geom_abline(slope = 1, intercept = 0, colour = "red", linetype = "dashed") + theme_bw() +
    labs(title = paste(cn, ": log2FC con T82 vs sin T82"),
         subtitle = sprintf("Correlacion = %.4f | genes que cambian de categoria = %d de %d", r, n_cambio, nrow(m)),
         x = "log2FC (24 muestras, con T82)", y = "log2FC (23 muestras, sin T82)")
  ggsave(file.path(carpeta_sens, paste0("comparacion_log2FC_con_sin_T82_", cn, ".png")), p, width = 8, height = 7, dpi = 300)
}
write.csv(resumen_sens, file.path(carpeta_sens, "resumen_sensibilidad_T82.csv"), row.names = FALSE)
cat("\n===== SENSIBILIDAD: CON vs SIN T82 (nivel de gen) =====\n"); print(resumen_sens, row.names = FALSE)

cat("\n===== GENES DIFERENCIALMENTE EXPRESADOS (nivel de gen) =====\n")
print(resumen, row.names = FALSE)
cat("\n=========================================================================\n")
cat(" SCRIPT UNICO COMPLETADO. Resultados en:\n  ", carpeta_salida, "\n")
cat("   - graficos_DESeq2/  (PCA, volcanos, MA, barras, tabla 11 contrastes, mapas_de_calor/)\n")
cat("   - sensibilidad_T82/ | tablas_expresion/ | dds_cacao_gen.rds | vsd_cacao_gen.rds\n")
cat("=========================================================================\n")
