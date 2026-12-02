# =============================================================================
# SCRIPT 6 (v2: universo = 16.765 genes codificantes) - CAZymes de cacao (dbCAN3) + expresion diferencial + sobrerrepresentacion
# -----------------------------------------------------------------------------
# Entradas (poner todo en una carpeta o ajustar las rutas de abajo):
#   - overview_lote_1.txt ... overview_lote_6.txt        (salida de dbCAN3)
#   - mapa_proteina_representante.csv                    (protein_id, representante)
#   - tabla_transcrito_gen_proteina.csv                  (Script 3)
#   - resultados_gen_DESeq2_<contraste>.csv  (x11)       (Script 4/DESeq2)
# Requiere: R base + ggplot2
# Decisiones (acordadas con la directora/tesis):
#   - CAZyme = proteina detectada por >=2 de las 3 herramientas (#ofTools >= 2)
#   - Familia asignada solo si >=2 herramientas coinciden; subfamilias -> familia;
#     coordenadas y etiquetas "0" (GH0, GT0...) o numericas se ignoran
#   - Gen CAZyme si >=1 isoforma cumple; familias del gen = union de sus isoformas
#   - DEG: padj < 0.05 y |log2FC| >= 1 (log2FC contraido), UP y DOWN por separado
#   - Universo = genes codificantes analizados (los genes con padj NA se quedan)
#   - ORA: prueba hipergeometrica de una cola (phyper), BH por contraste x direccion
#       familias: conjuntos de 5 a 500 genes; significativa si p.adjust < 0.05 y Count >= 3
#       total + clases: sin limite superior, ajuste propio
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
})

# ---- 0. Rutas (editar solo dir_base) -----------------------------------------
dir_base      <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4/Analisis_transcriptomico_oct12_NIVEL_GEN/Cazymes"
dir_overviews <- dir_base
dir_deseq     <- dir_base
f_mapa        <- file.path(dir_base, "mapa_proteina_representante.csv")
f_tabla       <- file.path(dir_base, "tabla_transcrito_gen_proteina.csv")
dir_out       <- file.path(dir_base, "cazyme_resultados_v2")   # carpeta nueva: no sobrescribe la anterior
dir.create(dir_out, showWarnings = FALSE)

padj_cut <- 0.05; lfc_cut <- 1
min_fam <- 5; max_fam <- 500; min_deg <- 3
fam_interes <- c("GH18","GH19","GH17","CE8","GH28","PL1","GH16","GT2","GT48","AA1","GT1")

# ---- 1. Overviews de dbCAN3 --------------------------------------------------
fl <- list.files(dir_overviews, pattern = "^overview.*lote.*[0-9]+\\.txt$", full.names = TRUE,
                 ignore.case = TRUE)
if (length(fl) != 6) warning("Se esperaban 6 overviews y se encontraron ", length(fl))
ov <- do.call(rbind, lapply(fl, function(f)
  read.delim(f, quote = "", comment.char = "", check.names = FALSE,
             colClasses = "character", na.strings = character(0))))
stopifnot(all(c("Gene ID","HMMER","dbCAN_sub","DIAMOND","#ofTools") %in% names(ov)),
          !anyDuplicated(ov[["Gene ID"]]))
ov$n_tools <- as.integer(ov[["#ofTools"]])

pat <- "(GH|GT|PL|CE|AA|CBM)[0-9]+"
extraer <- function(x) lapply(regmatches(x, gregexpr(pat, x)), function(v) {
  v <- unique(v); v[as.integer(sub("^[A-Z]+", "", v)) > 0]      # descarta GH0, GT0...
})
fH <- extraer(ov$HMMER); fS <- extraer(ov$dbCAN_sub); fD <- extraer(ov$DIAMOND)
fam_conc <- mapply(function(a, b, d) {
  t <- table(c(a, b, d)); as.character(names(t)[t >= 2])
}, fH, fS, fD, SIMPLIFY = FALSE)

ov$es_cazyme <- ov$n_tools >= 2
cat("Representantes con resultado:", nrow(ov), "| CAZyme (>=2 herramientas):", sum(ov$es_cazyme), "\n")
cat("  de ellos sin familia concordante:",
    sum(ov$es_cazyme & lengths(fam_conc) == 0), "\n")

# ---- 2. Representante -> proteina -> gen ------------------------------------
mapa  <- read.csv(f_mapa, stringsAsFactors = FALSE)
tabla <- read.csv(f_tabla, stringsAsFactors = FALSE)
tabla$codificante <- as.logical(tabla$codificante)
p2g <- unique(tabla[!is.na(tabla$protein_id) & tabla$protein_id != "" & tabla$protein_id != "NA",
                    c("protein_id", "gene_id")])
stopifnot(!anyDuplicated(p2g$protein_id))
genes_cod <- unique(tabla$gene_id[tabla$codificante %in% TRUE])

rep_cazy <- ov[["Gene ID"]][ov$es_cazyme]
prot_cazy <- merge(mapa[mapa$representante %in% rep_cazy, ], p2g, by = "protein_id")
genes_cazyme <- unique(prot_cazy$gene_id)
cat("Proteinas CAZyme:", length(unique(prot_cazy$protein_id)),
    "| genes CAZyme:", length(genes_cazyme), "\n")

fam_rep <- data.frame(representante = rep(ov[["Gene ID"]], lengths(fam_conc)),
                      familia = unlist(fam_conc), stringsAsFactors = FALSE)
fam_rep <- fam_rep[fam_rep$representante %in% rep_cazy, ]
gene_fam <- unique(merge(prot_cazy, fam_rep, by = "representante")[, c("gene_id", "familia")])
gene_fam$clase <- sub("[0-9]+$", "", gene_fam$familia)
names(gene_fam)[1] <- "gene"

# Genes CAZyme sin familia concordante (se reportan aparte)
sin_fam <- setdiff(genes_cazyme, gene_fam$gene)
cat("Genes CAZyme sin familia concordante:", length(sin_fam), "\n")

# ---- 3. Resultados DESeq2 ----------------------------------------------------
fd <- list.files(dir_deseq, pattern = "^.*resultados_gen_DESeq2_.*\\.csv$", full.names = TRUE)
contrastes <- sub("\\.csv$", "", sub("^.*resultados_gen_DESeq2_", "", basename(fd)))
names(fd) <- contrastes
if (length(fd) != 11) warning("Se esperaban 11 contrastes y se encontraron ", length(fd))
res <- lapply(fd, read.csv, stringsAsFactors = FALSE)
stopifnot(all(vapply(res, function(r) all(c("gene","padj","log2FoldChange") %in% names(r)), logical(1))))

universo <- lapply(res, function(r) intersect(r$gene, genes_cod))
cat("Universo (genes codificantes) por contraste:", paste(unique(lengths(universo)), collapse = ", "), "\n")

# CAZymes fuera del universo (no analizadas en DESeq2 o no codificantes)
en_algun_deseq <- unique(unlist(lapply(res, `[[`, "gene")))
fuera <- data.frame(gene = setdiff(genes_cazyme, universo[[1]]), stringsAsFactors = FALSE)
fuera$en_DESeq2 <- fuera$gene %in% en_algun_deseq
fuera$codificante <- fuera$gene %in% genes_cod
fuera$familias <- vapply(fuera$gene, function(g) paste(sort(gene_fam$familia[gene_fam$gene == g]), collapse = ";"), "")
write.csv(fuera, file.path(dir_out, "CAZymes_fuera_del_universo.csv"), row.names = FALSE)
cat("CAZymes fuera del universo analizado:", nrow(fuera), "(ver CAZymes_fuera_del_universo.csv)\n")

write.csv(gene_fam, file.path(dir_out, "CAZymes_gen_familia.csv"), row.names = FALSE)
write.csv(data.frame(gene = sin_fam), file.path(dir_out, "CAZymes_sin_familia_concordante.csv"), row.names = FALSE)

# ---- 4. Conteo de DEGs CAZyme y ORA -----------------------------------------
# ORA = prueba hipergeometrica de una cola (phyper, R base), implementada a mano.
# NO se usa clusterProfiler::enricher porque recorta el universo a los genes presentes
# en TERM2GENE (aqui, solo los CAZymes) y el universo dejaria de ser los 16.765 genes codificantes.
#   N = genes codificantes analizados; n = TODOS los DEGs del contraste/direccion;
#   K = genes del conjunto (familia/clase) en el universo; k = DEGs dentro del conjunto.
ora <- function(deg, uni, t2g, min_gs, max_gs) {
  deg <- intersect(deg, uni); N <- length(uni); n <- length(deg)
  if (n == 0) return(NULL)
  t2g <- unique(t2g[t2g$gene %in% uni, c("term", "gene")])
  sets <- split(t2g$gene, t2g$term)
  K <- lengths(sets)
  sets <- sets[K >= min_gs & K <= max_gs]
  if (!length(sets)) return(NULL)
  K <- lengths(sets)
  k <- vapply(sets, function(g) sum(g %in% deg), numeric(1))
  p <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
  data.frame(ID = names(sets), Count = as.integer(k), tam_conjunto = as.integer(K),
             tam_universo = N, n_DEG_universo = n,
             FoldEnrichment = (k / n) / (K / N), pvalue = p,
             p.adjust = p.adjust(p, method = "BH"),
             geneID = vapply(sets, function(g) paste(sort(intersect(g, deg)), collapse = "/"), ""),
             significativo = p.adjust(p, method = "BH") < 0.05 & k >= min_deg,
             stringsAsFactors = FALSE, row.names = NULL)
}

t2g_fam <- data.frame(term = gene_fam$familia, gene = gene_fam$gene)
t2g_cla <- rbind(data.frame(term = gene_fam$clase, gene = gene_fam$gene),
                 data.frame(term = "CAZymes_total", gene = genes_cazyme))
t2g_cla <- unique(t2g_cla)

ora_fam <- list(); ora_cla <- list(); conteos <- list(); deg_lista <- list()
for (cn in contrastes) {
  r <- res[[cn]]; uni <- universo[[cn]]
  ok <- !is.na(r$padj) & r$gene %in% uni
  deg <- list(UP   = r$gene[ok & r$padj < padj_cut & r$log2FoldChange >=  lfc_cut],
              DOWN = r$gene[ok & r$padj < padj_cut & r$log2FoldChange <= -lfc_cut])
  for (dir_ in names(deg)) {
    deg_lista[[paste(cn, dir_)]] <- data.frame(contraste = cn, direccion = dir_, gene = deg[[dir_]])
    # conteo descriptivo por familia y clase
    gf <- gene_fam[gene_fam$gene %in% uni, ]
    gf$DEG <- gf$gene %in% deg[[dir_]]
    cf <- aggregate(DEG ~ familia + clase, data = gf, FUN = sum)
    cf$n_CAZ_universo <- as.integer(table(gf$familia)[cf$familia])
    conteos[[paste(cn, dir_)]] <- data.frame(contraste = cn, direccion = dir_, cf)
    # ORA
    a <- ora(deg[[dir_]], uni, t2g_fam, min_fam, max_fam)
    if (!is.null(a)) ora_fam[[paste(cn, dir_)]] <- data.frame(contraste = cn, direccion = dir_, a)
    b <- ora(deg[[dir_]], uni, t2g_cla, min_fam, 1e6)
    if (!is.null(b)) ora_cla[[paste(cn, dir_)]] <- data.frame(contraste = cn, direccion = dir_, b)
  }
}
bind <- function(l) if (length(l)) do.call(rbind, l) else data.frame()
ORA_fam <- bind(ora_fam); ORA_cla <- bind(ora_cla); CONT <- bind(conteos)
write.csv(ORA_fam, file.path(dir_out, "ORA_familias.csv"), row.names = FALSE)
write.csv(ORA_cla, file.path(dir_out, "ORA_clases_y_total.csv"), row.names = FALSE)
write.csv(CONT,    file.path(dir_out, "conteo_DEG_por_familia.csv"), row.names = FALSE)
write.csv(bind(deg_lista), file.path(dir_out, "DEGs_por_contraste.csv"), row.names = FALSE)

cat("\nFamilias significativas por contraste x direccion:\n")
if (nrow(ORA_fam)) print(table(ORA_fam$contraste[ORA_fam$significativo], ORA_fam$direccion[ORA_fam$significativo]))
cat("\nFamilias de interes (GH18, GH19, GH17, CE8, GH28, PL1, GH16, GT2, GT48, AA1, GT1):\n")
if (nrow(ORA_fam)) {
  fi <- ORA_fam[ORA_fam$ID %in% fam_interes, c("contraste","direccion","ID","Count","tam_conjunto","p.adjust","significativo")]
  write.csv(fi, file.path(dir_out, "ORA_familias_de_interes.csv"), row.names = FALSE)
  print(fi[fi$significativo, ], row.names = FALSE)
}

# ---- 5. Graficos -------------------------------------------------------------
# 5a. Barras: numero de CAZymes DE por clase, contraste y direccion
if (nrow(CONT)) {
  bar <- aggregate(DEG ~ contraste + direccion + clase, data = CONT, FUN = sum)
  bar$DEG <- ifelse(bar$direccion == "DOWN", -bar$DEG, bar$DEG)
  p <- ggplot(bar, aes(clase, DEG, fill = direccion)) +
    geom_col() + facet_wrap(~ contraste, ncol = 4) + geom_hline(yintercept = 0) +
    scale_fill_manual(values = c(UP = "#B2182B", DOWN = "#2166AC")) +
    labs(x = "Clase CAZy", y = "Genes CAZyme diferencialmente expresados", fill = NULL) +
    theme_bw(base_size = 10)
  ggsave(file.path(dir_out, "barras_clases_por_contraste.pdf"), p, width = 13, height = 8)
  ggsave(file.path(dir_out, "barras_clases_por_contraste.png"), p, width = 13, height = 8, dpi = 300)
}

# 5b. Mapa de calor del log2FC de CAZymes DE en al menos un contraste
de_cazy <- unique(bind(deg_lista)$gene)
de_cazy <- intersect(de_cazy, gene_fam$gene)
if (length(de_cazy)) {
  hm <- do.call(rbind, lapply(contrastes, function(cn) {
    r <- res[[cn]][res[[cn]]$gene %in% de_cazy, c("gene", "log2FoldChange", "padj")]
    data.frame(contraste = cn, r)
  }))
  fam1 <- aggregate(familia ~ gene, data = gene_fam, FUN = function(x) paste(sort(x), collapse = "+"))
  clase1 <- aggregate(clase ~ gene, data = gene_fam, FUN = function(x) paste(sort(unique(x)), collapse = "+"))
  hm <- merge(merge(hm, fam1, by = "gene"), clase1, by = "gene")
  ord <- unique(hm[order(hm$clase, hm$familia, hm$gene), c("gene", "familia")])
  hm$gene <- factor(hm$gene, levels = rev(ord$gene))
  lim <- 4
  hm$lfc <- pmax(pmin(hm$log2FoldChange, lim), -lim)
  p2 <- ggplot(hm, aes(contraste, gene, fill = lfc)) + geom_tile() +
    facet_grid(clase ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-lim, lim), na.value = "grey85",
                         name = "log2FC") +
    labs(x = NULL, y = "Genes CAZyme (agrupados por clase y familia)") +
    theme_bw(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.text.y = element_blank(),
          axis.ticks.y = element_blank(), panel.grid = element_blank())
  ggsave(file.path(dir_out, "mapa_calor_log2FC_CAZymes.pdf"), p2, width = 9, height = max(6, length(de_cazy) / 12))
  write.csv(unique(merge(ord, hm[, c("gene", "clase")], by = "gene")),
            file.path(dir_out, "mapa_calor_orden_genes.csv"), row.names = FALSE)
}

# ---- 6. Versiones para Materiales y Metodos --------------------------------
writeLines(capture.output(sessionInfo()), file.path(dir_out, "sessionInfo.txt"))
cat("\nListo. Resultados en:", normalizePath(dir_out), "\n")
