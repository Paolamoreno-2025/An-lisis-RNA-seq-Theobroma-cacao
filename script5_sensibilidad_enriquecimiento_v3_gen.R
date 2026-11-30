# v3 (NIVEL DE GEN): lee los resultados de DESeq2 por gen (Script 3 v5).
# =============================================================================
# v2: el ORA se ejecuta con clusterProfiler::enricher (misma prueba hipergeometrica; identico a la version previa).
# SCRIPT 5 (v2) - Controles de robustez del enriquecimiento funcional
# -----------------------------------------------------------------------------
# Preguntas que responde (Script 4 ya debe haberse corrido):
#  A. Que parte del enriquecimiento depende de la familia PPR (pentatricopeptide
#     repeat)? -> ORA repetido SIN los genes PPR y comparado con el original.
#  B. Que tan compartida es la respuesta entre los contrastes contra Control?
#     -> correlacion entre contrastes (estadistico por gen, con y sin PPR) y
#        matriz de NES (GSEA) de terminos que aparecen en varios contrastes.
#  C. Redundancia: terminos/rutas significativos que comparten (casi) los mismos
#     genes se agrupan en un solo "proceso" (Jaccard >= 0.5 entre genes DEG).
#  D. Marca las rutas KEGG de nombre animal/generico para revisarlas.
#
# Entradas: las mismas del Script 4 + enriquecimiento/GSEA_completo.csv
# Salidas (carpeta anotacion/enriquecimiento/sensibilidad):
#   genes_PPR.csv, resumen_con_sin_PPR.csv, comparacion_con_sin_PPR.csv,
#   ORA_significativo_agrupado_{con,sin}_PPR.csv,
#   correlacion_contrastes_{con,sin}_PPR.csv, firma_compartida_NES.csv,
#   heatmap_NES_compartido.png
# USO EN RSTUDIO: abrir y pulsar "Source".
# =============================================================================

base          <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_anot   <- file.path(carpeta_salida, "anotacion")
carpeta_enr    <- file.path(carpeta_anot, "enriquecimiento")
archivo_eggnog <- file.path(carpeta_anot, "eggNOG_proteoma_completo_annotations.tabular")
min_gs <- 5; max_gs <- 500; min_count <- 3; alfa <- 0.05
jaccard_corte <- 0.5      # umbral para agrupar terminos redundantes
min_contrastes_firma <- 3 # un termino es "compartido" si es significativo en >= 3 contrastes vs Control
patron_ruta_revisar <- "Lysosome|Phagocytosis|Efferocytosis|Phagosome|Integrated stress response"

if (!is.null(getOption("emapper_test_base"))) {   # solo pruebas internas
  base <- getOption("emapper_test_base")
  carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
  carpeta_anot <- file.path(carpeta_salida, "anotacion")
  carpeta_enr <- file.path(carpeta_anot, "enriquecimiento")
  archivo_eggnog <- file.path(carpeta_anot, "eggnog_test.tabular")
}
carpeta_sens <- file.path(carpeta_enr, "sensibilidad")
dir.create(carpeta_sens, showWarnings = FALSE, recursive = TRUE)
tiene <- function(p) requireNamespace(p, quietly = TRUE)
if (!file.exists(archivo_eggnog)) stop("No encuentro: ", archivo_eggnog)
if (!(tiene("GO.db") && tiene("AnnotationDbi")))
  warning("GO.db no esta instalado: GO sin propagacion ni separacion BP/MF/CC.")
hay_godb <- tiene("GO.db") && tiene("AnnotationDbi")

# ------------------------- 1. Lectura (igual que Script 4) -------------------
lin <- readLines(archivo_eggnog, warn = FALSE)
lin <- lin[grepl("^#query", lin) | !grepl("^#", lin)]; lin <- lin[nzchar(lin)]
ann <- read.delim(text = lin, sep = "\t", header = TRUE, quote = "", comment.char = "",
                  stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
colnames(ann)[1] <- "query"; ann <- ann[!duplicated(ann$query), ]
vacio <- function(x) is.na(x) | x %in% c("", "-")
tx <- read.csv(file.path(carpeta_anot, "tabla_transcrito_gen_proteina.csv"), stringsAsFactors = FALSE)
prot2gen <- unique(tx[!is.na(tx$protein_id), c("protein_id", "gene_id", "geneID_ncbi")])
ann$gene_id <- prot2gen$gene_id[match(ann$query, prot2gen$protein_id)]
ann <- ann[!is.na(ann$gene_id), ]
universo_all <- read.csv(file.path(carpeta_anot, "universo_genes_analizados.csv"), stringsAsFactors = FALSE)
universo_cod <- universo_all$gene_id[universo_all$codificante]

# ------------------------- 2. Genes PPR --------------------------------------
es_ppr <- grepl("pentatricopeptide", ann$Description, ignore.case = TRUE) |
  (("PFAMs" %in% colnames(ann)) & grepl("(^|,)PPR", ann$PFAMs))
genes_ppr <- unique(ann$gene_id[es_ppr])
genes_ppr_uni <- intersect(genes_ppr, universo_cod)
write.csv(data.frame(gene_id = genes_ppr, en_universo = genes_ppr %in% universo_cod),
          file.path(carpeta_sens, "genes_PPR.csv"), row.names = FALSE)
cat(sprintf("Genes PPR (Description 'pentatricopeptide' o dominio PPR): %d | en el universo analizado: %d (%.1f%% de %d)\n",
            length(genes_ppr), length(genes_ppr_uni), 100 * length(genes_ppr_uni) / length(universo_cod),
            length(universo_cod)))

# ------------------------- 3. Conjuntos de terminos (igual que Script 4) -----
sp <- strsplit(ifelse(vacio(ann$GOs), "", ann$GOs), ",", fixed = TRUE)
go_long <- unique(data.frame(gene = rep(ann$gene_id, lengths(sp)), term = unlist(sp), stringsAsFactors = FALSE))
go_long <- go_long[grepl("^GO:[0-9]{7}$", go_long$term), ]
info_go <- data.frame(ID = character(), Description = character(), ONTOLOGY = character())
if (hay_godb) {
  suppressPackageStartupMessages(library(GO.db))
  anc <- c(as.list(GOBPANCESTOR), as.list(GOMFANCESTOR), as.list(GOCCANCESTOR))
  tt <- unique(go_long$term)
  exp_t <- lapply(tt, function(t) { a <- anc[[t]]; if (is.null(a)) t else unique(c(t, a)) }); names(exp_t) <- tt
  exp_t <- lapply(exp_t, function(v) setdiff(v, "all"))
  go_long <- unique(data.frame(gene = rep(go_long$gene, lengths(exp_t[go_long$term])),
                               term = unlist(exp_t[go_long$term], use.names = FALSE), stringsAsFactors = FALSE))
  info_go <- suppressMessages(AnnotationDbi::select(GO.db, keys = unique(go_long$term),
                              columns = c("TERM", "ONTOLOGY"), keytype = "GOID"))
  colnames(info_go) <- c("ID", "Description", "ONTOLOGY"); info_go <- info_go[!duplicated(info_go$ID), ]
}
go_long <- go_long[!go_long$term %in% c("GO:0008150", "GO:0003674", "GO:0005575") & go_long$gene %in% universo_cod, ]

excluir_ruta <- function(id) { n <- suppressWarnings(as.integer(id))
  (n >= 1100 & n <= 1240) | (n >= 5000 & n <= 5999) | (n >= 4610 & n <= 4999 & !n %in% c(4626, 4712)) }
spk <- strsplit(ifelse(vacio(ann$KEGG_Pathway), "", ann$KEGG_Pathway), ",", fixed = TRUE)
kegg_egg <- unique(data.frame(gene = rep(ann$gene_id, lengths(spk)), term = unlist(spk), stringsAsFactors = FALSE))
kegg_egg <- kegg_egg[grepl("^ko[0-9]{5}$", kegg_egg$term), ]
kegg_egg <- kegg_egg[!excluir_ruta(sub("^ko", "", kegg_egg$term)) & kegg_egg$gene %in% universo_cod, ]
kegg_tcc <- NULL; nombres_ruta <- NULL
f1 <- file.path(carpeta_anot, "KEGG_tcc_gen_ruta.csv"); f2 <- file.path(carpeta_anot, "KEGG_tcc_nombres_rutas.csv")
if (file.exists(f1) && file.exists(f2)) {
  kegg_tcc <- read.csv(f1, stringsAsFactors = FALSE); nombres_ruta <- read.csv(f2, stringsAsFactors = FALSE)
  kegg_tcc <- kegg_tcc[!excluir_ruta(sub("^tcc", "", kegg_tcc$term)), ]
  kegg_tcc$gene <- prot2gen$gene_id[match(kegg_tcc$geneID_ncbi, prot2gen$geneID_ncbi)]
  kegg_tcc <- unique(kegg_tcc[!is.na(kegg_tcc$gene) & kegg_tcc$gene %in% universo_cod, c("gene", "term")])
} else message("No hay cache KEGG tcc: corre antes el Script 4 con internet.")
nom_kegg <- function(ids) { out <- ids
  if (!is.null(nombres_ruta)) { m <- match(ids, nombres_ruta$ID); out[!is.na(m)] <- nombres_ruta$Description[m[!is.na(m)]] }; out }

conjuntos <- list()
if (hay_godb) for (o in c("BP", "MF", "CC")) conjuntos[[paste0("GO_", o)]] <- go_long[go_long$term %in% info_go$ID[info_go$ONTOLOGY == o], ] else
  conjuntos[["GO"]] <- go_long
if (!is.null(kegg_tcc)) conjuntos[["KEGG_tcc"]] <- kegg_tcc
conjuntos[["KEGG_eggNOG"]] <- kegg_egg

if (!requireNamespace("clusterProfiler", quietly = TRUE))
  stop("El ORA usa clusterProfiler::enricher: instala clusterProfiler (BiocManager::install('clusterProfiler')).")
ora <- function(deg, t2g, nombres = NULL) {
  # ORA = prueba hipergeometrica de una cola, ejecutada con clusterProfiler::enricher
  # (universo = genes con anotacion en la base evaluada; conjuntos de min_gs a max_gs genes;
  #  BH sobre los terminos probados de esta combinacion contraste x direccion x base)
  universo <- unique(t2g$gene)
  deg <- intersect(deg, universo)
  N <- length(universo); n <- length(deg)
  if (n == 0) return(NULL)
  e <- suppressMessages(clusterProfiler::enricher(
         deg, universe = universo,
         TERM2GENE = data.frame(term = t2g$term, gene = t2g$gene),
         pvalueCutoff = 1, qvalueCutoff = 1, pAdjustMethod = "BH",
         minGSSize = min_gs, maxGSSize = max_gs))
  if (is.null(e) || nrow(e@result) == 0) return(NULL)
  r <- e@result
  kk <- as.integer(r$Count); KK <- as.integer(sub("/.*", "", r$BgRatio))
  genes <- vapply(strsplit(r$geneID, "/", fixed = TRUE), function(v) paste(sort(v), collapse = "/"), "")
  data.frame(ID = r$ID,
             GeneRatio = paste0(kk, "/", n), BgRatio = paste0(KK, "/", N),
             enriquecimiento = (kk / n) / (KK / N),
             pvalue = r$pvalue, p.adjust = r$p.adjust,
             Count = kk, DEGs_con_anotacion = n, Universo = N,
             geneID = genes, stringsAsFactors = FALSE)
}
archivos <- list.files(carpeta_anot, pattern = "^resultados_gen_.*\\.csv$", full.names = TRUE)
contrastes <- gsub("^resultados_gen_|\\.csv$", "", basename(archivos)); names(archivos) <- contrastes

correr_ora <- function(excluir = character()) {
  out <- list()
  for (cn in contrastes) {
    g <- read.csv(archivos[[cn]], stringsAsFactors = FALSE)
    for (dirn in c("UP", "DOWN")) {
      deg <- setdiff(g$gene_id[g$categoria_gen == dirn & g$codificante], excluir)
      for (s in names(conjuntos)) {
        t2g <- conjuntos[[s]]; t2g <- t2g[!t2g$gene %in% excluir, ]
        r <- ora(deg, t2g); if (is.null(r)) next
        r$contraste <- cn; r$direccion <- dirn; r$base <- s
        r$Description <- if (grepl("^GO", s)) info_go$Description[match(r$ID, info_go$ID)] else nom_kegg(r$ID)
        r$significativo <- r$p.adjust < alfa & r$Count >= min_count
        out[[length(out) + 1]] <- r
      }
    }
  }
  do.call(rbind, out)
}

# ------------------------- 4. A. ORA con y sin PPR ----------------------------
cat("\n== A. ORA con y sin genes PPR ==\n")
r_con <- correr_ora(); r_sin <- correr_ora(excluir = genes_ppr)
clave <- function(r) paste(r$contraste, r$direccion, r$base, r$ID, sep = "|")
sig_con <- clave(r_con[r_con$significativo, ]); sig_sin <- clave(r_sin[r_sin$significativo, ])
todas <- union(sig_con, sig_sin)
comp <- data.frame(clave = todas, stringsAsFactors = FALSE)
pp <- do.call(rbind, strsplit(todas, "|", fixed = TRUE)); colnames(pp) <- c("contraste", "direccion", "base", "ID")
comp <- cbind(as.data.frame(pp, stringsAsFactors = FALSE),
              estado = ifelse(todas %in% sig_con & todas %in% sig_sin, "se mantiene",
                       ifelse(todas %in% sig_con, "solo con PPR (depende de PPR)", "solo sin PPR (aparece al quitar PPR)")))
comp$Description <- r_con$Description[match(todas, clave(r_con))]
comp$Description[is.na(comp$Description)] <- r_sin$Description[match(todas[is.na(comp$Description)], clave(r_sin))]
comp$p.adjust_con_PPR <- r_con$p.adjust[match(todas, clave(r_con))]
comp$p.adjust_sin_PPR <- r_sin$p.adjust[match(todas, clave(r_sin))]
comp <- comp[order(comp$contraste, comp$direccion, comp$base, comp$estado, comp$p.adjust_con_PPR), ]
write.csv(comp, file.path(carpeta_sens, "comparacion_con_sin_PPR.csv"), row.names = FALSE)
res_sum <- aggregate(estado ~ contraste + direccion + base, data = comp, FUN = function(x)
  paste0("mantiene=", sum(x == "se mantiene"), "; solo_con_PPR=", sum(grepl("^solo con", x)),
         "; nuevos_sin_PPR=", sum(grepl("^solo sin", x))))
write.csv(res_sum, file.path(carpeta_sens, "resumen_con_sin_PPR.csv"), row.names = FALSE)
print(table(comp$estado))
cat("\nPor contraste/direccion (solo GO_BP y KEGG_tcc):\n")
print(res_sum[res_sum$base %in% c("GO_BP", "GO", "KEGG_tcc"), ], row.names = FALSE)

# ------------------------- 5. C. Agrupacion de terminos redundantes ----------
agrupar <- function(r) {
  s <- r[r$significativo, ]; if (!nrow(s)) return(NULL)
  s$grupo <- NA_character_; s$representante <- NA_character_
  for (cn in unique(s$contraste)) for (dn in unique(s$direccion)) for (b in unique(s$base)) {
    i <- which(s$contraste == cn & s$direccion == dn & s$base == b); if (!length(i)) next
    i <- i[order(s$p.adjust[i])]; sets <- strsplit(s$geneID[i], "/", fixed = TRUE); asign <- rep(NA_integer_, length(i))
    for (a in seq_along(i)) {
      if (!is.na(asign[a])) next
      asign[a] <- a
      for (bb in seq_along(i)) if (bb != a && is.na(asign[bb])) {
        j <- length(intersect(sets[[a]], sets[[bb]])) / length(union(sets[[a]], sets[[bb]]))
        if (j >= jaccard_corte) asign[bb] <- a
      }
    }
    s$representante[i] <- s$Description[i][asign]
    s$grupo[i] <- paste0(cn, "|", dn, "|", b, "|G", asign)
  }
  s <- s[order(s$contraste, s$direccion, s$base, s$grupo, s$p.adjust), ]
  s$ruta_a_revisar <- grepl(patron_ruta_revisar, s$Description)
  s[, c("contraste", "direccion", "base", "grupo", "representante", "ID", "Description", "GeneRatio",
        "enriquecimiento", "p.adjust", "Count", "ruta_a_revisar", "geneID")]
}
ag_con <- agrupar(r_con); ag_sin <- agrupar(r_sin)
write.csv(ag_con, file.path(carpeta_sens, "ORA_significativo_agrupado_con_PPR.csv"), row.names = FALSE)
write.csv(ag_sin, file.path(carpeta_sens, "ORA_significativo_agrupado_sin_PPR.csv"), row.names = FALSE)
cat(sprintf("\nTerminos significativos (con PPR): %d en %d grupos no redundantes\n",
            nrow(ag_con), length(unique(ag_con$grupo))))
cat(sprintf("Terminos significativos (sin PPR): %d en %d grupos no redundantes\n",
            nrow(ag_sin), length(unique(ag_sin$grupo))))

# ------------------------- 6. B. Firma compartida -----------------------------
cat("\n== B. Respuesta compartida entre contrastes ==\n")
vs_ctrl <- grep("_vs_Control$", contrastes, value = TRUE)
mat <- NULL
for (cn in contrastes) {
  g <- read.csv(archivos[[cn]], stringsAsFactors = FALSE); g <- g[g$codificante & !is.na(g$stat_repr), ]
  v <- setNames(g$stat_repr, g$gene_id)
  if (is.null(mat)) mat <- data.frame(gene_id = names(v), v, stringsAsFactors = FALSE) else
    mat <- merge(mat, data.frame(gene_id = names(v), v), by = "gene_id", all = TRUE)
  colnames(mat)[ncol(mat)] <- cn
}
rownames(mat) <- mat$gene_id; mat$gene_id <- NULL
cor_con <- cor(mat[, vs_ctrl], method = "spearman", use = "pairwise.complete.obs")
cor_sin <- cor(mat[!rownames(mat) %in% genes_ppr, vs_ctrl], method = "spearman", use = "pairwise.complete.obs")
write.csv(round(cor_con, 3), file.path(carpeta_sens, "correlacion_contrastes_con_PPR.csv"))
write.csv(round(cor_sin, 3), file.path(carpeta_sens, "correlacion_contrastes_sin_PPR.csv"))
cat("Correlacion de Spearman del estadistico por gen entre contrastes vs Control (todos los genes):\n")
print(round(cor_con, 2))
cat("\nSin genes PPR:\n"); print(round(cor_sin, 2))

f_gsea <- file.path(carpeta_enr, "GSEA_completo.csv")
if (file.exists(f_gsea)) {
  gs <- read.csv(f_gsea, stringsAsFactors = FALSE)
  gs <- gs[gs$contraste %in% vs_ctrl & gs$base %in% c("GO_BP", "GO", "KEGG_tcc"), ]
  sg <- gs[gs$p.adjust < alfa, ]
  agg <- do.call(rbind, lapply(split(sg, paste(sg$base, sg$ID)), function(x)
    data.frame(base = x$base[1], ID = x$ID[1], Description = x$Description[1],
               n_contrastes_sig = length(unique(x$contraste)),
               n_positivos = sum(x$NES > 0), n_negativos = sum(x$NES < 0), stringsAsFactors = FALSE)))
  agg <- agg[agg$n_contrastes_sig >= min_contrastes_firma, ]
  if (!is.null(agg) && nrow(agg)) {
    agg$signo <- ifelse(agg$n_positivos == 0, "negativo", ifelse(agg$n_negativos == 0, "positivo", "mixto"))
    for (cn in vs_ctrl) {
      x <- gs[gs$contraste == cn, ]
      agg[[cn]] <- ifelse(x$p.adjust[match(paste(agg$base, agg$ID), paste(x$base, x$ID))] < alfa,
                          round(x$NES[match(paste(agg$base, agg$ID), paste(x$base, x$ID))], 2), NA)
    }
    agg <- agg[order(-agg$n_contrastes_sig, agg$base, agg$Description), ]
    write.csv(agg, file.path(carpeta_sens, "firma_compartida_NES.csv"), row.names = FALSE)
    cat(sprintf("\nTerminos GSEA significativos (q<%.2f) en >= %d de %d contrastes vs Control: %d\n",
                alfa, min_contrastes_firma, length(vs_ctrl), nrow(agg)))
    print(head(agg[, c("base", "Description", "n_contrastes_sig", "signo")], 15), row.names = FALSE)
    if (tiene("ggplot2")) {
      library(ggplot2)
      top <- head(agg, 30)
      long <- do.call(rbind, lapply(vs_ctrl, function(cn) data.frame(
        term = paste0(top$Description, " [", top$base, "]"), contraste = cn, NES = top[[cn]])))
      long$term <- factor(long$term, levels = rev(unique(long$term)))
      p <- try(ggplot(long, aes(contraste, term, fill = NES)) + geom_tile(colour = "white") +
        scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick", na.value = "grey90") +
        labs(x = NULL, y = NULL, fill = "NES (q<0.05)") + theme_minimal(base_size = 9) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)), silent = TRUE)
      if (!inherits(p, "try-error"))
        try(ggsave(file.path(carpeta_sens, "heatmap_NES_compartido.png"), p, width = 9, height = 8, dpi = 300), silent = TRUE)
    }
  } else cat("\nNingun termino GSEA es significativo en >= ", min_contrastes_firma, " contrastes.\n")
} else cat("\nNo hay GSEA_completo.csv: se omite la matriz de NES (corre el Script 4 con clusterProfiler).\n")

sink(file.path(carpeta_sens, "versiones_software.txt")); print(sessionInfo()); sink()
cat("\nListo. Resultados en: ", carpeta_sens, "\n")
