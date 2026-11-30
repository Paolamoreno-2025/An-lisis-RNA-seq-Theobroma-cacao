# =============================================================================
# SCRIPT 4b (v3, NIVEL DE GEN) - Enriquecimiento GO con topGO
# -----------------------------------------------------------------------------
# Es el bloque GO de tu Script 7 antiguo (topGO, algoritmo "classic", prueba exacta
# de Fisher, nodeSize = 5, BH sobre TODOS los terminos evaluados, filtro de
# terminos GO exclusivos de metazoos), pero ahora:
#   - la unidad es el GEN (resultados_gen_<contraste>.csv del Script 3 v5);
#   - el universo son los genes codificantes analizados por DESeq2 que tienen
#     al menos un GO en eggNOG (anotacion DIRECTA; topGO propaga por el grafo GO);
#   - corre en los 11 contrastes que encuentre.
# El enriquecimiento con clusterProfiler (ORA y GSEA, GO y KEGG) sigue en el Script 4.
# Salidas (anotacion/enriquecimiento/topGO):
#   topGO_<ONT>_<UP|DOWN>_<contraste>.csv, topGO_consolidado_todos.csv, graficos PNG
# USO EN RSTUDIO: abrir y pulsar "Source".
# =============================================================================

base           <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_anot   <- file.path(carpeta_salida, "anotacion")
archivo_eggnog <- file.path(carpeta_anot, "eggNOG_proteoma_completo_annotations.tabular")
carpeta_tg     <- file.path(carpeta_anot, "enriquecimiento", "topGO")
dir.create(carpeta_tg, showWarnings = FALSE, recursive = TRUE)

algoritmo <- "classic"   # igual que tu Script 7 antiguo; "weight01" es la alternativa de topGO
nodeSize  <- 5
alfa      <- 0.05
min_deg   <- 3

for (p in c("topGO", "GO.db", "AnnotationDbi"))
  if (!requireNamespace(p, quietly = TRUE))
    stop("Instala ", p, ": BiocManager::install('", p, "')")
suppressPackageStartupMessages({ library(topGO); library(ggplot2) })
if (!file.exists(archivo_eggnog)) stop("No encuentro: ", archivo_eggnog)
vacio <- function(x) is.na(x) | x %in% c("", "-")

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
      tb$contraste <- cn; tb$direccion <- dn; tb$ontologia <- ont
      write.csv(tb, file.path(carpeta_tg, sprintf("topGO_%s_%s_%s.csv", ont, dn, cn)), row.names = FALSE)
      todos[[length(todos) + 1]] <- tb

      top <- head(tb[order(tb$p.adjust), ], 15)
      p <- ggplot(top, aes(x = reorder(Term, -p.adjust), y = -log10(p.adjust))) +
        geom_col(fill = c(BP = "seagreen", MF = "steelblue", CC = "goldenrod")[[ont]]) +
        coord_flip() + theme_bw(base_size = 10) +
        labs(title = sprintf("topGO %s - %s (%s)", ont, cn, dn), x = NULL, y = "-log10(p.adjust)")
      ggsave(file.path(carpeta_tg, sprintf("Plot_topGO_%s_%s_%s.png", ont, dn, cn)), p, width = 9, height = 6, dpi = 300)
    }
  }
}
if (length(todos)) write.csv(do.call(rbind, todos), file.path(carpeta_tg, "topGO_consolidado_todos.csv"), row.names = FALSE)
if (length(resumen)) write.csv(do.call(rbind, resumen), file.path(carpeta_tg, "topGO_resumen.csv"), row.names = FALSE)
sink(file.path(carpeta_tg, "versiones_software.txt")); print(sessionInfo()); sink()
cat("\nListo. topGO (", algoritmo, ", Fisher, nodeSize ", nodeSize, ") en: ", carpeta_tg, "\n", sep = "")
