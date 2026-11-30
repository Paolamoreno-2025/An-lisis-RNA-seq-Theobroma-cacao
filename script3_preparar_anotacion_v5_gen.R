# ============================================================
# SCRIPT 3 (v5, NIVEL DE GEN): Preparacion de la anotacion funcional de cacao
# Proyecto: RNA-seq Cacao / Trichoderma / Phytophthora
# ============================================================
# Que hace (R base, sin paquetes adicionales):
#   1. Construye la tabla transcrito -> gen -> proteina desde el GTF de cacao.
#   2. Prepara UN SOLO FASTA del proteoma completo para eggNOG-mapper
#      (si ya lo tienes de antes, no lo reescribe).
#   3. Lee los resultados de DESeq2 A NIVEL DE GEN (Script 1c) y los deja en el
#      formato que usan los Scripts 4, 5 y 7 (anotacion/resultados_gen_<contraste>.csv).
#      YA NO HAY COLAPSO DE ISOFORMAS: cada fila es un gen con su propio log2FC,
#      padj y estadistico de DESeq2.
#   4. Define el universo = genes analizados por DESeq2 (pasaron el filtro).
#   5. Copia a la carpeta nueva el eggNOG y la cache de KEGG de la carpeta
#      anterior (la anotacion no depende de la unidad de analisis).
#
# Requiere haber corrido el Script 1c (usa graficos_DESeq2/resultados_gen_DESeq2_*.csv).
# Todo se guarda en: .../Analisis_transcriptomico_oct12_NIVEL_GEN/anotacion
# ============================================================

# ------------------ 1. RUTAS (edita solo esta seccion) ------------------
base <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"

carpeta_salida     <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_resultados <- file.path(carpeta_salida, "graficos_DESeq2")
carpeta_anot       <- file.path(carpeta_salida, "anotacion")
carpeta_anot_prev  <- file.path(base, "Analisis_transcriptomico_oct12", "anotacion")  # solo para copiar eggNOG/KEGG
dir.create(carpeta_anot, recursive = TRUE, showWarnings = FALSE)

gtf_cacao <- file.path(base, "cocoa genomic.gtf")
faa_cacao <- file.path(base, "GCF_000208745.1_Criollo_cocoa_genome_V2_protein.faa.gz")

for (p in c(gtf_cacao, faa_cacao, carpeta_resultados)) {
  if (!file.exists(p)) stop("No existe: ", p)
}

abrir <- function(f) if (grepl("\\.gz$", f)) gzfile(f, "rt") else file(f, "rt")

# ------------------ 2. TABLA TRANSCRITO -> GEN -> PROTEINA ------------------
message("Leyendo el GTF de cacao...")
con <- abrir(gtf_cacao); lineas <- readLines(con); close(con)
lineas <- lineas[!startsWith(lineas, "#")]
feature <- sub("^[^\t]*\t[^\t]*\t([^\t]*)\t.*", "\\1", lineas)
lineas  <- lineas[feature %in% c("transcript", "CDS")]
feature <- feature[feature %in% c("transcript", "CDS")]
attrs   <- sub("^([^\t]*\t){8}", "", lineas)

valor_attr <- function(a, clave) {
  patron <- paste0('(^|; ?)', clave, ' "([^"]*)"')
  m <- regmatches(a, regexec(patron, a))
  vapply(m, function(x) if (length(x) >= 3 && nzchar(x[3])) x[3] else NA_character_, character(1))
}
geneid_ncbi <- function(a) {
  ok <- grepl("GeneID:[0-9]+", a)
  out <- rep(NA_character_, length(a))
  out[ok] <- sub(".*GeneID:([0-9]+).*", "\\1", a[ok])
  out
}

es_tx <- feature == "transcript"
tx_tab <- data.frame(
  transcript_id = valor_attr(attrs[es_tx], "transcript_id"),
  gene_id       = valor_attr(attrs[es_tx], "gene_id"),
  geneID_ncbi   = geneid_ncbi(attrs[es_tx]),
  producto      = valor_attr(attrs[es_tx], "product"),
  stringsAsFactors = FALSE
)
tx_tab <- tx_tab[!is.na(tx_tab$transcript_id), ]
tx_tab <- tx_tab[!duplicated(tx_tab$transcript_id), ]
# Si el GTF no trae db_xref GeneID, se deduce de gene_id tipo "LOC12345"
sin_id <- is.na(tx_tab$geneID_ncbi) & grepl("^LOC[0-9]+$", tx_tab$gene_id)
tx_tab$geneID_ncbi[sin_id] <- sub("^LOC", "", tx_tab$gene_id[sin_id])

cds <- data.frame(
  transcript_id = valor_attr(attrs[!es_tx], "transcript_id"),
  protein_id    = valor_attr(attrs[!es_tx], "protein_id"),
  stringsAsFactors = FALSE
)
cds <- cds[!is.na(cds$transcript_id) & !is.na(cds$protein_id), ]
cds <- cds[!duplicated(cds$transcript_id), ]

tx_tab$protein_id  <- cds$protein_id[match(tx_tab$transcript_id, cds$transcript_id)]
tx_tab$codificante <- !is.na(tx_tab$protein_id)

if (nrow(tx_tab) == 0 || all(is.na(tx_tab$gene_id)))
  stop("No se pudo leer transcript_id/gene_id del GTF. Revisa el formato.")
if (sum(tx_tab$codificante) == 0)
  stop("El GTF no tiene protein_id en las lineas CDS.")

write.csv(tx_tab, file.path(carpeta_anot, "tabla_transcrito_gen_proteina.csv"), row.names = FALSE)
cat(sprintf("\nTranscritos en el GTF: %d | genes: %d | transcritos con proteina: %d | sin proteina (p. ej. XR_): %d\n",
            nrow(tx_tab), length(unique(tx_tab$gene_id)),
            sum(tx_tab$codificante), sum(!tx_tab$codificante)))

# ------------------ 3. UN SOLO FASTA CON EL PROTEOMA COMPLETO ------------------
message("Leyendo el proteoma de cacao...")
con <- abrir(faa_cacao); l <- readLines(con); close(con)
es_h  <- startsWith(l, ">")
hdr   <- l[es_h]
grp   <- cumsum(es_h)
sec   <- vapply(split(l[!es_h], grp[!es_h]), paste, character(1), collapse = "")
sec   <- sec[match(as.character(seq_along(hdr)), names(sec))]
sec[is.na(sec)] <- ""
ids   <- sub("^>(\\S+).*", "\\1", hdr)

if (anyDuplicated(ids)) stop("Hay IDs de proteina duplicados en el FASTA.")

n_stop_final <- sum(grepl("\\*$", sec))
sec <- sub("\\*$", "", sec)                       # quita el codon de parada final
n_stop_int   <- sum(grepl("\\*", sec))
sec <- gsub("\\*", "X", sec)                      # parada interna -> X (poco frecuente)
vacias <- nchar(sec) == 0
if (any(vacias)) { hdr <- hdr[!vacias]; sec <- sec[!vacias]; ids <- ids[!vacias] }

escribir_fasta <- function(hdr, sec, f) {
  con <- file(f, "w"); on.exit(close(con))
  for (i in seq_along(hdr)) {
    n <- nchar(sec[i])
    cortes <- substring(sec[i], seq(1, n, 60), pmin(seq(60, n + 59, 60), n))
    writeLines(c(hdr[i], cortes), con)
  }
}
archivo_fasta <- file.path(carpeta_anot, "proteoma_cacao_completo_para_eggNOG.faa")
if (!file.exists(archivo_fasta)) escribir_fasta(hdr, sec, archivo_fasta) else
  message("El FASTA ya existe; no se reescribe: ", archivo_fasta)

pid_gtf <- unique(na.omit(tx_tab$protein_id))
cat(sprintf("\nProteoma: %d secuencias (paradas finales quitadas: %d; paradas internas -> X: %d; vacias omitidas: %d)\n",
            length(ids), n_stop_final, n_stop_int, sum(vacias)))
cat(sprintf("protein_id del GTF presentes en el FASTA: %d de %d | proteinas del FASTA sin transcrito en el GTF: %d\n",
            sum(pid_gtf %in% ids), length(pid_gtf), sum(!(ids %in% pid_gtf))))
if (sum(pid_gtf %in% ids) < 0.95 * length(pid_gtf))
  warning("Menos del 95% de los protein_id del GTF estan en el FASTA: revisa que sean la misma version del genoma.")

# ------------------ 4. RESULTADOS DE DESeq2 A NIVEL DE GEN ------------------
archivos <- list.files(carpeta_resultados, pattern = "^resultados_gen_DESeq2_.*\\.csv$", full.names = TRUE)
if (length(archivos) == 0) stop("No hay resultados_gen_DESeq2_*.csv en ", carpeta_resultados, ". Corre antes el Script 1c.")
message("Contrastes encontrados: ", length(archivos))

gen_codificante <- tapply(tx_tab$codificante, tx_tab$gene_id, any)
gen_ncbi <- tx_tab$geneID_ncbi[match(names(gen_codificante), tx_tab$gene_id)]
n_tx_gen <- table(tx_tab$gene_id)

resumen <- data.frame()
universo <- NULL
for (f in archivos) {
  nombre <- gsub("^resultados_gen_DESeq2_|\\.csv$", "", basename(f))
  d <- read.csv(f, stringsAsFactors = FALSE)
  faltan <- setdiff(c("gene", "baseMean", "log2FoldChange", "stat", "padj", "categoria"), colnames(d))
  if (length(faltan) > 0) stop(basename(f), " no tiene las columnas: ", paste(faltan, collapse = ", "))
  d <- d[!duplicated(d$gene), ]
  sin_gtf <- !(d$gene %in% names(gen_codificante))
  if (any(sin_gtf)) warning(basename(f), ": ", sum(sin_gtf), " genes no estan en el GTF; se omiten.")
  d <- d[!sin_gtf, ]

  g <- data.frame(
    gene_id        = d$gene,
    geneID_ncbi    = gen_ncbi[match(d$gene, names(gen_codificante))],
    codificante    = as.logical(gen_codificante[d$gene]),
    n_transcritos  = as.integer(n_tx_gen[d$gene]),
    categoria_gen  = d$categoria,          # UP / DOWN / NS (no existe MIXTO a nivel de gen)
    baseMean       = d$baseMean,
    log2FC_DEG     = d$log2FoldChange,     # log2FC encogido del GEN
    padj_DEG       = d$padj,
    stat_repr      = d$stat,               # estadistico de Wald del GEN (ranking de GSEA / Wilcoxon)
    stringsAsFactors = FALSE
  )
  write.csv(g, file.path(carpeta_anot, paste0("resultados_gen_", nombre, ".csv")), row.names = FALSE)
  if (is.null(universo)) universo <- g[, c("gene_id", "geneID_ncbi", "codificante")]

  deg_g <- g[g$categoria_gen %in% c("UP", "DOWN"), ]
  resumen <- rbind(resumen, data.frame(
    contraste = nombre,
    genes_analizados = nrow(g),
    genes_UP = sum(g$categoria_gen == "UP"),
    genes_DOWN = sum(g$categoria_gen == "DOWN"),
    genes_DEG_no_codificantes = sum(!deg_g$codificante)
  ))
}

write.csv(universo, file.path(carpeta_anot, "universo_genes_analizados.csv"), row.names = FALSE)
write.csv(resumen,  file.path(carpeta_anot, "resumen_DEGs_genes.csv"), row.names = FALSE)

cat("\n===== Genes diferencialmente expresados por contraste =====\n"); print(resumen, row.names = FALSE)
cat(sprintf("\nUniverso: %d genes analizados por DESeq2 (%d codificantes)\n",
            nrow(universo), sum(universo$codificante)))

# Copiar eggNOG y cache de KEGG desde la carpeta anterior (no dependen de la unidad)
for (nm in c("eggNOG_proteoma_completo_annotations.tabular", "KEGG_tcc_gen_ruta.csv",
             "KEGG_tcc_nombres_rutas.csv", "KEGG_tcc_fecha_descarga.txt")) {
  dest <- file.path(carpeta_anot, nm); orig <- file.path(carpeta_anot_prev, nm)
  if (!file.exists(dest) && file.exists(orig)) {
    file.copy(orig, dest); message("Copiado desde la carpeta anterior: ", nm)
  } else if (!file.exists(dest)) {
    message("AVISO: no existe ", nm, " ni aqui ni en la carpeta anterior (",
            if (grepl("eggNOG", nm)) "copialo a mano a la carpeta anotacion)" else "el Script 4 lo descargara)")
  }
}

# ------------------ 5. SIGUIENTE PASO ------------------
cat("\n=========================================================================\n")
cat(" SCRIPT 3 COMPLETADO\n")
cat(" Siguiente paso: correr eggNOG-mapper UNA sola vez con:\n")
cat("   ", archivo_fasta, "\n")
cat(" Guarda la salida (.emapper.annotations) en:\n")
cat("   ", carpeta_anot, "\n")
cat(" Anota version de eggNOG-mapper, base de datos y parametros para Metodos.\n")
cat("=========================================================================\n\n")

