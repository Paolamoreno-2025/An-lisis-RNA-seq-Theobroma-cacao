# =============================================================================
# SCRIPT 7 (v3, nivel de gen) - Genes de defensa de T. cacao por familia (dominio/anotacion),
#            con direccion y contraste
# -----------------------------------------------------------------------------
# Reemplaza al antiguo "Top DEGs y Genes de Defensa" (busqueda de palabras sueltas).
# Aqui cada familia se define por dominios PFAM (columna PFAMs de eggNOG), por
# palabras clave precisas en la descripcion y por nombre preferido; se cuenta a
# nivel de GEN. Para cada contraste y familia:
#   (a) cuantos genes diferenciales UP / DOWN hay y si la familia esta
#       sobrerrepresentada (hipergeometrica, universo = genes codificantes
#       analizados; BH entre familias dentro de cada contraste y direccion);
#   (b) desplazamiento global de la familia: mediana del estadistico (stat_repr)
#       de sus genes frente al resto (Wilcoxon, BH) -> detecta cambios coordinados
#       aunque pocos genes superen el umbral;
#   (c) tabla de genes diferenciales de cada familia, con log2FC y descripcion.
# IMPORTANTE: los nombres de dominio PFAM estan escritos como los reporta eggNOG
# (nombres, no PF#####). El script imprime cuantos genes tiene cada familia: si
# alguna sale con 0 o con un numero absurdo, avisame para ajustar el patron.
# v3 (NIVEL DE GEN): el log2FC y el padj de la tabla (c) son los del GEN en DESeq2
# (columnas log2FC_DEG, padj_DEG de Script 3 v5). Requiere haber corrido Script 1c y 3 v5.
# Incluye automaticamente los 11 contrastes presentes en anotacion/.
# Entradas: anotacion/ (eggNOG, tabla_transcrito_gen_proteina.csv,
#           universo_genes_analizados.csv, resultados_gen_*.csv)
# Salidas : anotacion/enriquecimiento/defensa/
# USO EN RSTUDIO: abrir y pulsar "Source".
# =============================================================================

base          <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
carpeta_anot   <- file.path(carpeta_salida, "anotacion")
archivo_eggnog <- file.path(carpeta_anot, "eggNOG_proteoma_completo_annotations.tabular")
alfa <- 0.05
if (!is.null(getOption("emapper_test_base"))) {
  base <- getOption("emapper_test_base")
  carpeta_salida <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")
  carpeta_anot <- file.path(carpeta_salida, "anotacion"); archivo_eggnog <- file.path(carpeta_anot, "eggnog_test.tabular")
}
carpeta_def <- file.path(carpeta_anot, "enriquecimiento", "defensa")
dir.create(carpeta_def, showWarnings = FALSE, recursive = TRUE)
tiene <- function(p) requireNamespace(p, quietly = TRUE)

# ------------------------- 1. Lectura -----------------------------------------
lin <- readLines(archivo_eggnog, warn = FALSE)
lin <- lin[grepl("^#query", lin) | !grepl("^#", lin)]; lin <- lin[nzchar(lin)]
ann <- read.delim(text = lin, sep = "\t", header = TRUE, quote = "", comment.char = "",
                  stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
colnames(ann)[1] <- "query"; ann <- ann[!duplicated(ann$query), ]
for (cc in c("PFAMs", "Description", "Preferred_name")) if (!cc %in% colnames(ann)) stop("Falta la columna ", cc)
tx <- read.csv(file.path(carpeta_anot, "tabla_transcrito_gen_proteina.csv"), stringsAsFactors = FALSE)
p2g <- unique(tx[!is.na(tx$protein_id), c("protein_id", "gene_id")])
ann$gene_id <- p2g$gene_id[match(ann$query, p2g$protein_id)]; ann <- ann[!is.na(ann$gene_id), ]
universo_cod <- read.csv(file.path(carpeta_anot, "universo_genes_analizados.csv"), stringsAsFactors = FALSE)
universo_cod <- universo_cod$gene_id[universo_cod$codificante]

# ------------------------- 2. Familias ----------------------------------------
# pf: nombres Pfam (coincidencia exacta de elemento); desc: expresion regular en Description;
# nom: nombres preferidos (coincidencia exacta). Un gen entra si CUALQUIERA de sus proteinas cumple.
fam <- list(
  list(f = "PR-1 / proteinas CAP",              pf = c("CAP")),
  list(f = "PR-2 beta-1,3-glucanasas",          pf = c("Glyco_hydro_17")),
  list(f = "PR-3/4/8/11 quitinasas (GH19)",     pf = c("Glyco_hydro_19")),
  list(f = "Quitinasas/like (GH18)",            pf = c("Glyco_hydro_18")),
  list(f = "Dominio hevea / quitina (Chitin_bind_1)", pf = c("Chitin_bind_1")),
  list(f = "PR-5 taumatinas",                   pf = c("Thaumatin")),
  list(f = "PR-10 / Bet v 1",                   pf = c("Bet_v_1")),
  list(f = "Peroxidasas clase III",             pf = c("peroxidase")),
  list(f = "Inhibidores de proteasas (Kunitz/cistatina)", pf = c("Kunitz_legume", "Cystatin")),
  list(f = "PAL (fenilalanina amonio-liasa)",   pf = c("Lyase_aromatic")),
  list(f = "Chalcona sintasa",                  pf = c("Chal_sti_synt_N", "Chal_sti_synt_C")),
  list(f = "NLR (NB-ARC)",                      pf = c("NB-ARC")),
  list(f = "TIR / RPW8",                        pf = c("TIR", "RPW8")),
  list(f = "Receptores LysM (quitina)",         pf = c("LysM")),
  list(f = "Factores WRKY",                     pf = c("WRKY")),
  list(f = "Represores JAZ (TIFY)",             pf = c("tify", "TIFY", "Tify")),
  list(f = "Lipoxigenasas (via JA)",            pf = c("Lipoxygenase")),
  list(f = "Glutation S-transferasas",          pf = c("GST_N", "GST_C", "GST_N_2", "GST_C_2", "GST_N_3", "GST_C_3")),
  list(f = "Lacasas/Cu-oxidasas (lignificacion)", pf = c("Cu-oxidase", "Cu-oxidase_2", "Cu-oxidase_3")),
  list(f = "Sintasas de celulosa",              pf = c("Cellulose_synt")),
  list(f = "Marcadores por nombre (NPR1, EDS1, PAD4, RBOH, PR1...)",
       nom = c("NPR1", "EDS1", "PAD4", "RBOHD", "RBOHF", "PR1", "PR5", "RIN4", "SOBIR1", "BAK1", "FLS2", "CERK1")))

pf_lista <- strsplit(ifelse(ann$PFAMs %in% c("", "-"), "", ann$PFAMs), ",", fixed = TRUE)
miembros <- lapply(fam, function(x) {
  i <- rep(FALSE, nrow(ann))
  if (!is.null(x$pf))  i <- i | vapply(pf_lista, function(v) any(v %in% x$pf), TRUE)
  if (!is.null(x$desc)) i <- i | grepl(x$desc, ann$Description, ignore.case = TRUE)
  if (!is.null(x$nom)) i <- i | ann$Preferred_name %in% x$nom
  intersect(unique(ann$gene_id[i]), universo_cod)
})
names(miembros) <- vapply(fam, function(x) x$f, "")
cat("== Genes por familia (en el universo analizado) ==\n"); print(lengths(miembros))
if (any(lengths(miembros) == 0))
  warning("Familias con 0 genes: revisa el nombre del dominio PFAM en tu anotacion: ",
          paste(names(miembros)[lengths(miembros) == 0], collapse = "; "))
miembros <- miembros[lengths(miembros) >= 3]
write.csv(do.call(rbind, lapply(names(miembros), function(f) data.frame(familia = f, gene_id = miembros[[f]]))),
          file.path(carpeta_def, "genes_por_familia.csv"), row.names = FALSE)
desc_gen <- tapply(ann$Description, ann$gene_id, function(v) paste(unique(substr(v, 1, 70))[1:min(2, length(unique(v)))], collapse = " | "))
nom_gen  <- tapply(ann$Preferred_name, ann$gene_id, function(v) { v <- unique(v[v != "-"]); if (length(v)) paste(v, collapse = ",") else "" })

# ------------------------- 3. Por contraste ------------------------------------
archivos <- list.files(carpeta_anot, pattern = "^resultados_gen_.*\\.csv$", full.names = TRUE)
contrastes <- gsub("^resultados_gen_|\\.csv$", "", basename(archivos)); names(archivos) <- contrastes
ora_res <- list(); shift_res <- list(); degs_fam <- list()
for (cn in contrastes) {
  g <- read.csv(archivos[[cn]], stringsAsFactors = FALSE)
  if (!all(c("log2FC_DEG", "padj_DEG") %in% colnames(g)))
    stop(basename(archivos[[cn]]), " no tiene log2FC_DEG/padj_DEG: vuelve a correr el Script 3 v5 antes del Script 7.")
  g <- g[g$codificante & g$gene_id %in% universo_cod, ]
  N <- nrow(g)
  for (dn in c("UP", "DOWN")) {
    deg <- g$gene_id[g$categoria_gen == dn]; n <- length(deg); out <- list()
    for (f in names(miembros)) {
      K <- length(intersect(miembros[[f]], g$gene_id)); k <- length(intersect(miembros[[f]], deg))
      p <- if (n > 0 && K > 0) phyper(k - 1, K, N - K, n, lower.tail = FALSE) else NA
      out[[f]] <- data.frame(contraste = cn, direccion = dn, familia = f, genes_familia = K, DEGs_familia = k,
                             DEGs_totales = n, enriquecimiento = if (K > 0 && n > 0) (k / n) / (K / N) else NA, pvalue = p)
      if (k > 0) {
        gg <- g[g$gene_id %in% intersect(miembros[[f]], deg), ]
        degs_fam[[length(degs_fam) + 1]] <- data.frame(contraste = cn, familia = f, direccion = dn, gene_id = gg$gene_id,
          log2FC = gg$log2FC_DEG, padj = gg$padj_DEG,
          nombre_preferido = nom_gen[gg$gene_id], descripcion = desc_gen[gg$gene_id], row.names = NULL)
      }
    }
    o <- do.call(rbind, out); o$p.adjust <- p.adjust(o$pvalue, "BH"); ora_res[[length(ora_res) + 1]] <- o
  }
  for (f in names(miembros)) {   # desplazamiento global
    en <- g$gene_id %in% miembros[[f]]; s <- g$stat_repr
    if (sum(en) >= 5 && sum(!en) >= 5 && !all(is.na(s)))
      shift_res[[length(shift_res) + 1]] <- data.frame(contraste = cn, familia = f, genes = sum(en),
        mediana_stat_familia = median(s[en], na.rm = TRUE), mediana_stat_resto = median(s[!en], na.rm = TRUE),
        pvalue = suppressWarnings(wilcox.test(s[en], s[!en])$p.value))
  }
}
ora_res <- do.call(rbind, ora_res); shift_res <- do.call(rbind, shift_res)
shift_res$p.adjust <- ave(shift_res$pvalue, shift_res$contraste, FUN = function(p) p.adjust(p, "BH"))
shift_res$direccion_desplazamiento <- ifelse(shift_res$mediana_stat_familia > shift_res$mediana_stat_resto, "arriba", "abajo")
degs_fam <- do.call(rbind, degs_fam)
write.csv(ora_res,   file.path(carpeta_def, "defensa_familias_ORA.csv"), row.names = FALSE)
write.csv(shift_res, file.path(carpeta_def, "defensa_familias_desplazamiento.csv"), row.names = FALSE)
write.csv(degs_fam,  file.path(carpeta_def, "defensa_genes_diferenciales.csv"), row.names = FALSE)

cat("\n== Familias sobrerrepresentadas entre los DEGs (p ajustado < 0.05) ==\n")
sg <- ora_res[!is.na(ora_res$p.adjust) & ora_res$p.adjust < alfa & ora_res$DEGs_familia >= 3, ]
if (nrow(sg)) print(sg[order(sg$contraste, sg$p.adjust), c("contraste", "direccion", "familia", "DEGs_familia", "genes_familia", "p.adjust")], row.names = FALSE) else cat("Ninguna.\n")
cat("\n== Familias con desplazamiento global significativo (Wilcoxon, p ajustado < 0.05) ==\n")
ss <- shift_res[shift_res$p.adjust < alfa, ]
if (nrow(ss)) print(ss[order(ss$contraste, ss$p.adjust), c("contraste", "familia", "genes", "direccion_desplazamiento", "p.adjust")], row.names = FALSE) else cat("Ninguna.\n")

# ------------------------- 4. Resumen DEGs por familia y mapa de calor ---------
res_tab <- aggregate(DEGs_familia ~ familia + contraste + direccion, data = ora_res, FUN = sum)
tabla_ancha <- reshape(res_tab, idvar = c("familia", "contraste"), timevar = "direccion", direction = "wide")
write.csv(tabla_ancha, file.path(carpeta_def, "defensa_resumen_DEGs_por_familia.csv"), row.names = FALSE)

if (tiene("ggplot2") && nrow(shift_res)) {
  library(ggplot2)
  d <- shift_res; d$delta <- d$mediana_stat_familia - d$mediana_stat_resto
  d$marca <- ifelse(d$p.adjust < alfa, "*", "")
  p <- try(ggplot(d, aes(contraste, familia, fill = delta)) + geom_tile(colour = "white") +
    geom_text(aes(label = marca), size = 4) +
    scale_fill_gradient2(low = "steelblue", mid = "white", high = "firebrick") +
    labs(x = NULL, y = NULL, fill = "Mediana stat\n(familia - resto)", caption = "* p ajustado < 0.05 (Wilcoxon, BH por contraste)") +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 45, hjust = 1)), silent = TRUE)
  if (!inherits(p, "try-error")) try(ggsave(file.path(carpeta_def, "defensa_desplazamiento_familias.png"), p, width = 10, height = 7, dpi = 300), silent = TRUE)
}
sink(file.path(carpeta_def, "versiones_software.txt")); print(sessionInfo()); sink()
cat("\nListo. Resultados en: ", carpeta_def, "\n")


versiones_software.txt
