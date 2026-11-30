# ============================================================
# SCRIPT 0 (v3, NIVEL DE GEN): CONTROL DE CALIDAD DE LAS 24 MUESTRAS
# Proyecto: RNA-seq cacao / Trichoderma / P. palmivora
#
# Que cambia respecto a la v2 (a nivel de transcrito):
#  PARTE A (reparto por especie, contaminacion cruzada, lecturas de cacao,
#           tasa de mapeo): NO depende de la unidad de analisis. Las lecturas
#           totales por especie son las mismas sumando transcritos o genes, asi
#           que se leen las tablas por especie del Script 1 original
#           (Analisis_transcriptomico_oct12/tablas_expresion) y los resultados
#           ya obtenidos siguen siendo validos.
#  PARTE B (PCA, distancias, outliers): ahora se hace sobre el MISMO objeto que
#           usa la expresion diferencial a nivel de gen (dds_cacao_gen.rds y
#           vsd_cacao_gen.rds del Script 1c), con su normalizacion y filtro.
#           Asi el QC describe exactamente los datos que entran a DESeq2.
#  Extras: genes detectados por muestra, factores de tamano, Cook por muestra,
#          PCA PC1-PC3.
#
# Orden: correr DESPUES del Script 1c (necesita los .rds). No modifica nada.
# Salidas -> Analisis_transcriptomico_oct12_NIVEL_GEN/QC
#   QC_reparto_por_especie.csv / .png, QC_contaminacion_cruzada.csv,
#   QC_lecturas_cacao.csv, QC_tasa_mapeo.csv (si existe lecturas_entrada.csv),
#   QC_genes_por_muestra.csv, QC_distancias_dentro_grupo.csv,
#   PCA_gen_QC.png, PCA_gen_QC_PC1_PC3.png, heatmap_distancias_gen_QC.png,
#   QC_cooks_por_muestra.png
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(DESeq2)
  library(ggplot2); library(ggrepel); library(pheatmap)
})

# ------------------ 1. RUTAS (edita solo esta seccion) ------------------
base <- "D:/Backup 28 de enero 25/Documents/Doctorado/Proyecto de tesis/Objetivo 4"
base_oct12   <- file.path(base, "Analisis_transcriptomico_oct12")             # analisis anterior (transcrito)
base_gen     <- file.path(base, "Analisis_transcriptomico_oct12_NIVEL_GEN")   # analisis a nivel de gen

# Parte A: tablas por especie del Script 1 original (conteos por transcrito)
carpeta_tablas <- file.path(base_oct12, "tablas_expresion")
# Parte B: objetos de DESeq2 a nivel de gen (Script 1c)
archivo_dds <- file.path(base_gen, "dds_cacao_gen.rds")
archivo_vsd <- file.path(base_gen, "vsd_cacao_gen.rds")

carpeta_salida <- file.path(base_gen, "QC")
dir.create(carpeta_salida, recursive = TRUE, showWarnings = FALSE)

# OPCIONAL: CSV con columnas sample,reads_entrada (lecturas tras BBDuk, de MultiQC).
archivo_lecturas_entrada <- file.path(base_oct12, "lecturas_entrada.csv")

# ------------------ 2. DISENO (24 muestras) ------------------
coldata <- data.frame(
  sample = c("C1","C2","C3","T71","T72","T73","T81","T82","T83","T91","T92","T93",
             "PP241","PP242","PP243","PP481","PP482","PP483",
             "PXT241","PXT242","PXT243","PXT481","PXT482","PXT483"),
  grupo = rep(c("Control","Tricho_d7","Tricho_d8","Tricho_d9",
                "Ppal_24h","Ppal_48h","Combinado_24h","Combinado_48h"), each = 3)
)
rownames(coldata) <- coldata$sample
coldata$grupo <- factor(coldata$grupo, levels = unique(coldata$grupo))
stopifnot(nrow(coldata) == 24)

tiene_phyto  <- setNames(coldata$grupo %in% c("Ppal_24h","Ppal_48h","Combinado_24h","Combinado_48h"), coldata$sample)
tiene_tricho <- setNames(coldata$grupo %in% c("Tricho_d7","Tricho_d8","Tricho_d9","Combinado_24h","Combinado_48h"), coldata$sample)

# ------------------ 3. CRITERIOS DE EXCLUSION (definidos a priori) ------------------
# Mantener los MISMOS umbrales de la v2 para que el QC sea comparable y reportarlos en Metodos.
umbral_contaminacion <- 0.001  # >0.1% de lecturas de una especie ausente => revisar
min_lecturas_cacao   <- 1e6    # lecturas de cacao por muestra
factor_outlier       <- 2      # distancia media a su grupo > 2x la mediana global

# ================== PARTE A: QC por especie (independiente de la unidad) ==================
leer_conteos <- function(especie) {
  f <- file.path(carpeta_tablas, paste0("conteos_crudos_", especie, ".csv"))
  if (!file.exists(f)) stop("No existe: ", f, "\nCorre antes el Script 1 original (seccion 5b).")
  d <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  faltan <- setdiff(coldata$sample, colnames(d))
  if (length(faltan) > 0) stop("Faltan muestras en ", basename(f), ": ", paste(faltan, collapse = ", "))
  as.matrix(d[, coldata$sample])
}
tot_cacao <- colSums(leer_conteos("cacao"))
tot_phyto <- colSums(leer_conteos("phytophthora"))
tot_trich <- colSums(leer_conteos("trichoderma"))

reparto <- bind_rows(
  data.frame(sample = coldata$sample, especie = "cacao",        lecturas = tot_cacao[coldata$sample]),
  data.frame(sample = coldata$sample, especie = "phytophthora", lecturas = tot_phyto[coldata$sample]),
  data.frame(sample = coldata$sample, especie = "trichoderma",  lecturas = tot_trich[coldata$sample])
) %>%
  mutate(grupo = coldata[sample, "grupo"]) %>%
  group_by(sample) %>% mutate(pct = 100 * lecturas / sum(lecturas)) %>% ungroup()
reparto$sample <- factor(reparto$sample, levels = coldata$sample)
write.csv(reparto, file.path(carpeta_salida, "QC_reparto_por_especie.csv"), row.names = FALSE)

p_rep <- ggplot(reparto, aes(sample, pct, fill = especie)) +
  geom_col() + theme_bw() + ylab("% de lecturas cuantificadas") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(carpeta_salida, "QC_reparto_por_especie.png"), p_rep, width = 11, height = 5, dpi = 300)

contam <- reparto %>%
  dplyr::filter((especie == "phytophthora" & !tiene_phyto[as.character(sample)]) |
                (especie == "trichoderma"  & !tiene_tricho[as.character(sample)])) %>%
  mutate(proporcion = pct / 100, alerta = proporcion > umbral_contaminacion)
write.csv(contam, file.path(carpeta_salida, "QC_contaminacion_cruzada.csv"), row.names = FALSE)
cat("\nMuestras con una especie detectada donde NO deberia estar (>", 100 * umbral_contaminacion, "%):\n", sep = "")
print(as.data.frame(contam %>% dplyr::filter(alerta)))

lect_cacao <- reparto %>% dplyr::filter(especie == "cacao") %>% dplyr::select(sample, grupo, lecturas)
lect_cacao$bajo_umbral <- lect_cacao$lecturas < min_lecturas_cacao
write.csv(lect_cacao, file.path(carpeta_salida, "QC_lecturas_cacao.csv"), row.names = FALSE)
cat("\nMuestras con menos de", min_lecturas_cacao, "lecturas de cacao:\n")
print(as.data.frame(lect_cacao %>% dplyr::filter(bajo_umbral)))

if (file.exists(archivo_lecturas_entrada)) {
  ent <- read.csv(archivo_lecturas_entrada)
  tot <- reparto %>% group_by(sample) %>% summarise(lect_cuantificadas = sum(lecturas)) %>%
    mutate(sample = as.character(sample))
  tasa <- merge(ent, tot, by = "sample")
  tasa$tasa_mapeo_pct <- 100 * tasa$lect_cuantificadas / tasa$reads_entrada
  write.csv(tasa, file.path(carpeta_salida, "QC_tasa_mapeo.csv"), row.names = FALSE)
  message("Tasa de mapeo calculada (lecturas cuantificadas / lecturas de entrada).")
} else {
  message("No se encontro ", archivo_lecturas_entrada, ": se omite la tasa de mapeo.")
}

# ================== PARTE B: QC a nivel de GEN (mismo objeto que DESeq2) ==================
if (!file.exists(archivo_dds) || !file.exists(archivo_vsd))
  stop("Faltan dds_cacao_gen.rds / vsd_cacao_gen.rds en ", base_gen, ": corre antes el Script 1c.")
dds <- readRDS(archivo_dds)
vsd <- readRDS(archivo_vsd)
stopifnot(identical(sort(colnames(dds)), sort(coldata$sample)))
message("Genes de cacao en el analisis (tras el filtro del Script 1c): ", nrow(dds))

# B1. Tamano de biblioteca a nivel de gen, genes detectados y factores de tamano
cnt <- counts(dds)
# Con DESeqDataSetFromTximport DESeq2 usa una MATRIZ de factores de normalizacion
# (corrige por longitud promedio de isoformas) y sizeFactors(dds) queda vacio.
# Se resume con la media geometrica por muestra; si hubiera sizeFactors, se usan esos.
sf <- sizeFactors(dds)
if (!is.null(sf)) {
  fac <- as.numeric(sf[colnames(cnt)])
} else {
  nf <- normalizationFactors(dds)
  fac <- apply(nf[, colnames(cnt), drop = FALSE], 2, function(x) exp(mean(log(x))))
}
tab_gen <- data.frame(sample = colnames(cnt),
                      grupo = coldata[colnames(cnt), "grupo"],
                      conteos_totales_genes = colSums(cnt),
                      genes_con_conteo_ge10 = colSums(cnt >= 10),
                      factor_normalizacion = as.numeric(fac))
write.csv(tab_gen, file.path(carpeta_salida, "QC_genes_por_muestra.csv"), row.names = FALSE)
cat("\nGenes con >=10 conteos y factor de tamano por muestra (resumen):\n")
print(summary(tab_gen[, c("conteos_totales_genes", "genes_con_conteo_ge10", "factor_normalizacion")]))

# B2. PCA (blind = TRUE, igual que en el Script 1c) y PC1-PC3
pca <- plotPCA(vsd, intgroup = "grupo", returnData = TRUE, ntop = 500)
pv <- round(100 * attr(pca, "percentVar"))
p <- ggplot(pca, aes(PC1, PC2, color = grupo, label = name)) +
  geom_point(size = 3) + geom_text_repel(size = 3, max.overlaps = 30) +
  xlab(paste0("PC1: ", pv[1], "%")) + ylab(paste0("PC2: ", pv[2], "%")) +
  theme_bw() + ggtitle("PCA de cacao a nivel de gen (24 muestras, blind = TRUE)")
ggsave(file.path(carpeta_salida, "PCA_gen_QC.png"), p, width = 8, height = 6, dpi = 300)

mat_v <- assay(vsd)
top500 <- order(apply(mat_v, 1, var), decreasing = TRUE)[1:min(500, nrow(mat_v))]
pc <- prcomp(t(mat_v[top500, ]))
pvar <- round(100 * summary(pc)$importance[2, 1:3])
d13 <- data.frame(PC1 = pc$x[, 1], PC3 = pc$x[, 3], name = rownames(pc$x),
                  grupo = coldata[rownames(pc$x), "grupo"])
p13 <- ggplot(d13, aes(PC1, PC3, color = grupo, label = name)) +
  geom_point(size = 3) + geom_text_repel(size = 3, max.overlaps = 30) +
  xlab(paste0("PC1: ", pvar[1], "%")) + ylab(paste0("PC3: ", pvar[3], "%")) +
  theme_bw() + ggtitle("PCA de cacao a nivel de gen: PC1 vs PC3")
ggsave(file.path(carpeta_salida, "PCA_gen_QC_PC1_PC3.png"), p13, width = 8, height = 6, dpi = 300)

# B3. Distancias entre muestras y criterio de outlier
dist_m <- as.matrix(dist(t(mat_v)))
pheatmap(dist_m,
         annotation_col = data.frame(grupo = coldata$grupo, row.names = coldata$sample),
         main = "Distancias entre muestras (VST, genes)",
         filename = file.path(carpeta_salida, "heatmap_distancias_gen_QC.png"), width = 10, height = 9)

dentro <- sapply(coldata$sample, function(s) {
  mates <- setdiff(rownames(coldata)[coldata$grupo == coldata[s, "grupo"]], s)
  mean(dist_m[s, mates])
})
tab_out <- data.frame(sample = names(dentro), grupo = coldata[names(dentro), "grupo"],
                      dist_media_a_su_grupo = as.numeric(dentro))
tab_out$razon_vs_mediana <- tab_out$dist_media_a_su_grupo / median(tab_out$dist_media_a_su_grupo)
tab_out$posible_outlier <- tab_out$razon_vs_mediana > factor_outlier
write.csv(tab_out, file.path(carpeta_salida, "QC_distancias_dentro_grupo.csv"), row.names = FALSE)
cat("\nMuestras marcadas por distancia (> ", factor_outlier, "x la mediana):\n", sep = "")
print(tab_out %>% dplyr::filter(posible_outlier))
cat("\nRazon vs mediana de T82 y de sus companeras (T81, T83):\n")
print(tab_out[tab_out$sample %in% c("T81", "T82", "T83"), ], row.names = FALSE)

# B4. Distancias de Cook por muestra (diagnostico estandar de DESeq2 para replicas atipicas)
if ("cooks" %in% assayNames(dds)) {
  png(file.path(carpeta_salida, "QC_cooks_por_muestra.png"), width = 2000, height = 1100, res = 200)
  par(mar = c(8, 5, 3, 1))
  boxplot(log10(assays(dds)[["cooks"]]), range = 0, las = 2, ylab = "log10(distancia de Cook)",
          main = "Distancias de Cook por muestra (genes)")
  dev.off()
} else message("El dds no trae distancias de Cook; se omite el grafico.")

cat("\nQC finalizado. Resultados en:", carpeta_salida, "\n")
sessionInfo()
