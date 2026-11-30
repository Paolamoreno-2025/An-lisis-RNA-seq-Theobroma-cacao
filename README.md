# Análisis Transcriptómico (RNA-seq) a Nivel de Gen: *Theobroma cacao* – *Phytophthora palmivora* – *Trichoderma uncinatum*

Flujo de trabajo bioinformático en **R** para el análisis de expresión diferencial, enriquecimiento funcional (GO y KEGG), controles de sensibilidad y caracterización de familias génicas de defensa en *Theobroma cacao* (genoma de referencia Criollo V2, `GCF_000208745.1`) frente a la infección con *Phytophthora palmivora*, la inoculación con *Trichoderma uncinatum* y su interacción combinada.

---

## Diseño Experimental

El estudio evalúa **24 muestras** correspondientes a 8 condiciones experimentales (3 réplicas biológicas por condición):

* **Control (`C1–C3`):** Plantas control sin inocular.
* **Inoculación con *Trichoderma uncinatum*:** Días 7 (`T71–T73`), 8 (`T81–T83`) y 9 (`T91–T93`).
* **Infección con *Phytophthora palmivora*:** 24 h (`PP241–PP243`) y 48 h (`PP481–PP483`).
* **Tratamiento Combinado (*P. palmivora* + *T. uncinatum*):** 24 h (`PXT241–PXT243`) y 48 h (`PXT481–PXT483`).

### Contrastes Evaluados (11 comparaciones)
1. **Frente al Control (7 contrastes):** `Tricho_d7`, `Tricho_d8`, `Tricho_d9`, `Ppal_24h`, `Ppal_48h`, `Combinado_24h` y `Combinado_48h` vs. `Control`.
2. **Contrastes exploratorios (4 contrastes):** `Combinado_24h vs Ppal_24h`, `Combinado_48h vs Ppal_48h`, `Combinado_24h vs Tricho_d8` y `Combinado_48h vs Tricho_d9`.

---

## Estructura del Pipeline (9 Scripts)

| Orden | Script | Función en el Pipeline |
| :--- | :--- | :--- |
| **1** | `SCRIPT1_UNICO_expresion_diferencial_genes.R` | Importación de cuantificaciones de *Salmon* y agregación a nivel de gen (`tximport::summarizeToGene`). Modelado diferencial en `DESeq2` (`~ grupo`, filtro $\ge 10$ conteos en $\ge 3$ muestras, encogimiento `lfcShrink` tipo `"normal"`, DEGs con `padj < 0.05` y $|\log_2\text{FC}| > 1$). Genera PCA, *Volcano plots*, *MA plots*, gráficos de barras, *heatmaps* y análisis de sensibilidad excluyendo la réplica `T82` ($n = 23$). |
| **2** | `script0_QC_muestras_v3_gen.R` | Control de calidad (QC) sobre las 24 muestras y los objetos `dds`/`vsd`. Evalúa reparto porcentual de lecturas por especie (*T. cacao*, *P. palmivora*, *T. uncinatum*), contaminación cruzada ($> 0.1\%$), profundidad mínima en cacao ($\ge 10^6$ lecturas), PCA (`PC1–PC2` y `PC1–PC3`), distancias euclidianas intra-grupo (*outliers* $> 2\times$ mediana) y distancias de Cook. |
| **3** | `script3_preparar_anotacion_v5_gen.R` | Construye la matriz relacional `transcrito -> gen -> proteína` desde el GTF de cacao, formatea el proteoma FASTA para **eggNOG-mapper**, estandariza las tablas de los 11 contrastes y define el universo de genes codificantes expresados. |
| **4** | `script4b_topGO_v4_gen_dotplot.R` | Análisis de sobrerrepresentación (ORA) en Ontología Génica (BP, MF, CC) mediante `topGO` (algoritmo `"classic"`, prueba exacta de Fisher, `nodeSize = 5`, $\ge 3$ DEGs/término, ajuste Benjamini-Hochberg `p.adjust < 0.05`). Filtra términos GO exclusivos de metazoos y genera *dotplots*. |
| **5** | `script4c_resumen_GO_por_contraste.R` | Consolida y grafica el total de términos GO enriquecidos por contraste y dominio ontológico (`BP`, `MF`, `CC`) mediante barras apiladas y tablas integradas. |
| **6** | `script4c_v2_dos_figuras_GO.R` | Divide la síntesis de términos GO significativos en dos paneles comparativos: contrastes frente al Control y contrastes Combinados frente a *P. palmivora* y *T. uncinatum*, incluyendo el total de DEGs anotados con GO. |
| **7** | `script5_sensibilidad_enriquecimiento_v3_gen.R` | Controles de robustez y depuración funcional (`clusterProfiler::enricher`, `minGSSize = 5`, `maxGSSize = 500`): (A) compara ORA con y sin la familia *Pentatricopeptide Repeat* (PPR); (B) agrupa términos/rutas redundantes mediante índice de **Jaccard $\ge 0.5$**; (C) excluye rutas KEGG no vegetales; y (D) evalúa firmas compartidas de *Normalized Enrichment Score* (NES) en GSEA ($\ge 3$ contrastes) y correlaciones de Spearman. |
| **8** | `script4d_graficos_KEGG.R` | Genera visualizaciones específicas para rutas metabólicas KEGG (`KEGG_tcc` de *T. cacao*): *dotplots* divididos por dirección (`UP`/`DOWN`), resumen global por contraste y gráficos de barras de `NES` para GSEA. |
| **9** | `script7_genes_defensa_v3_gen.R` | Clasifica el repertorio inmunitario de *T. cacao* en 21 familias funcionales mediante dominios **PFAM** y nombres preferidos de `eggNOG` (PR-1 a PR-10, quitinasas GH18/GH19, peroxidasas clase III, PAL, chalcona sintasa, NLR/NB-ARC, TIR/RPW8, LysM, WRKY, JAZ/TIFY, lipoxigenasas, GST, lacasas, sintasas de celulosa y marcadores clave como *NPR1, EDS1, PAD4, RBOH, RIN4, SOBIR1, BAK1, FLS2, CERK1*). Evalúa sobrerrepresentación (prueba hipergeométrica, BH) y desplazamiento coordinado de expresión por familia (prueba de Wilcoxon sobre el estadístico de Wald). |

---

## Orden de Ejecución

1. `SCRIPT1_UNICO_expresion_diferencial_genes.R` *(genera `dds_cacao_gen.rds`, `vsd_cacao_gen.rds` y las tablas de expresión diferencial)*
2. `script0_QC_muestras_v3_gen.R` *(auditoría QC sobre los objetos `DESeq2` generados)*
3. `script3_preparar_anotacion_v5_gen.R` *(requiere la salida `.emapper.annotations` de `eggNOG-mapper` y caché de KEGG)*
4. `script4b_topGO_v4_gen_dotplot.R` $\rightarrow$ `script4c_resumen_GO_por_contraste.R` y `script4c_v2_dos_figuras_GO.R`
5. `script5_sensibilidad_enriquecimiento_v3_gen.R` $\rightarrow$ `script4d_graficos_KEGG.R`
6. `script7_genes_defensa_v3_gen.R`

---

## Entorno Computacional y Paquetes en R

* **R** ($\ge 4.2.0$)
* **Bioconductor:** `tximport`, `DESeq2`, `rtracklayer`, `EnhancedVolcano`, `topGO`, `GO.db`, `AnnotationDbi`, `clusterProfiler`.
* **CRAN:** `dplyr`, `ggplot2`, `ggrepel`, `pheatmap`, `RColorBrewer`, `gridExtra`.

> **Nota:** Antes de ejecutar los scripts, ajusta la ruta raíz en la variable `base` al directorio local donde residan los archivos de cuantificación (`Salmon`), el archivo de anotación genómica (`GTF`) y las salidas de `eggNOG-mapper`.
