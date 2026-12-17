




# ------------------------------------------------------------------------------
# 1. Configuración inicial
# ------------------------------------------------------------------------------

#if (!require("BiocManager", quietly = TRUE)){ # Verificamos si el paquete está instalado sin cargarlo,
  install.packages("BiocManager") # Si no está, se instala.
  BiocManager::install("DESeq2", force = TRUE)} # Instalamos el programa que vamos a utilizar para realizar el análisis diferencial de genes
library(DESeq2)

#if(!require(ggplot2)){
  install.packages("ggplot2")
  library(ggplot2)
#}
  dir.create("bam_files", showWarnings = FALSE)
# ------------------------------------------------------------------------------
### BONUS desde BAM ### Cuidado!!!! son casi 50Gb de datos
# ------------------------------------------------------------------------------
  install.packages("RCurl")
  library(RCurl)
 
  BiocManager::install("Rsubread")
  library(Rsubread)

  BiocManager::install("Biostrings")
  library(Biostrings)
## Descargar los ficheros bam proyecto

# Carpeta de trabajo
dir.create("bam_files", showWarnings = FALSE)

# Lista de URLs de BAM y BAI del estudio ERP019920
bam_files <- list.files("bam_files", pattern = "C://Users/boris/Documents", full.names = TRUE)

## Comprobamos que todos los ficheros se han descargado
list.files("bam_files")

## Descargamos la anotación de homo sapiens de GenCode (fichero de anotación gtf)
library(Biostrings)
fasta <- readDNAStringSet("C://Users/boris/Documents/Referencia.fasta")
fasta


#R.utils::gunzip("Referencia.fasta")

#Realizamos el paso de cuantificación, con featureCounts
hdr <- names(fasta)

saf <- data.frame(
  GeneID = sapply(strsplit(hdr, " "), `[`, 2),   # gen, p. ej. ADCY3
  Chr    = sub(" .*", "", hdr),                  # transcrito, p. ej. NM_004036.5
  Start  = 1,
  End    = width(fasta),
  Strand = "+"
)

fc <- featureCounts(
  files = bam_files,
  annot.ext = "gencode.v44.annotation.gtf",
  isGTFAnnotationFile = TRUE,
  GTF.attrType = "gene_id",
  useMetaFeatures = TRUE,
  nthreads = 8
)

## Y finalmente obtenemos la matriz de conteos
counts <- fc$counts
colnames(counts) <- basename(bam_files)
