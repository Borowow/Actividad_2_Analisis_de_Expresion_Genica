# Cuantificacion con featureCounts (basado en el script del tema 6)
# Para BAM alineados contra un TRANSCRIPTOMA (FASTA de transcritos)

# Instalar solo la primera vez:
# install.packages("BiocManager")
BiocManager::install(c("Rsubread", "Rsamtools", "Biostrings"))

library(Rsubread)
library(Rsamtools)
library(Biostrings)

# 1. Archivos (cambia las rutas si hace falta)
bam_files <- list.files("bam_files", pattern = "\\.bam$", full.names = TRUE)
fasta <- "Referencia.fasta"
stopifnot(length(bam_files) > 0, file.exists(fasta))

# 2. Transcritos presentes en los BAM, con su longitud
largos <- scanBamHeader(bam_files[1])[[1]]$targets

# 3. Relacion transcrito -> gen a partir de los encabezados del FASTA
enc <- names(readDNAStringSet(fasta))
tx <- sub("\\s.*$", "", enc)

# Encabezado: >ID GEN [organism=...] ...  (el gen es la segunda palabra)
gen <- setNames(sub("^\\S+\\s+(\\S+).*", "\\1", enc), tx)

if (!all(names(largos) %in% tx))
  stop("Los nombres de los BAM no estan en el FASTA: revisa la referencia")
if (anyNA(gen[names(largos)])) {
  print(head(enc))
  stop("No se reconoce el nombre del gen en estos encabezados")
}

# 4. Anotacion en formato SAF (reemplaza al GTF)
saf <- data.frame(GeneID = unname(gen[names(largos)]), Chr = names(largos),
                  Start = 1, End = unname(largos), Strand = "+")
print(head(saf))  # revisa que GeneID sean genes

# 5. Cuantificacion
pareadas <- TRUE

contar <- function(anotacion) {
  featureCounts(
    files = bam_files,
    annot.ext = anotacion,
    isGTFAnnotationFile = FALSE,
    useMetaFeatures = TRUE,
    isPairedEnd = pareadas,
    countReadPairs = pareadas,
    primaryOnly = TRUE,  # BWA: cada lectura se cuenta una sola vez
    nthreads = 4
  )
}

muestras <- sub("_sorted\\.bam$", "", basename(bam_files))

# 6. Matriz por gen (la que usa DESeq2)
fc <- contar(saf)
cuentas <- fc$counts
colnames(cuentas) <- muestras

# 7. Matriz por transcrito (orientativa: BWA asigna al azar entre isoformas)
saf_tx <- transform(saf, GeneID = Chr)
fc_tx <- contar(saf_tx)
cuentas_tx <- fc_tx$counts
colnames(cuentas_tx) <- muestras

# 8. Guardar y revisar
dir.create("resultados", showWarnings = FALSE)
write.csv(cuentas, "resultados/matriz_genes.csv")
write.csv(cuentas_tx, "resultados/matriz_transcritos.csv")
print(fc$stat)
print(cuentas)
