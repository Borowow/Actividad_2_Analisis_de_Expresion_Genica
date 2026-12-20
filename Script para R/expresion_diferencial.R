# Expresion diferencial: Obeso2 vs Normopeso
# Correr despues de cuantificacion_featurecounts.R (usa el objeto "cuentas")
install.packages(c("ggplot2", "ggrepel", "pheatmap"))
install.packages("ggplot2")
install.packages("BiocManager")
BiocManager::install("DESeq2")

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)
dir.create("resultados", showWarnings = FALSE)

# 1. Grupos
obesos <- c("MargeSimpson", "PattyBouvier", "SelmaBouvier")
m <- data.frame(row.names = colnames(cuentas),
                grupo = factor(ifelse(colnames(cuentas) %in% obesos,
                                      "Obeso2", "Normopeso"),
                               levels = c("Normopeso", "Obeso2")))
print(m)

# 2. DESeq2
dds <- DESeqDataSetFromMatrix(round(cuentas), m, ~ grupo)
dds <- estimateSizeFactors(dds)
print(sizeFactors(dds))  # deben estar cerca de 1

# Los datos varian muy poco entre replicas y el ajuste habitual puede fallar;
# en ese caso se usa la dispersion estimada para cada gen
dds <- tryCatch(DESeq(dds), error = function(e) {
  message("Se usa la dispersion por gen: ", conditionMessage(e))
  d <- estimateDispersionsGeneEst(dds)
  dispersions(d) <- mcols(d)$dispGeneEst
  nbinomWaldTest(d)
})

res <- as.data.frame(results(dds, contrast = c("grupo", "Obeso2", "Normopeso"),
                             alpha = 0.05))
res$gen <- rownames(res)
res$estado <- "Sin cambio"
sig <- !is.na(res$padj) & res$padj < 0.05
res$estado[sig & res$log2FoldChange > 0.58] <- "Sube"    # 1.5 veces
res$estado[sig & res$log2FoldChange < -0.58] <- "Baja"
res <- res[order(res$padj), ]
write.csv(res, "resultados/DE_Obeso2_vs_Normopeso.csv", row.names = FALSE)
print(res[res$estado != "Sin cambio", c("gen", "log2FoldChange", "padj")])

#Guardar la matriz normalizada
normalizadas <- counts(dds, normalized = TRUE)
write.csv(round(normalizadas, 2), "resultados/matriz_normalizada.csv")
print(sizeFactors(dds))

# 3. Volcano plot
res$y <- -log10(pmax(res$padj, 1e-300))
volcan <- ggplot(res, aes(log2FoldChange, y, color = estado)) +
  geom_point(size = 2.5) +
  geom_text_repel(data = subset(res, estado != "Sin cambio"),
                  aes(label = gen), max.overlaps = Inf, show.legend = FALSE) +
  geom_vline(xintercept = c(-0.58, 0.58), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_color_manual(values = c(Baja = "steelblue", Sube = "firebrick",
                                "Sin cambio" = "grey60")) +
  labs(title = "Obeso2 vs Normopeso", x = "log2 fold change",
       y = "-log10 p ajustado", color = NULL) +
  theme_minimal(base_size = 14)
print(volcan)
ggsave("resultados/volcano.png", volcan, width = 8, height = 6, dpi = 300, bg = "white")

# 4. PCA y heatmap (escala log2 de conteos normalizados)
logn <- log2(counts(dds, normalized = TRUE) + 1)

p <- prcomp(t(logn))
var_exp <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
pca <- ggplot(data.frame(p$x, m, muestra = rownames(m)),
              aes(PC1, PC2, color = grupo, label = muestra)) +
  geom_point(size = 4) +
  geom_text_repel(show.legend = FALSE) +
  labs(x = paste0("PC1 (", var_exp[1], " %)"), y = paste0("PC2 (", var_exp[2], " %)")) +
  theme_minimal(base_size = 14)
print(pca)
ggsave("resultados/pca.png", pca, width = 7, height = 5, dpi = 300, bg = "white")

genes_de <- res$gen[res$estado != "Sin cambio"]
pheatmap(logn[genes_de, ], annotation_col = m, main = "Genes diferenciales (log2)",
         filename = "resultados/heatmap.png", width = 7, height = 6)
print(pheatmap)
