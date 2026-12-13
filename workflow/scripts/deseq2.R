# Differential expression of miRNAs between colorectal cancer and controls.
suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
})

cfg <- snakemake@config$deseq

counts <- as.matrix(read.delim(snakemake@input$counts, row.names = 1, check.names = FALSE))
coldata <- read.csv(snakemake@input$samples, row.names = "gsm")
coldata <- coldata[colnames(counts), ]
coldata$condition <- relevel(factor(coldata$condition), ref = "control")
coldata$sex <- factor(coldata$sex)

# 1. Filter. miRNAs with almost no reads carry no information, and every extra test makes the
#    multiple-testing correction stricter. Filtering is done without looking at the groups.
keep <- rowSums(counts >= cfg$min_count) >= cfg$min_samples
n_before <- nrow(counts)
counts <- counts[keep, ]

# 2. Model. DESeq2 fits a negative binomial GLM per miRNA. Size factors correct for library
#    depth, dispersion estimates are shrunk across miRNAs (useful with 12 vs 12 samples), and
#    the design adjusts for sex before testing the condition effect (Wald test).
dds <- DESeqDataSetFromMatrix(counts, coldata, design = as.formula(cfg$design))
dds <- DESeq(dds, quiet = TRUE)

# 3. Multiple testing. Testing m miRNAs at p < 0.05 yields about 0.05 * m false positives even
#    if nothing is real. Benjamini-Hochberg controls the false discovery rate: among miRNAs
#    with padj < alpha, the expected share of false positives is at most alpha.
#    independentFiltering is switched off so that padj is plain BH over all tested miRNAs.
res <- results(dds, contrast = c("condition", "CRC", "control"), alpha = cfg$alpha,
               independentFiltering = FALSE)
tab <- as.data.frame(res)
tab$mirna <- rownames(tab)
tab$p_bonferroni <- p.adjust(tab$pvalue, method = "bonferroni")
tab <- tab[order(tab$pvalue), c("mirna", "baseMean", "log2FoldChange", "lfcSE", "stat",
                                "pvalue", "padj", "p_bonferroni")]
write.csv(tab, snakemake@output$table, row.names = FALSE)

# 4. PCA on variance-stabilised counts: do samples separate by condition, sex, or something
#    we did not record (batch)?
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
pca <- plotPCA(vsd, intgroup = c("condition", "sex"), returnData = TRUE)
pv <- round(100 * attr(pca, "percentVar"))
p <- ggplot(pca, aes(PC1, PC2, colour = condition, shape = sex)) + geom_point(size = 3) +
  labs(x = paste0("PC1 (", pv[1], "%)"), y = paste0("PC2 (", pv[2], "%)")) + theme_bw()
ggsave(snakemake@output$pca, p, width = 6, height = 4.5, dpi = 150)

# 5. p-value histogram: flat = no signal, peak near 0 = signal, other shapes = model problem.
p <- ggplot(tab, aes(pvalue)) + geom_histogram(breaks = seq(0, 1, 0.05), fill = "grey40", colour = "white") +
  labs(x = "raw p-value", y = "miRNAs") + theme_bw()
ggsave(snakemake@output$pvals, p, width = 5, height = 4, dpi = 150)

# 6. Volcano plot: effect size against significance.
tab$sig <- !is.na(tab$padj) & tab$padj < cfg$alpha
p <- ggplot(tab, aes(log2FoldChange, -log10(pvalue), colour = sig)) + geom_point(alpha = 0.7) +
  geom_text_repel(data = head(tab, 10), aes(label = gsub("hsa-", "", mirna)), size = 3, colour = "black") +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick"), name = paste("FDR <", cfg$alpha)) +
  labs(x = "log2 fold change (CRC vs control)", y = "-log10 p-value") + theme_bw()
ggsave(snakemake@output$volcano, p, width = 6, height = 4.5, dpi = 150)

# 7. Plain-text summary, including the two miRNAs the original study reported as decreased.
published <- tab[grepl("miR-125a-5p|miR-1343-3p", tab$mirna), ]
sink(snakemake@output$summary)
cat("miRNAs before filter:", n_before, "\nmiRNAs tested:", nrow(tab), "\n")
cat("raw p < 0.05:", sum(tab$pvalue < 0.05, na.rm = TRUE),
    " (expected by chance alone:", round(0.05 * nrow(tab)), ")\n")
cat("Benjamini-Hochberg FDR <", cfg$alpha, ":", sum(tab$sig), "\n")
cat("Bonferroni < 0.05:", sum(tab$p_bonferroni < 0.05, na.rm = TRUE), "\n\n")
cat("miRNAs reported as decreased in cancer by Yuan et al. 2016:\n")
print(published, row.names = FALSE)
sink()
