# RNA-class composition of the trimmed reads, per sample.
suppressPackageStartupMessages(library(ggplot2))

samples <- read.csv(snakemake@input$samples)
mirna <- read.delim(snakemake@input$mirna)
mirna$miRNA <- mirna$assigned_unique + mirna$assigned_merged

rows <- list()
for (path in snakemake@input$classes) {
  id <- sub("\\.tsv$", "", basename(path))
  d <- read.delim(path, header = FALSE, col.names = c("rna_class", "reads"))
  d$sample <- id
  rows[[id]] <- d
}
long <- do.call(rbind, rows)
long <- rbind(long, data.frame(rna_class = "miRNA", reads = mirna$miRNA, sample = mirna$sample))

# Reads that hit a hairpin outside a mature miRNA are few; they are part of the trimmed total
# and are shown with the other miRNA precursor reads.
extra <- data.frame(rna_class = "miRNA_precursor_other", reads = mirna$aligned_outside_mature,
                    sample = mirna$sample)
long <- aggregate(reads ~ rna_class + sample, data = rbind(long, extra), FUN = sum)

total <- aggregate(reads ~ sample, data = long, FUN = sum)
names(total)[2] <- "total"
long <- merge(long, total)
long$percent <- round(100 * long$reads / long$total, 2)
long <- merge(long, samples[, c("gsm", "condition")], by.x = "sample", by.y = "gsm")

lev <- c("miRNA", "miRNA_precursor_other", "tRNA", "Y_RNA", "rRNA", "snRNA", "snoRNA",
         "misc_RNA", "lncRNA", "other_ncRNA", "unassigned")
long$rna_class <- factor(long$rna_class, levels = lev)
long <- long[order(long$condition, long$sample, long$rna_class), ]
write.table(long[, c("sample", "condition", "rna_class", "reads", "percent")],
            snakemake@output$table, sep = "\t", quote = FALSE, row.names = FALSE)

pal <- c(miRNA = "#1b9e77", miRNA_precursor_other = "#a6dba0", tRNA = "#d95f02",
         Y_RNA = "#7570b3", rRNA = "#e7298a", snRNA = "#66a61e", snoRNA = "#e6ab02",
         misc_RNA = "#a6761d", lncRNA = "#1f78b4", other_ncRNA = "#b3b3b3",
         unassigned = "#e0e0e0")
p <- ggplot(long, aes(sample, percent, fill = rna_class)) +
  geom_col(width = 0.9) +
  facet_grid(. ~ condition, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal, name = "RNA class", drop = FALSE) +
  labs(x = NULL, y = "% of trimmed reads") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7))
ggsave(snakemake@output$plot, p, width = 9, height = 4.5, dpi = 150)
