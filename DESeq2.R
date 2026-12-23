library(DESeq2)
library(data.table)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(RColorBrewer)

dds <- DESeq("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/results/dds_prefiltered.rds")
head(metadata)
head(counts_df)
counts_df <- fread("scratch/Omics_in_practice/cschambergen/projects/brbseq/projects/downstream/data/gene_counts.tsv", data.table = FALSE, check.names = FALSE)
metadata <- fread("scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/metadata/sample_metadata.tsv", data.table = FALSE)
gene_ids <- counts_df[[1]]
counts <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts) <- gene_ids
mode(counts) <- "numeric"
counts_df <- fread("scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/data/gene_counts.tsv", data.table = FALSE, check.names = FALSE)
metadata <- fread("scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/metadata/sample_metadata.tsv", data.table = FALSE)
gene_ids <- counts_df[[1]]
counts <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts) <- gene_ids
mode(counts) <- "numeric"

counts_df <- fread("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/data/gene_counts.tsv", data.table = FALSE, check.names = FALSE)
metadata <- fread("scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/metadata/sample_metadata.tsv", data.table = FALSE)                   gene_ids <- counts_df[[1]]
counts <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts) <- gene_ids
mode(counts) <- "numeric"

metadata <- fread("scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/metadata/sample_metadata.tsv", data.table = FALSE)
metadata <- fread("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/metadata/sample_metadata.tsv", data.table = FALSE)
gene_ids <- counts_df[[1]]
head(gene_ids)
rownames(counts) <- gene_ids

counts_df <- fread("/scratch/Omics_in_practice/cschambergen/projects/brbseq/results/counts_annotated.txt") 
head(counts_df)
gene_ids <- counts_df[[26]]
counts <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(counts) <- gene_ids
head(counts)
mode(counts) <- "numeric"
head(counts)
head(counts, 20)
counts <- counts[!grepl("^NA", rownames(counts)), ]
head(counts)
 counts <- counts[!grepl("NA", rownames(counts)), ]

head(counts)
counts <- counts[!grepl("<NA>", rownames(counts)), ]

head(counts)
head(counts, 20)
counts <- counts[!is.na(rownames(counts)), ]
head(counts)
counts  <- counts[, -ncol(counts)]
head(counts, 20) 
gene_ids <- counts[[1]]
head(gene_ids)
gene_ids <- counts[[0]]
gene_ids <- counts_df[[25]]
head(gene_ids)
gene_ids <- counts_df[[26]]
head(gene_ids)
gene_ids <- gene_ids[!is.na(gene_ids)]
head(gene_ids)
savehistory("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/scripts/DESeq2.R"
)
mode(counts) <- "numeric"
stopifnot(!anyDuplicated(rownames(counts)))
stopifnot(!anyDuplicated(metadata$sample))
stopifnot(all(counts >= 0))
stopifnot(all(counts == round(counts)))
stopifnot(setequal(colnames(counts), metadata$sample))
anyDuplicated(counts)
duplicated_genes <- rownames(counts)[duplicated(rownames(counts))]

print(duplicated_genes)
counts$LINC03021
counts["LINC0302"", ]
counts["LINC0302", ]

counts["LINC03021", ]
counts[which(rownames(counts) == "LINC03021"), ]
 counts[which(rownames(counts) == "SMN1"), ]

 counts[which(rownames(counts) == "BAZ2B"), ]

rownames(counts) <- make.unique(rownames(counts), sep = "_")
head(rownames(counts))
counts[which(rownames(counts) == "BAZ2B"), ]

counts[which(rownames(counts) == "BAZ2B_2"), ]

counts[which(rownames(counts) == "BAZ2B_1"), ]

stopifnot(!anyDuplicated(rownames(counts)))
stopifnot(!anyDuplicated(metadata$sample))
stopifnot(all(counts >= 0))
stopifnot(all(counts == round(counts)))
stopifnot(setequal(colnames(counts), metadata$sample))
head(metadata$sample)
head(metadata)
nano metadata
colnames(counts) <- gsub("X", "", colnames(counts))
head(counts)
stopifnot(!anyDuplicated(rownames(counts)))
stopifnot(!anyDuplicated(metadata$sample))
stopifnot(all(counts >= 0))
stopifnot(all(counts == round(counts)))
stopifnot(setequal(colnames(counts), metadata$sample))
metadata <- metadata[match(colnames(counts), metadata$sample), ]
stopifnot(identical(colnames(counts), metadata$sample))
rownames(metadata) <- metadata$sample
colnames(counts)
metadata$sample
colnames(counts) <- as.character(as.numeric(colnames(counts)))
metadata <- metadata[match(colnames(counts), metadata$sample), ]
stopifnot(identical(colnames(counts), metadata$sample))
rownames(metadata) <- metadata$sample
colnames(counts)
metadata$sample <- as.character(metadata$sample)
metadata$sample
metadata <- metadata[match(colnames(counts), metadata$sample), ]
stopifnot(identical(colnames(counts), metadata$sample))
rownames(metadata) <- metadata$sample
savehistory("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/scripts"/DESeq2.R")
 savehistory("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/scripts/DESeq2.R")

metadata$condition <- factor(metadata$condition)
metadata$condition <- relevel(metadata$condition, ref = "Control")
head(metadata)
metadata$condition <- factor(metadata$condition)
metadata$condition <- relevel(metadata$condition, ref = "untreated")
dds <- DESeqDataSetFromMatrix(
countData = counts,
colData = metadata,
design = ~ condition)

keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
cat("Genes retained:", nrow(dds), "\n")
dds <- DESeq(dds)
resultsNames(dds)
res <- results(
dds,
contrast = c("condition", "4d", "untreated"),
alpha = 0.05
)
summary(res)
res_shrunk <- lfcShrink(
dds,
contrast = c("condition", "4d", "untreated"),
res = res,
type = "apeglm"
)
resultsNames(dds)
res_shrunk <- lfcShrink(
dds,
coef = "condition_4d_vs_untreated",
type = "apeglm"
)

head(res_shrunk)
res_df <- as.data.frame(res_shrunk)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]
fwrite(res_df, "/scratch/Omics_in_practice/cschambergen/projects/downstream/results/DE_4d_vs_Untreated.tsv", sep = "\t", na = "NA")
res_df <- as.data.frame(res_shrunk)
res_df$gene_id <- rownames(res_df)
res_df <- res_df[order(res_df$padj, na.last = TRUE), ]
fwrite(res_df, "/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/results/DE_4d_vs_Untreated.tsv", sep = "\t", na = "NA")

savehistory("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/scripts/DESeq2.R"
)
padj_cutoff <- 0.05
lfc_cutoff <- 1
res_df$status <- "Not significant"
res_df$status[!is.na(res_df$padj) & res_df$padj < padj_cutoff &
res_df$log2FoldChange >= lfc_cutoff] <- "Higher in Treatment"
res_df$status[!is.na(res_df$padj) & res_df$padj < padj_cutoff &
res_df$log2FoldChange <= -lfc_cutoff] <- "Lower in Treatment"
table(res_df$status)
pdf("figures/MA_4d_vs_Untreated.pdf", width = 7, height = 5)
plotMA(res_shrunk, alpha = 0.05, ylim = c(-5, 5),
main = "4d versus Untreated")
dev.off()
pdf("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/figures/MA_4d_vs_Untreated.pdf", width = 7, height = 5)
plotMA(res_shrunk, alpha = 0.05, ylim = c(-5, 5),
main = "4d versus Untreated")
dev.off()

plot_df <- res_df
plot_df$minus_log10_padj <- -log10(pmax(plot_df$padj, .Machine$double.xmin))
plot_df$minus_log10_padj[is.na(plot_df$padj)] <- NA_real_
label_pool <- subset(plot_df, status != "Not significant" & !is.na(padj))
label_genes <- head(label_pool[order(label_pool$padj), ], 12)
p_volcano <- ggplot(plot_df, aes(log2FoldChange, minus_log10_padj, color = status)) +
geom_point(alpha = 0.65, size = 1.4, na.rm = TRUE) +
geom_vline(xintercept = c(-lfc_cutoff, lfc_cutoff), linetype = 2) +
geom_hline(yintercept = -log10(padj_cutoff), linetype = 2) +
scale_color_manual(values = c(
"Lower in Treatment" = "#377EB8",
"Not significant" = "grey70",
"Higher in Treatment" = "#E41A1C")) +
geom_text_repel(data = label_genes, aes(label = gene_id),
size = 3, max.overlaps = Inf, show.legend = FALSE) +
labs(title = "4d versus Untreated",
x = "Shrunken log2 fold change",
y = expression(-log[10](adjusted~p)), color = NULL) +
theme_bw()
ggsave("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/figures/volcano_4d_vs_Untreated.pdf", p_volcano,
width = 7.5, height = 6)
ggsave("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/figures/volcano_4d_vs_Untreated.png", p_volcano,
width = 7.5, height = 6, dpi = 300)
gene_to_plot <- "GENE_ID"
count_df <- plotCounts(dds, gene = gene_to_plot,
intgroup = c("condition", "batch"), returnData = TRUE)
p_count <- ggplot(count_df, aes(condition, count, color = batch)) +
geom_point(position = position_jitter(width = 0.08), size = 3) +
scale_y_log10() + theme_bw() +
labs(title = gene_to_plot, y = "Normalized count (log scale)")
ggsave(paste0("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/figures/counts_", gene_to_plot, ".pdf"),
p_count, width = 5, height = 4.5)
head(count_df)
gene_to_plot <- "GENE_ID"
count_df <- plotCounts(dds, gene = gene_to_plot,
intgroup = c("condition", "batch"), returnData = TRUE)
p_count <- ggplot(counts_df, aes(condition, count, color = batch)) +
geom_point(position = position_jitter(width = 0.08), size = 3) +
scale_y_log10() + theme_bw() +
labs(title = gene_to_plot, y = "Normalized count (log scale)")
ggsave(paste0("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/figures/counts_", gene_to_plot, ".pdf"),
p_count, width = 5, height = 4.5)
head(counts_df)
counts_df <- counts_df[!is.na(counts_df[, 26]), ]
counts_df <- counts_df[!is.na(counts_df[[26]]), ]
head(counts_df)
gene_to_plot <- "GENE_ID"
count_df <- plotCounts(dds, gene = gene_to_plot,
intgroup = c("condition", "batch"), returnData = TRUE)
p_count <- ggplot(counts_df, aes(condition, count, color = batch)) +
geom_point(position = position_jitter(width = 0.08), size = 3) +
scale_y_log10() + theme_bw() +
labs(title = gene_to_plot, y = "Normalized count (log scale)")
ggsave(paste0("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/figures/counts_", gene_to_plot, ".pdf"),
p_count, width = 5, height = 4.5)
gene_to_plot <- "HBG2"
count_df <- plotCounts(dds, gene = gene_to_plot,
intgroup = c("condition", "batch"), returnData = TRUE)
p_count <- ggplot(counts_df, aes(condition, count, color = batch)) +
geom_point(position = position_jitter(width = 0.08), size = 3) +
scale_y_log10() + theme_bw() +
labs(title = gene_to_plot, y = "Normalized count (log scale)")
ggsave(paste0("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/figures/counts_", gene_to_plot, ".pdf"),
p_count, width = 5, height = 4.5)

savehistory("/scratch/Omics_in_practice/cschambergen/projects/brbseq/downstream/scripts/DESeq2.R")
