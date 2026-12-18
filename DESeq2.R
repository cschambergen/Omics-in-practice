data$logExpr <- log2(data$TPM+1)
# Scatterplots
library(ggplot2)
ggplot(data,aes(TF,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")
+theme_bw()
ggsave("TF_vs_expression.png")
cor.test(data$TF,data$logExpr,method="spearman")
q()
library(dplyr)
install.packages("dplyr")
library(dplyr)
counts_annotated <- read.delim(
  "/scratch/Omics_in_practice/cschambergen/projects/brbseq/results/counts_annotated.txt",
  header = TRUE
)
counts_average <- data.frame(
  Gene_names = counts_annotated$Gene_names,
  Average = rowMeans(
    counts_annotated[, c("X1", "X9", "X17")],
    na.rm = TRUE
  )
)
head(counts_average)
dim(counts_average)
counts_average <- counts_average[!is.na(counts_average$Gene_names), ]
head(counts_average)
dim(counts_average)
write.table(
  counts_average,
  file = "/scratch/Omics_in_practice/cschambergen/projects/correlations/counts_average.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
library(tidyverse)
library(corrplot)
.libPaths()
"tidyverse" %in% rownames(installed.packages()) 
find.package("tidyverse", quiet = TRUE)
installed.packages()[, c("Package", "LibPath")]
list.files("/home/cschambergen/R/library")
q()
library(tidyverse)
library(corrplot)
q()
library(tidyverse)
library(corrplot)
expr <- read.delim("counts_average.txt")
wd <- /scratch/Omics_in_practice/cschambergen/projects/correlations
wd <- "/scratch/Omics_in_practice/cschambergen/projects/correlations"
expr <- read.delim(gsub(" ", "", paste(wd, "counts_average.txt"))
)
expr <- read.delim(gsub(" ", "", paste(wd, "/counts_average.txt")))  
tf <- read.delim(gsub(" ","", paste(wd, "/MNT_gene_scores.tsv")),header=FALSE,col.names=c("Gene","TF"))
k27ac <- read.delim(gsub(" ", "", paste(wd, "/H3K27ac_scores.tsv")),header=FALSE,col.names=c("Gene","H3K27ac"))
k4me3 <- read.delim(gsub(" ", "", paste(wd, "/H3K4me3_scores.tsv")),header=FALSE,col.names=c("Gene","H3K4me3"))
k27me3 <- read.delim(gsub(" ", "",paste(wd, "/H3K27me3_scores.tsv")),header=FALSE,col.names=c("Gene","H3K27me3"))
data <- expr %>%
left_join(tf,by="Gene") %>%
left_join(k27ac,by="Gene") %>%
left_join(k4me3,by="Gene") %>%
left_join(k27me3,by="Gene")
data[is.na(data)] <- 0
head(expr)
head(k27ac)
 data <- expr %>%
left_join(tf,by="Gene_names") %>%
left_join(k27ac,by="Gene") %>%
left_join(k4me3,by="Gene") %>%
left_join(k27me3,by="Gene")
data[is.na(data)] <- 0
H3K27ac <- read.delim(
  "H3K27ac_scores.tsv",
  header = TRUE,
  sep = "\t"
)
head(H3K27ac)
colnames(H3K27ac)
q()
q()
library(tidyerse)
library(tidyverse)
library(corrplot)
expr <- read.delim(gsub(" ", "", paste(wd, "/counts_average.txt")))
> tf <- read.delim(gsub(" ","", paste(wd, "/MNT_gene_scores.tsv")),header=FALSE,col.names=c("Gene","TF"))
 k27ac <- read.delim(gsub(" ", "", paste(wd, "/H3K27ac_scores_tab.tsv")),header=FALSE,col.names=c("Gene","H3K27ac"))
tf <- read.delim(gsub(" ","", paste(wd, "/MNT_gene_scores.tsv")),header=FALSE,col.names=c("Gene","TF"))
k4me3 <- read.delim(gsub(" ", "", paste(wd, "/H3K4me3_scores_tab.tsv")),header=FALSE,col.names=c("Gene","H3K4me3"))
k27me3 <- read.delim(gsub(" ", "",paste(wd, "/H3K27me3_scores_tab.tsv")),header=FALSE,col.names=c("Gene","H3K27me3"))
head(tf)
q()
library(tidyverse)
library(corrplot)
expr <- read.delim(gsub(" ", "", paste(wd, "/counts_average.txt")))
tf <- read.delim(gsub(" ","", paste(wd, "/MNT_scores_tab.tsv")),header=FALSE,col.names=c("Gene","TF"))
headt(tf)
head(tf)
k27ac <- read.delim(gsub(" ", "", paste(wd, "/H3K27ac_scores_tab.tsv")),header=FALSE,col.names=c("Gene","H3K27ac"))
k4me3 <- read.delim(gsub(" ", "", paste(wd, "/H3K4me3_scores_tab.tsv")),header=FALSE,col.names=c("Gene","H3K4me3"))
k27me3 <- read.delim(gsub(" ", "",paste(wd, "/H3K27me3_scores_tab.tsv")),header=FALSE,col.names=c("Gene","H3K27me3"))
data <- expr %>%
left_join(tf,by="Gene") %>%
left_join(k27ac,by="Gene") %>%
left_join(k4me3,by="Gene") %>%
left_join(k27me3,by="Gene")
data[is.na(data)] <- 0
head(tf)
head(k27ac)
head(k4me3)
head(k27me3)
data <- expr %>%
left_join(tf,by="Gene") %>%
left_join(k27ac,by="Gene") %>%
left_join(k4me3,by="Gene") %>%
left_join(k27me3,by="Gene")
data[is.na(data)] <- 0
last_trace()
rlang::last_trace()
colnames(expr)
colnames(tf)
colnames(k27ac)
colnames(k4me3)
colnames(k27me3)
colnames(expr)[colnames(expr) == "Gene_names"] <- "Gene"
colnames(expr)
data <- expr %>%
left_join(tf,by="Gene") %>%
left_join(k27ac,by="Gene") %>%
left_join(k4me3,by="Gene") %>%
left_join(k27me3,by="Gene")
data[is.na(data)] <- 0
head(data)
tail(data)
head(data, 20)
data$logExpr <- log2(data$Average+1)
head(data, 20)
library(ggplot2)
ggplot(data,aes(TF,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")
+theme_bw()
ggplot(data,aes(TF,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/TF_vs_expression.png")
cor.test(data$TF,data$logExpr,method="spearman")
ggplot(data,aes(H3K27ac,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/H3K27ac_vs_expression.png")
 ggplot(data,aes(H3K27me3,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/H3K27me3_vs_expression.png")
ggplot(data,aes(H3K4me3,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/H3K4me3_vs_expression.png")
q()
head(tf)
head(data)
 tf <- read.delim(gsub(" ","", paste(wd, "/MNT_scores_tab.tsv")),header=FALSE,col.names=c("Gene","TF"))
head(tf)
head(data)
head(data, 20)
data <- expr %>%
left_join(tf,by="Gene") %>%
left_join(k27ac,by="Gene") %>%
left_join(k4me3,by="Gene") %>%
left_join(k27me3,by="Gene")
data[is.na(data)] <- 0
head(expr)
data <- expr %>%
left_join(tf,by="Gene") %>%
left_join(k27ac,by="Gene") %>%
left_join(k4me3,by="Gene") %>%
left_join(k27me3,by="Gene")
head(data)
head(tf)
data <- data %>%
  select(-TF) %>%
  left_join(tf, by = "Gene")
library(tidyverse)
data <- data %>%
  select(-TF) %>%
  left_join(tf, by = "Gene")
head(data, 20) 
data[is.na(data)] <- 0
data(head, 20)
head(data, 20)
library(corrplot)
library(ggplot)
library(ggplot2)
ggplot(data,aes(TF,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/TF_vs_expression.png") 
cor.test(data$TF,data$logExpr,method="spearman")
cor.test(data$H3K27ac,data$logExpr,method="spearman")
cor.test(data$H3K4me3,data$logExpr,method="spearman")
cor.test(data$H3K27me3,data$logExpr,method="spearman")
        Spearman's rank correlation rho
data:  data$TF and data$logExpr
S = 4.4689e+11, p-value < 2.2e-16
alternative hypothesis: true rho is not equal to 0
sample estimates:
      rho
0.5729966
Warning message:
In cor.test.default(data$TF, data$logExpr, method = "spearman") :
  Cannot compute exact p-value with ties
        Spearman's rank correlation rho
data:  data$H3K27ac and data$logExpr
S = 3.6383e+11, p-value < 2.2e-16
alternative hypothesis: true rho is not equal to 0
sample estimates:
      rho
0.6523559
Warning message:
In cor.test.default(data$H3K27ac, data$logExpr, method = "spearman") :
  Cannot compute exact p-value with ties
        Spearman's rank correlation rho
data:  data$H3K4me3 and data$logExpr
S = 3.5394e+11, p-value < 2.2e-16
alternative hypothesis: true rho is not equal to 0
sample estimates:
      rho
0.6618124
Warning message:
In cor.test.default(data$H3K4me3, data$logExpr, method = "spearman") :
  Cannot compute exact p-value with ties
        Spearman's rank correlation rho
data:  data$H3K27me3 and data$logExpr
S = 1.0539e+12, p-value = 0.34
alternative hypothesis: true rho is not equal to 0
sample estimates:
         rhq()
mat <- data %>% select(logExpr,TF,H3K27ac,H3K4me3,H3K27me3)
cm <- cor(mat,method="spearman")
corrplot(cm,method="color")
png(
  "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/corrplot.png",
  width = 2000,
  height = 2000,
  res = 300
)
corrplot(cm, method = "color")
dev.off()
png(
  "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/corrplot_2.png",
)
corrplot(cm, method = "color")
dev.off()
model <- lm(logExpr ~ TF + H3K27ac + H3K4me3 + H3K27me3,data=data)
summary(model)
write.table(data, filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/Integrated_table.tsv",sep=" ",quote=FALSE,row.names=FALSE)
write.table(data, "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/Integrated_table.tsv",sep=" ",quote=FALSE,row.names=FALSE)
results <- as.data.frame(summary(model)$coefficients)
write.table(
  results,
  file = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/regression_coefficients.tsv",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)
q()
library(DESeq2
)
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
