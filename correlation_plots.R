# install and load packages
install.packages("dplyr")
library(dplyr)
library(tidyverse)
library(corrplot)

# import correct data
expr <- read.delim(gsub(" ", "", paste(wd, "counts_average.txt"))
)
expr <- read.delim(gsub(" ", "", paste(wd, "/counts_average.txt")))  
tf <- read.delim(gsub(" ","", paste(wd, "/MNT_gene_scores.tsv")),header=FALSE,col.names=c("Gene","TF"))
k27ac <- read.delim(gsub(" ", "", paste(wd, "/H3K27ac_scores.tsv")),header=FALSE,col.names=c("Gene","H3K27ac"))
k4me3 <- read.delim(gsub(" ", "", paste(wd, "/H3K4me3_scores.tsv")),header=FALSE,col.names=c("Gene","H3K4me3"))
k27me3 <- read.delim(gsub(" ", "",paste(wd, "/H3K27me3_scores.tsv")),header=FALSE,col.names=c("Gene","H3K27me3"))


# make one data file   
> data <- expr %>%
left_join(tf,by="Gene") %>%
left_join(k27ac,by="Gene") %>%
left_join(k4me3,by="Gene") %>%
left_join(k27me3,by="Gene")
data[is.na(data)] <- 0
data$logExpr <- log2(data$TPM+1)

# Scatterplots
library(ggplot2)

ggplot(data,aes(TF,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/TF_vs_expression.png")

ggplot(data,aes(H3K27ac,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/H3K27ac_vs_expression.png")

ggplot(data,aes(H3K27me3,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/H3K27me3_vs_expression.png")

ggplot(data,aes(H3K4me3,logExpr))+geom_point(alpha=0.4)+geom_smooth(method="lm")+theme_bw()
ggsave(filename = "/scratch/Omics_in_practice/cschambergen/projects/correlations/Results/H3K4me3_vs_expression.png")

#Correlations 
cor.test(data$TF,data$logExpr,method="spearman")
cor.test(data$H3K27ac,data$logExpr,method="spearman")
cor.test(data$H3K4me3,data$logExpr,method="spearman")
cor.test(data$H3K27me3,data$logExpr,method="spearman")

#Make average count table 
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

write.table(
  counts_average,
  file = "/scratch/Omics_in_practice/cschambergen/projects/correlations/counts_average.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Make correlation heatmap and create integrated table and regression table 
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

