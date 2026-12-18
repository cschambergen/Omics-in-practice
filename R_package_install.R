if (!requireNamespace("BiocManager", quietly = TRUE))
	install.packages("BiocManager")

BiocManager::install(c("DESeq2", "appeglm"))
install.packages(c("data.table", "ggplot2", "pheatmap", "ggrepel", "RColorBrewer"))

