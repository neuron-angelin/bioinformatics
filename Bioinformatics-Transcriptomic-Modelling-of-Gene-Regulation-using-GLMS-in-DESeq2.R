# ==============================================================================
# Project: RNA-seq Differential Expression Analysis POC
# Context: Bioinformatics Portfolio for Crossley Group Application (R-loops & Genomics)
# ==============================================================================

# 1. Install and Load Required Libraries ---------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Uncomment if packages are not yet installed:
# BiocManager::install(c("DESeq2", "airway", "EnhancedVolcano"))

library(DESeq2)
library(airway)
library(ggplot2)
library(pheatmap)

## -------------- Step 1: Data Ingestion and Preparation --------------
# Load Example Dataset (Replace with your count matrix and metadata for GEO data) -??--
data("airway")
se <- airway

# Quick inspection of the dataset structure
print(dim(se))
head(assay(se))

# Construct DESeqDataSet 
# Here, 'condition' represents our experimental groups (e.g., Control vs. Treated/Knockdown)
dds <- DESeqDataSet(se, design = ~ cell + dex)

# Pre-filtering: remove low count genes to reduce noise and improve statistical power
keep <- rowSums(counts(dds)) >= 10
dds <- dds[keep,]

# Set reference level if needed
dds$dex <- relevel(dds$dex, ref = "untrt")

## -------------- Step 2: Differential Expression Analysis
cat("Running DESeq2 analysis...\n")
dds <- DESeq(dds)

# Extract results (Comparing treated vs untreated)
res <- results(dds)
resOrdered <- res[order(res$pvalue),]

# Summary of results
summary(res)

## -------------- Step 3: Exploratory Data Analysis: PCA Plot (Sample Clustering) ------------
# Transform data for visualization (VST - Variance Stabilizing Transformation: normalise variance across means)
vd <- vst(dds, blind = FALSE)

pca_plot <- plotPCA(vd, intgroup = c("dex", "cell")) +
  theme_minimal() +
  ggtitle("Principal Component Analysis (PCA)", subtitle = "Sample clustering by treatment group") +
  theme(plot.title = element_text(face = "bold", size = 14))

print(pca_plot)
ggsave("pca_plot.png", plot = pca_plot, width = 6, height = 5, dpi = 300)

# Data Visualization: Volcano Plot 
# Convert results to a data frame for ggplot2
res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

# Define significance thresholds
res_df$Significance <- "Not Significant"
res_df$Significance[res_df$padj < 0.05 & res_df$log2FoldChange > 1] <- "Upregulated"
res_df$Significance[res_df$padj < 0.05 & res_df$log2FoldChange < -1] <- "Downregulated"

volcano_plot <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(pvalue), color = Significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Upregulated" = "#E41A1C", "Downregulated" = "#377EB8", "Not Significant" = "grey70")) +
  theme_minimal() +
  labs(
    title = "Volcano Plot: Differential Gene Expression",
    subtitle = "Highlighting significant transcriptional shifts",
    x = "Log2 Fold Change",
    y = "-Log10 p-value"
  ) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", alpha = 0.5) +
  theme(plot.title = element_text(face = "bold", size = 14))

print(volcano_plot)
ggsave("volcano_plot.png", plot = volcano_plot, width = 7, height = 5, dpi = 300)

cat("Analysis complete! Plots generated successfully.\n")
