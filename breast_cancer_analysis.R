# ============================================================
# BREAST CANCER RNA-SEQ DIFFERENTIAL EXPRESSION ANALYSIS
# Author: ATHIRA K R
# Date: 25-03-2026
# Description: DESeq2 analysis of TCGA breast cancer data
#              comparing tumor vs normal tissue samples
# ============================================================


# ============================================================
# SECTION 1: INSTALL REQUIRED PACKAGES
# Run this section only ONCE on first use
# ============================================================

# Install CRAN packages
install.packages("tidyverse")
install.packages("ggplot2")
install.packages("pheatmap")
install.packages("ggrepel")

# Install Bioconductor packages
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("DESeq2")
BiocManager::install("TCGAbiolinks")
BiocManager::install("GEOquery")
BiocManager::install("org.Hs.eg.db")
BiocManager::install("clusterProfiler")
BiocManager::install("enrichplot")
BiocManager::install("ggupset")


# ============================================================
# SECTION 2: LOAD LIBRARIES
# Run this section EVERY TIME you open RStudio
# ============================================================

library(DESeq2)
library(tidyverse)
library(TCGAbiolinks)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(org.Hs.eg.db)
library(clusterProfiler)
library(enrichplot)


# ============================================================
# SECTION 3: DOWNLOAD TCGA BREAST CANCER DATA
# Downloads data from TCGA database
# ============================================================

# Query TCGA breast cancer dataset
query <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  sample.type = c("Primary Tumor", "Solid Tissue Normal")
)

# Check available samples
table(getResults(query)$sample_type)

# Get full results
query_results <- getResults(query)

# Set seed for reproducibility
set.seed(42)

# Randomly select 20 tumor samples
tumor_samples <- query_results %>%
  filter(sample_type == "Primary Tumor") %>%
  sample_n(20)

# Randomly select 20 normal samples
normal_samples <- query_results %>%
  filter(sample_type == "Solid Tissue Normal") %>%
  sample_n(20)

# Combine selected samples
selected_samples <- rbind(tumor_samples, normal_samples)

# Verify selection
table(selected_samples$sample_type)

# Build query for selected samples only
query_selected <- GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  barcode = selected_samples$cases.submitter_id
)

# Download the data files
GDCdownload(query_selected)

# Load downloaded data into R
data <- GDCprepare(query_selected)

# Extract raw count matrix
count_matrix <- assay(data, "unstranded")

# Check dimensions
dim(count_matrix)


# ============================================================
# SECTION 4: QUALITY CONTROL (QC)
# Clean and filter the data before analysis
# ============================================================

# Check for missing values
sum(is.na(count_matrix))
# Expected: 0 missing values

# Remove low count genes (total counts <= 10)
keep_genes <- rowSums(count_matrix) > 10
count_matrix_filtered <- count_matrix[keep_genes, ]

# Check dimensions after filtering
dim(count_matrix_filtered)

# Remove duplicate samples
clean_names <- substr(colnames(count_matrix_filtered), 1, 16)
table(duplicated(clean_names))

unique_samples <- !duplicated(clean_names)
count_matrix_filtered <- count_matrix_filtered[, unique_samples]

# Get all sample information
all_samples <- data.frame(
  full_id = colnames(count_matrix_filtered),
  patient_id = substr(colnames(count_matrix_filtered), 1, 12),
  sample_code = substr(colnames(count_matrix_filtered), 14, 15)
)

# Label tumor vs normal
all_samples$condition <- ifelse(
  all_samples$sample_code == "01", "Tumor", "Normal"
)

# Check sample distribution
table(all_samples$condition)

# Randomly select 20 tumor and 20 normal
set.seed(42)

tumor_final <- all_samples %>%
  filter(condition == "Tumor") %>%
  sample_n(20)

normal_final <- all_samples %>%
  filter(condition == "Normal")

# Combine final samples
final_samples <- rbind(tumor_final, normal_final)

# Verify final counts
table(final_samples$condition)

# Filter count matrix to final 40 samples
count_matrix_final <- count_matrix_filtered[, final_samples$full_id]

# Verify final dimensions
dim(count_matrix_final)


# ============================================================
# SECTION 5: DESEQ2 DIFFERENTIAL EXPRESSION ANALYSIS
# Find genes significantly different between tumor and normal
# ============================================================

# Create sample information dataframe for DESeq2
deseq_sample_info <- data.frame(
  row.names = final_samples$full_id,
  condition = factor(final_samples$condition)
)

# Set Normal as reference level
# (we measure changes RELATIVE to normal)
deseq_sample_info$condition <- relevel(
  deseq_sample_info$condition,
  ref = "Normal"
)

# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix_final,
  colData = deseq_sample_info,
  design = ~ condition
)

# Check DESeq2 object
dds

# Run DESeq2 analysis
# This step: normalizes, estimates dispersion, tests all genes
dds <- DESeq(dds)

# Extract results (Tumor vs Normal comparison)
results <- results(dds,
                   contrast = c("condition", "Tumor", "Normal"))

# Summary of results
summary(results)

# Convert to dataframe
results_df <- as.data.frame(results)

# Filter significant genes
# Criteria: padj < 0.05 AND |log2FC| >= 1
significant_genes <- results_df %>%
  filter(!is.na(padj)) %>%
  filter(padj < 0.05) %>%
  filter(abs(log2FoldChange) >= 1)

# Count significant genes
nrow(significant_genes)

# Count upregulated vs downregulated
significant_genes %>%
  mutate(direction = ifelse(log2FoldChange > 0,
                            "Upregulated",
                            "Downregulated")) %>%
  count(direction)

# Top 10 most upregulated genes
top_up <- significant_genes %>%
  filter(log2FoldChange > 0) %>%
  arrange(desc(log2FoldChange)) %>%
  head(10)

# Top 10 most downregulated genes
top_down <- significant_genes %>%
  filter(log2FoldChange < 0) %>%
  arrange(log2FoldChange) %>%
  head(10)

# Convert Ensembl IDs to gene symbols
top_up_ids <- gsub("\\..*", "", rownames(top_up))
gene_symbols_up <- mapIds(org.Hs.eg.db,
                          keys = top_up_ids,
                          column = "SYMBOL",
                          keytype = "ENSEMBL",
                          multiVals = "first")

top_down_ids <- gsub("\\..*", "", rownames(top_down))
gene_symbols_down <- mapIds(org.Hs.eg.db,
                            keys = top_down_ids,
                            column = "SYMBOL",
                            keytype = "ENSEMBL",
                            multiVals = "first")

# View gene names
gene_symbols_up
gene_symbols_down


# ============================================================
# SECTION 6: VISUALIZATION
# Create publication quality plots
# ============================================================

# ── Plot 1: Volcano Plot ──────────────────────────────────

volcano_data <- as.data.frame(results) %>%
  filter(!is.na(padj)) %>%
  mutate(
    significance = case_when(
      padj < 0.05 & log2FoldChange >= 1  ~ "Upregulated",
      padj < 0.05 & log2FoldChange <= -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    )
  )

ggplot(volcano_data, aes(x = log2FoldChange,
                          y = -log10(padj),
                          color = significance)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c(
    "Upregulated" = "red",
    "Downregulated" = "blue",
    "Not Significant" = "grey"
  )) +
  geom_vline(xintercept = c(-1, 1),
             linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05),
             linetype = "dashed") +
  labs(
    title = "Volcano Plot: Tumor vs Normal",
    x = "log2 Fold Change",
    y = "-log10 adjusted p-value",
    color = "Expression"
  ) +
  theme_classic()

# Save volcano plot
ggsave("volcano_plot.png",
       width = 8,
       height = 6,
       dpi = 300)


# ── Plot 2: Heatmap ───────────────────────────────────────

# Get top 20 most significant genes
top_genes <- significant_genes %>%
  arrange(padj) %>%
  head(20)

# Extract their counts
top_counts <- count_matrix_final[rownames(top_genes), ]

# Scale counts for visualization
top_counts_scaled <- t(scale(t(top_counts)))

# Save and create heatmap
png("heatmap.png",
    width = 800,
    height = 600)

pheatmap(top_counts_scaled,
         annotation_col = deseq_sample_info,
         show_rownames = TRUE,
         show_colnames = FALSE,
         color = colorRampPalette(c("blue",
                                    "white",
                                    "red"))(100),
         main = "Top 20 Significant Genes",
         fontsize = 8)

dev.off()


# ── Plot 3: PCA Plot ──────────────────────────────────────

# Variance stabilizing transformation
vsd <- vst(dds, blind = FALSE)

# Extract PCA data
pca_data <- plotPCA(vsd,
                    intgroup = "condition",
                    returnData = TRUE)

# Create PCA plot
ggplot(pca_data, aes(x = PC1,
                      y = PC2,
                      color = condition)) +
  geom_point(size = 3, alpha = 0.8) +
  scale_color_manual(values = c(
    "Normal" = "blue",
    "Tumor" = "red"
  )) +
  labs(
    title = "PCA Plot: Tumor vs Normal",
    x = "PC1",
    y = "PC2",
    color = "Condition"
  ) +
  theme_classic()

# Save PCA plot
ggsave("pca_plot.png",
       width = 8,
       height = 6,
       dpi = 300)


# ============================================================
# SECTION 7: PATHWAY ANALYSIS
# Identify biological pathways affected in breast cancer
# ============================================================

# Prepare gene list
sig_genes <- rownames(significant_genes)
sig_genes <- gsub("\\..*", "", sig_genes)

# Convert Ensembl IDs to Entrez IDs
sig_entrez <- bitr(sig_genes,
                   fromType = "ENSEMBL",
                   toType = "ENTREZID",
                   OrgDb = org.Hs.eg.db)

# Check conversion
nrow(sig_entrez)


# ── GO Enrichment Analysis ────────────────────────────────

go_results <- enrichGO(
  gene = sig_entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05,
  readable = TRUE
)

# View top GO results
head(go_results)

# Save GO dotplot
png("GO_pathways.png",
    width = 1000,
    height = 800)

dotplot(go_results,
        showCategory = 20,
        title = "Top 20 Enriched GO Pathways",
        font.size = 8)

dev.off()


# ── KEGG Pathway Analysis ─────────────────────────────────

kegg_results <- enrichKEGG(
  gene = sig_entrez$ENTREZID,
  organism = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

# View top KEGG results
head(kegg_results)

# Save KEGG dotplot
png("KEGG_pathways.png",
    width = 1000,
    height = 800)

dotplot(kegg_results,
        showCategory = 15,
        title = "Top 15 KEGG Pathways",
        font.size = 8)

dev.off()


# ============================================================
# SECTION 8: SAVE ALL RESULTS
# Save everything for future use
# ============================================================

# Save all R objects
save(query_selected,
     data,
     count_matrix,
     count_matrix_final,
     selected_samples,
     final_samples,
     deseq_sample_info,
     dds,
     results,
     results_df,
     significant_genes,
     top_up,
     top_down,
     vsd,
     pca_data,
     go_results,
     kegg_results,
     file = "brca_data.RData")

# Save significant genes as CSV
write.csv(significant_genes,
          "significant_genes.csv",
          row.names = TRUE)

# Save top upregulated genes
write.csv(top_up,
          "top_upregulated_genes.csv",
          row.names = TRUE)

# Save top downregulated genes
write.csv(top_down,
          "top_downregulated_genes.csv",
          row.names = TRUE)

cat("Analysis complete! All files saved successfully!\n")
cat("Significant genes found:", nrow(significant_genes), "\n")


# ============================================================
# SECTION 9: RESTORE SESSION TOMORROW
# Run these lines when reopening RStudio
# ============================================================

# Load libraries
library(DESeq2)
library(tidyverse)
library(TCGAbiolinks)
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(org.Hs.eg.db)
library(clusterProfiler)
library(enrichplot)

# Load saved data
load("brca_data.RData")

# Verify everything loaded
ls()

# ============================================================
# END OF ANALYSIS
# ============================================================
