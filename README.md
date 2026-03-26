# Breast Cancer RNA-seq Analysis

** Overview :
Differential gene expression analysis comparing breast cancer tumor vs normal tissue samples 
using TCGA data and DESeq2 in R.

** Dataset :
- Source: TCGA-BRCA (The Cancer Genome Atlas)
- Samples: 20 Tumor + 20 Normal breast tissue
- Data type: RNA-seq gene expression counts

** Tools & Packages :
- R/RStudio
- DESeq2 (differential expression)
- TCGAbiolinks (data download)
- clusterProfiler (pathway analysis)
- ggplot2/pheatmap (visualization)

** Analysis Pipeline :
1. Data download from TCGA database
2. Quality Control (QC)
3. DESeq2 differential expression analysis
4. Visualization (Volcano, Heatmap, PCA)
5. GO & KEGG pathway analysis

** Key Findings :
- 8403 significant differentially expressed genes
- 4627 upregulated in tumor
- 3776 downregulated in tumor
- Cell cycle pathway dysregulated
- Extracellular matrix remodeling activated
- Immune pathways disrupted

** Results :
| File | Description |
|------|-------------|
| significant_genes.csv | All 8403 significant DEGs |
| top_upregulated_genes.csv | Top 10 upregulated genes |
| top_downregulated_genes.csv | Top 10 downregulated genes |
| volcano_plot.png | Volcano plot |
| heatmap.png | Expression heatmap |
| pca_plot.png | PCA plot |
| GO_pathways.png | GO enrichment plot |
| KEGG_pathways.png | KEGG pathway plot |

** How to Reproduce :
1. Install R and RStudio
2. Run breast_cancer_analysis.R
3. All results will be generated automatically

** Author
Athira