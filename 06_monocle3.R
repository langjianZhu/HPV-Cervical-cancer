library(Seurat)
library(harmony)
library(monocle3)
library(tidyverse)
library(patchwork)
library("ragg")
rm(list=ls())
setwd("/home/.../06_monocle3")

# -------------------------------------------------------------
# Section 1: Load Seurat object and subset target cells
# -------------------------------------------------------------
RNA = readRDS("01_epithelia_processed.rds")
RNA1$subtype = factor(RNA1$subtype)
RNA1$subclass = factor(RNA1$subclass)
RNA <- subset(RNA1, subset = subtype == "columnar")
RNA$subclass = factor(RNA$subclass)
table(RNA$subclass)

# -------------------------------------------------------------
# Section 2: Build CDS object from Seurat
# -------------------------------------------------------------
data <- GetAssayData(RNA, assay = 'RNA', slot = 'counts')
cell_metadata <- RNA@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(data))
rownames(gene_annotation) <- rownames(data)
cds <- new_cell_data_set(data,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)

# -------------------------------------------------------------
# Section 3: Preprocess and reduce dimension
# -------------------------------------------------------------
cds <- preprocess_cds(cds, num_dim = 15)
cds <- reduce_dimension(cds, preprocess_method = "PCA")
p1 = plot_cells(cds, reduction_method="UMAP", color_cells_by="subclass") + 
  ggtitle('monocle3.umap')

# -------------------------------------------------------------
# Section 4: Replace monocle3 UMAP with Seurat UMAP embeddings
# -------------------------------------------------------------
cds.embed <- cds@int_colData$reducedDims$UMAP
int.embed <- Embeddings(RNA, reduction = "umap")
int.embed <- int.embed[rownames(cds.embed),]
cds@int_colData$reducedDims$UMAP <- int.embed
p2 = plot_cells(cds, reduction_method="UMAP", color_cells_by="subclass") + ggtitle('seurat.umap')
p2
p1|p2

# -------------------------------------------------------------
# Section 5: Visualize gene expression on UMAP
# -------------------------------------------------------------
ciliated_genes <- c("ESR1")
plot_cells(cds,
           genes=ciliated_genes,
           label_cell_groups=FALSE,
           show_trajectory_graph=FALSE)

# -------------------------------------------------------------
# Section 6: Cluster cells and learn principal graph
# -------------------------------------------------------------
cds <- cluster_cells(cds)
cds <- learn_graph(cds)
p = plot_cells(cds, color_cells_by = "subclass", label_groups_by_cluster=FALSE,
               label_leaves=FALSE, label_branch_points=FALSE)
p
ggsave("Trajectory.pdf", plot = p, width = 8, height = 6)

# -------------------------------------------------------------
# Section 7: Order cells by pseudotime
# -------------------------------------------------------------
cds <- order_cells(cds)
p = plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE, cell_size = 0.8,
               label_leaves = FALSE,  label_branch_points = FALSE)
p
ggsave("Trajectory_Pseudotime.pdf", plot = p, width = 8, height = 6)
saveRDS(cds, file = "cds.rds")
p = plot_cells(cds, color_cells_by = "pseudotime", label_cell_groups = FALSE, cell_size = 1.5,
           label_leaves = FALSE,  label_branch_points = FALSE) + 
          scale_color_viridis_c(option = "F")
           # scale_color_gradientn(colors = c("#002147","#1c39bb", "#4f94cd", "#0abab5","#90ee90","#fdff00"))
p

# -------------------------------------------------------------
# Section 8: Find genes associated with pseudotime (graph_test)
# -------------------------------------------------------------
Track_genes <- graph_test(cds, neighbor_graph="principal_graph", cores=16)   
#Track_genes <- Track_genes[,c(5,2,3,4,1,6)] %>% filter(q_value < 1e-3)
write.csv(Track_genes, "Trajectory_genes.csv")
Track_genes = read.csv("/home/.../06_monocle3/Trajectory_genes.csv" , row.names = 1)
Track_genes_sig <- Track_genes %>% top_n(n=1000, morans_I) %>%
  pull(gene_short_name) %>% as.character()
write.csv(Track_genes_sig, "Trajectory_genes_top1000.csv")
saveRDS(cds , "cds.rds")