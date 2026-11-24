library(Seurat)
library(tidyverse)
library(ggplot2)
library(gridExtra)
library(patchwork)
library(viridis)

help(Read10X)

# load file 

<- Read10X(data.dir ="E:\\single cell\\GSE271379_RAW\\s1-s5\\s1") 
glioblastomas2 <- Read10X(data.dir ="E:\\single cell\\GSE271379_RAW\\s1-s5\\s2")
glioblastomas3 <- Read10X(data.dir ="E:\\single cell\\GSE271379_RAW\\s1-s5\\s3")
glioblastomas4 <- Read10X(data.dir ="E:\\single cell\\GSE271379_RAW\\s1-s5\\s4")
glioblastomas5 <- Read10X(data.dir ="E:\\single cell\\GSE271379_RAW\\s1-s5\\s5")

# create Seurat object

help(CreateSeuratObject)


glioblastomas1 <- CreateSeuratObject(counts = glioblastomas1, project = "glioblastomas1", min.cells = 10, min.features = 4000)
glioblastomas2 <- CreateSeuratObject(counts = glioblastomas2, project = "glioblastomas2", min.cells = 10, min.features = 4000)
glioblastomas3 <- CreateSeuratObject(counts = glioblastomas3, project = "glioblastomas3", min.cells = 10, min.features = 4000)
glioblastomas4 <- CreateSeuratObject(counts = glioblastomas4, project = "glioblastomas4", min.cells = 10, min.features = 4000)
glioblastomas5 <- CreateSeuratObject(counts = glioblastomas5, project = "glioblastomas5", min.cells = 10, min.features = 4000)

####################################sara
View(glioblastomas1@meta.data)
help("GetAssayData")
count_matrix_glioblastomas1= GetAssayData(glioblastomas1, assay = "RNA", layer = "count")
count_matrix_glioblastomas1= as.data.frame(as.matrix(count_matrix_glioblastomas1))
View(count_matrix_glioblastomas1)
colSums(count_matrix_glioblastomas1[,1:2])
length(which(count_matrix_glioblastomas1[,1] !=0))
###################################sara

# Merge objects 

help("merge")
help(ls)

merged.glioblastoma <- merge(glioblastomas1, y = c(glioblastomas2, glioblastomas3, glioblastomas4, glioblastomas5),
                             add.cell.ids = ls()[1:5],
                             project = 'GBM') 

View(merged.glioblastoma@meta.data)

# calculate mitochondrial percentage
help(PercentageFeatureSet)

merged.glioblastoma[["mitoPercent"]] <- PercentageFeatureSet(merged.glioblastoma, pattern = "^mt")
help("VlnPlot")d                 
VlnPlot(merged.glioblastoma, features = c("nFeature_RNA", "nCount_RNA", "mitoPercent"), ncol = 3)
range(merged.glioblastoma$mitoPercent)

# filtering
help("subset")

merged.glioblastoma.filtered <- subset(merged.glioblastoma, subset = nCount_RNA > 800 &
                                         nFeature_RNA > 500 &
                                         mitoPercent < 20)

View(merged.glioblastoma.filtered@meta.data)

merged.glioblastoma
merged.glioblastoma.filtered

# perform standard workflow steps to figure out if we see any batch effects 
help("NormalizeData")
merged.glioblastoma.filtered <- NormalizeData(object = merged.glioblastoma.filtered)
help("FindVariableFeatures")
merged.glioblastoma.filtered <- FindVariableFeatures(object = merged.glioblastoma.filtered, nfeatures = 2000)

#############top 10 variable features #########sara
top10merged.glioblastoma.filtered = head(VariableFeatures(merged.glioblastoma.filtered), 10)
########################################

variable_features <- Seurat::VariableFeatures(merged.glioblastoma.filtered[["RNA"]])
help("VariableFeaturePlot")
VariableFeaturePlot(merged.glioblastoma.filtered, cols = c("black", "red"))
.
.
.
.
.
help("ScaleData")
merged.glioblastoma.filtered <- ScaleData(object = merged.glioblastoma.filtered)
help("RunPCA")
merged.glioblastoma.filtered <- RunPCA(object = merged.glioblastoma.filtered, feature = VariableFeatures(merged.glioblastoma.filtered))
ElbowPlot(merged.glioblastoma.filtered)
help("DimPlot")
###DimPlot(merged.glioblastoma.filtered , reduction = "pca" , group.by = "orig.ident" )###sara
help("FindNeighbors")
merged.glioblastoma.filtered <- FindNeighbors(object = merged.glioblastoma.filtered, dims = 1:20)
help("FindClusters")
merged.glioblastoma.filtered <- FindClusters(object = merged.glioblastoma.filtered, resolution = 1)
########################داخل ها کلاستر چند تا سلول است
table(Idents(merged.glioblastoma.filtered))
########################
help("RunUMAP")
merged.glioblastoma.filtered <- RunUMAP(object = merged.glioblastoma.filtered, dims = 1:20)

# plot umap

DimPlot(merged.glioblastoma.filtered, reduction = "umap", label = TRUE, repel = TRUE)

DimPlot(merged.glioblastoma.filtered, reduction = "umap", label = TRUE, group.by = "orig.ident")


# perform integration to correct for batch effects 
help("SplitObject")

glioblastoma.list <- SplitObject(merged.glioblastoma.filtered, split.by = 'orig.ident')

for(i in 1:length(glioblastoma.list)){
  glioblastoma.list[[i]] <- NormalizeData(object = glioblastoma.list[[i]])
  glioblastoma.list[[i]] <- FindVariableFeatures(object = glioblastoma.list[[i]])
}

# select integration features
help("SelectIntegrationFeatures")

features <- SelectIntegrationFeatures(object.list = glioblastoma.list)

# find integration anchors (CCA)
help(FindIntegrationAnchors)

glioblastoma.anchors <- FindIntegrationAnchors(object.list = glioblastoma.list,
                                               anchor.features = features)

###integrate data

glioblastoma.integrated <- IntegrateData(anchorset = glioblastoma.anchors)

# Perform an Integrated analysis 
# specify that we will perform downstream analysis on the integrated data 
help("DefaultAssay")

DefaultAssay(glioblastoma.integrated) <- "integrated"
View(glioblastoma.integrated@meta.data)

# Run the standard workflow for visualization and clustering 

glioblastoma.integrated <- ScaleData(glioblastoma.integrated, verbose = FALSE)
glioblastoma.integrated <- RunPCA(glioblastoma.integrated, npcs = 50, verbose = FALSE)
ElbowPlot(glioblastoma.integrated)
glioblastoma.integrated <- FindNeighbors(glioblastoma.integrated,
                                         reduction = "pca", dims = 1:30)
glioblastoma.integrated <- FindClusters(glioblastoma.integrated, resolution = 1.0)
glioblastoma.integrated <- RunUMAP(glioblastoma.integrated, reduction = "pca",
                                   dims = 1:30)
# visualization 

DimPlot(glioblastoma.integrated, reduction = "umap", label = TRUE)

# Compare 

plot1 <- DimPlot(merged.glioblastoma.filtered, reduction = "umap", group.by = 'orig.ident')
plot2 <- DimPlot(glioblastoma.integrated, reduction = "umap", group.by = 'orig.ident')
plot1+plot2


# Find markers and differently  expressed genes 

glioblastoma.integrated <- FindClusters(glioblastoma.integrated, resolution = 1.0)
DimPlot(glioblastoma.integrated, reduction = "umap", label = TRUE)


######## Identification of marker genes for glioblastoma tissue 


# Defultassey(breastcancer.integrated) <- "integrated"

DefaultAssay(glioblastoma.integrated) <- "RNA"

glioblastoma.integrated <- JoinLayers(glioblastoma.integrated) 


# Find markers for all clusters 
help("FindAllMarkers")

ALL.Markers <- FindAllMarkers(glioblastoma.integrated, min.pct = 0.5, only.pos = TRUE,
                              logfc.threshold = 0.25)

cluster0sAll <- FindMarkers(glioblastoma.integrated, 
                            ident.1 = 0, ident.2 = c(1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18),
                            min.pct = 0.25)

###########################################################################################################################

#### Automatic cell Annotation 

library(SingleR)
library(celldex)
library(pheatmap) 

View(glioblastoma.integrated@meta.data)

# get reference data -----------

ref <- celldex::HumanPrimaryCellAtlasData()

View(as.data.frame(colData(ref)))

# expression values are log counts (log normalized counts)

# run SingleR (default mode) ---------
# default for SingleR is to perform annotation of each individual cell in the test dataset

glioblastoma_counts <- GetAssayData(glioblastoma.integrated, slot = 'counts')


pred <- SingleR(test = glioblastoma_counts,
                ref = ref,
                labels = ref$label.main)

pred

View(pred$scores)
View(pred$labels)
table(pred$labels)

unique(pred$labels)

glioblastoma.integrated$singleR.labels <- pred$labels[match(rownames(glioblastoma.integrated@meta.data), rownames(pred))]
View(glioblastoma.integrated@meta.data)
DimPlot(glioblastoma.integrated, reduction = 'umap', group.by = 'singleR.labels', label = TRUE)
# Annotation diagnostics ----------

# ...Based on the scores within cells -----------

pred$scores

plotScoreHeatmap(pred)

# ...Based on deltas across cells ----------

plotDeltaDistribution(pred)

# ...Comparing to unsupervised clustering ------------

tab <- table(Assigned=pred$labels, Clusters=glioblastoma.integrated$seurat_clusters)
pheatmap(log10(tab+10), color = colorRampPalette(c('white','blue'))(10))

################################################################################################################

# Change Cluster Names


glioblastoma.integrated <- RenameIdents(glioblastoma.integrated,
                                        '0' = "Macrophages", '1' = "Macrophages", '2' = "Neurons",
                                        '3' = "Macrophages", '4' = "Macrophages",
                                        '5' = "Neurons", '6' = "Astrocytes",
                                        '7' = "Neurons", '8' = "Endothelial cells", '9' = "Endothelial cells",
                                        '10' = "Astrocytes", '11' = "Monocytes", '12' = "Astrocytes",
                                        '13' = "Neurons", '14' = "Macrophages",'15' = "Neurons", '16' = "Neurons", '17' = "CD8+ T-cells",
                                        '18' = "Fibroblasts",'19' = "Macrophages", '20' = "CD8+ T-cells",
                                        '21' = "Neurons", '22' = "Macrophages", '23' = "Neurons",
                                        '24' = "Monocytes", '25' = "Macrophages", '26' = "Monocytes",
                                        '27' = "NK cells", '28' = "Macrophages", '29' = "B-cells")

unique(Idents(glioblastoma.integrated))


DimPlot(glioblastoma.integrated, reduction = "umap", label = TRUE)

####################################################################################################################
###Find all markers distinguishing one cluster from others


# Find all markers distinguishing Neurons from the rest
NeuronsvsAll <- FindMarkers(glioblastoma.integrated, 
                            ident.1 = 'Neurons', ident.2 = c('Macrophages','Fibroblasts','Endothelial cells','Monocytes','CD8+ T-cells','NK cells','B-cells','Astrocytes'),
                            min.pct = 0.25)

write.csv(NeuronsvsAll, "E:/single cell/GSE271379_RAW/clusters(30)/NeuronsvsAll.csv")

# Find all markers distinguishing Macrophages from the rest
MacrophagesvsAll <- FindMarkers(glioblastoma.integrated, 
                                ident.1 = 'Macrophages', ident.2 = c('Neurons','Fibroblasts','Endothelial cells','Monocytes','CD8+ T-cells','NK cells','B-cells','Astrocytes'),
                                min.pct = 0.25)

write.csv(MacrophagesvsAll, "E:/single cell/GSE271379_RAW/clusters(30)/MacrophagesvsAll.csv") 

# Find all markers distinguishing Astrocytes from the rest
AstrocytesvsAll <- FindMarkers(glioblastoma.integrated, 
                               ident.1 = 'Astrocytes', ident.2 = c('Neurons','Fibroblasts','Endothelial cells','Monocytes','CD8+ T-cells','NK cells','B-cells','Macrophages'),
                               min.pct = 0.25)

write.csv(AstrocytesvsAll, "E:/single cell/GSE271379_RAW/clusters(30)/AstrocytesvsAll.csv") 

# Find all markers distinguishing Monocytes from the rest
MonocytesvsAll <- FindMarkers(glioblastoma.integrated, 
                              ident.1 = 'Monocytes', ident.2 = c('Neurons','Fibroblasts','Endothelial cells','Astrocytes','CD8+ T-cells','NK cells','B-cells','Macrophages'),
                              min.pct = 0.25)

write.csv(MonocytesvsAll, "E:/single cell/GSE271379_RAW/clusters(30)/MonocytesvsAll.csv") 

# Find all markers distinguishing CD8+ T-cells from the rest
`CD8+ T-cellsvsAll` <- FindMarkers(glioblastoma.integrated, 
                                   ident.1 = 'CD8+ T-cells', ident.2 = c('Neurons','Fibroblasts','Monocytes','Astrocytes','Endothelial cells','NK cells','B-cells','Macrophages'),
                                   min.pct = 0.25)

write.csv(`CD8+ T-cellsvsAll`, "E:/single cell/GSE271379_RAW/clusters(30)/CD8+ T-cellsvsAll.csv") 

# Find all markers distinguishing Fibroblasts from the rest
FibroblastsvsAll <- FindMarkers(glioblastoma.integrated, 
                                ident.1 = 'Fibroblasts', ident.2 = c('Neurons','CD8+ T-cells','Monocytes','Astrocytes','Endothelial cells','NK cells','B-cells','Macrophages'),
                                min.pct = 0.25)

write.csv(FibroblastsvsAll, "E:/single cell/GSE271379_RAW/clusters(30)/FibroblastsvsAll.csv") 

# Find all markers distinguishing NK cells from the rest

NK cellsvsAll<- FindMarkers(glioblastoma.integrated, 
                            ident.1 = 'NK cells', ident.2 = c('Neurons','CD8+ T-cells','Monocytes','Astrocytes','Endothelial cells','Fibroblasts','B-cells','Macrophages'),
                            min.pct = 0.25)

write.csv(`NK cellsvsAll`, "E:/single cell/GSE271379_RAW/clusters(30)/NK cellsvsAll.csv") 

# Find all markers distinguishing B-cells from the rest
`B-cellsvsAll` <- FindMarkers(glioblastoma.integrated, 
                              ident.1 = 'B-cells', ident.2 = c('Neurons','CD8+ T-cells','Monocytes','Astrocytes','Endothelial cells','Fibroblasts','NK cells','Macrophages'),
                              min.pct = 0.25)

write.csv(`B-cellsvsAll`, "E:/single cell/GSE271379_RAW/clusters(30)/B-cellsvsAll.csv") 

# Find all markers distinguishing Endothelial cells from the rest
`Endothelial cellsvsAll` <- FindMarkers(glioblastoma.integrated, 
                                        ident.1 = 'Endothelial cells', ident.2 = c('Neurons','CD8+ T-cells','Monocytes','Astrocytes','B-cells','Fibroblasts','NK cells','Macrophages'),
                                        min.pct = 0.25)

write.csv(`Endothelial cellsvsAll`, "E:/single cell/GSE271379_RAW/clusters(30)/Endothelial cellsvsAll.csv") 
