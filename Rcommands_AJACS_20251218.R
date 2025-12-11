# This code was prepared for a webinar on spatial transcriptomics data analysis:
# https://biosciencedbc.jp/event/ajacs/ajacs2025-12-18-spatial-transcriptmics.html

# This code is adapted from the Seurat tutorial here:
# https://satijalab.org/seurat/articles/spatial_vignette
# Parts of the tutorial that are not strictly necessary have been removed.


#### load packages ####
library(Seurat) # version 5.3.0
library(SeuratData)


#### Install and load example Visium dataset ####
InstallData("stxBrain")
brain <- LoadData("stxBrain", type = "anterior1")


#### Quality check ####
VlnPlot(brain, features = "nCount_Spatial")
VlnPlot(brain, features = "nFeature_Spatial")
FeatureScatter(brain, feature1 = "nCount_Spatial", feature2 = "nFeature_Spatial")

SpatialFeaturePlot(brain, features = "nCount_Spatial")
SpatialFeaturePlot(brain, features = "nFeature_Spatial")


#### Normalization ####
# option 1: sctransform residuals for all genes
brain <- SCTransform(brain, assay = "Spatial", verbose = FALSE)
# this is quite slow

# option 2: standard log normalization for comparison
# brain <- NormalizeData(brain, assay = "Spatial", verbose = FALSE)


#### Gene expression visualization ####
# illustrating a few options of the SpatialFeaturePlot function
SpatialFeaturePlot(brain, features = "Ttr")
SpatialFeaturePlot(brain, features = "Ttr", alpha = c(0.1, 1)) # changing transparency of spots with low values
SpatialFeaturePlot(brain, features = "Ttr", pt.size.factor = 2.5) # changing spot sizes
SpatialFeaturePlot(brain, features = "Ttr", stroke = .1) # adding border to spots


#### Dimensionality reduction & clustering ####
brain <- RunPCA(brain, assay = "SCT", verbose = FALSE)
brain <- FindNeighbors(brain, reduction = "pca", dims = 1:30)
brain <- FindClusters(brain, verbose = FALSE)
SpatialDimPlot(brain, label = TRUE, label.size = 3)

brain <- RunUMAP(brain, reduction = "pca", dims = 1:30)
DimPlot(brain, reduction = "umap", label = TRUE)

# highlighting clusters
SpatialDimPlot(brain, cells.highlight = CellsByIdentities(object = brain, idents = c(7, 4, 6, 3, 2, 0)), 
               facet.highlight = TRUE, ncol = 3)


#### Interactive plots ####
SpatialDimPlot(brain, interactive = TRUE)
SpatialFeaturePlot(brain, features = "Ttr", interactive = TRUE)


#### Identifying spatially variable features ####
# comparisons between clusters (here: between 5 and 6)
de_markers <- FindMarkers(brain, ident.1 = 5, ident.2 = 6)
# plot the top 3 genes with the highest expression in cluster 6 vs 5
SpatialFeaturePlot(object = brain, features = rownames(de_markers)[1:3], alpha = c(0.1, 1), ncol = 3)

# actually using spatial information to predict SVGs
# warning: this is slow!! Can be improved by installing package "Rfast2":
# install.packages('Rfast2')
brain <- FindSpatiallyVariableFeatures(brain, assay = "SCT", features = VariableFeatures(brain)[1:1000],
                                       selection.method = "moransi")
# plot the top-scoring genes
top.features <- head(SpatiallyVariableFeatures(brain, selection.method = "moransi"), 6)
SpatialFeaturePlot(brain, features = top.features, ncol = 3, alpha = c(0.1, 1))


