setwd('C:/Users/yym/Desktop/DYKR-202410-S201_Deliverables_2024-12-18')
Integration.SeuratObject <- readRDS('Integration.SeuratObject.rds')
DimPlot(Integration.SeuratObject,split.by = "group")
# 绘制 FeaturePlot
FeaturePlot(
  object = Integration.SeuratObject,     # Seurat 对象
  features = "MAGI3",  # 替换为你感兴趣的基因
  reduction = "umap",      # 使用的降维方法，比如 UMAP 或 PCA
  cols = c("lightgrey", "blue"),  # 颜色梯度，低表达和高表达颜色
  label = TRUE,            # 是否在图上标注聚类
  label.size = 4           # 标注字体大小
)
library(Seurat)
FeaturePlot(Integration.SeuratObject, features = "STAT3")
# 查看所有基因名称
rownames(Integration.SeuratObject)
DefaultAssay(Integration.SeuratObject) <- "RNA"
# 修改基因名为小写
FeaturePlot(
  object = Integration.SeuratObject,
  features = c("Pdzk1", "Magi3"),  # 确保基因名称的大小写匹配
  reduction = "umap",              # 使用 UMAP 可视化
  cols = c("lightgrey", "blue"),   # 设置颜色梯度
  label = TRUE,
  split.by = "group"# 显示聚类标签
)

# 检查基因是否存在
c("PDZK1", "MAGI3") %in% rownames(Integration.SeuratObject)
FeaturePlot(
  object = Integration.SeuratObject,
  features = c("Pdzk1", "Magi3"),  # 替换为感兴趣的基因名称
  reduction = "tsne",              # 指定使用 t-SNE 作为降维方法
  cols = c("lightgrey", "blue"),   # 设置表达梯度颜色
  label = TRUE,                    # 是否显示细胞聚类标签
  label.size = 4,
  split.by = "group"# 标签字体大小
)
