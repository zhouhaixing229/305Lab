setwd('~/YYM/0205/Myeloid重新注释')
####重新注释；重新将巨噬细胞进行分群####
library(Seurat)
library(harmony)
library(pheatmap)
library(ggplot2)
library(gplots)
library(ComplexHeatmap)
library(ggplot2)
library(dplyr)
library(monocle)
rm(list = ls()) # 删除已存在的所有变量
Myeloid <- readRDS(file = "solo_Myeloid.rds")
DimPlot(Myeloid,reduction = "tsne", group.by = "celltype",label = T)
DimPlot(Myeloid,reduction = "umap", group.by = "RNA_snn_res.0.9", label = T)
# 绘制 DotPlot
p <- DotPlot(Myeloid, group.by = "RNA_snn_res.0.9",features = unique(c("Il1b","Ly6c1","Ly6c2","Birc5","Mgl2","Spp1","C1qc","Folr2","Igf2","Ccl3","Apobec3a","Isg15","Ccr2","Ccl2","Stat1","Nos2","Tnf","Cxcl9","Cxcl10"
                                                                       ,"Ccl3", "Ccl4", "Tnf", "Cxcl9", "Cxcl10", "Il12b", "Nos2", 
                                                                       "Stat1", "Irf5", "H2-Ab1", "Cd74", "Il1b", "Il6", "Il1a", 
                                                                       "Ccr2", "Ly6c1", "Cd14", "Myd88", "Tlr4", "Ciita","Lgmn","Igf2","Igfbp4","Hmox1","Ftl1","Stmn1")), assay = 'RNA') + coord_flip()

p <- DotPlot(Myeloid, features = unique(c("Il1b","Ly6c1","Ly6c2","Birc5","Mgl2","Spp1","C1qc","Folr2","Igf2","Ube2c", "Pclaf", "Nusap1", "Mt1", "Tmsb10", "Ccnb2", "Mthfd2",
                                          "Isg15", "Ifit3", "Gbp2", "Birc5", "Bst2", "Cxcl10", "Cxcl1", 
                                          "Ccl2", "Bri3", "Alyref", "Gnas", "Rac1", "Cd74", "H2-K1", 
                                          "H2-D1", "H2-Ab1", "H2-T22", "B2m", "Cd74", "Anxa1", "Psmb8", 
                                          "Stat1", "Pimreg", "H2-Eb1", "mt-Co3", "Ly6e", "Usp18", "Ero1l", 
                                          "Gbp4", "Hsph1", "Plk1", "Crabp2", "Ccl7")), assay = 'RNA') + coord_flip()
#M1 M2 Dotplot图
# 小鼠对应的 marker 基因
marker_genes_mouse <- unique(c(
  # M1 markers
  "Cd86", "Cd80", "Nos2", "Il1b", "Tnf", "Cxcl9", "Cxcl10", "Cxcl11",  
  # M2 markers
  "Cd163", "Mrc1", "Arg1", "Il10", "Tgfb1", "Chi3l1", "Msr1", 
  # M0 markers
  "Csf1r", "Cd68", "H2-Ab1", "Ccr2", 
  # Monocytes markers
  "Cd14", "Fcgr3", "Ccr2", "Lyz2", "S100a8", "S100a9", "Itgam"
))
# DotPlot 绘制
p <- DotPlot(
  Myeloid, 
  group.by = "RNA_snn_res.0.9", # 分组
  features = marker_genes_mouse,     # 替换为 marker 基因
  assay = 'RNA'
) + coord_flip()
# 显示图
p

# 显示图形
print(p)
Idents(Myeloid) <- Myeloid$RNA_snn_res.0.7
Myeloid@meta.data$celltype <- as.character(Myeloid@meta.data$celltype)
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(0)] <- "Stmn1+ Macro"
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(1)] <- 'Ly6c1+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(2)] <- 'C1qc+ TAM '
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(3)] <- 'CD74+ Macro'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(4)] <- 'Spp1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(5)] <- 'C1qc+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(6)] <- 'Il1b+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(7)] <- 'Il1b+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.7 %in% c(8)] <- 'Mgl2+ Macro'
# 显示图形
print(p)
Idents(Myeloid) <- Myeloid$RNA_snn_res.0.9
Myeloid@meta.data$celltype <- as.character(Myeloid@meta.data$celltype)
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(0)] <- 'Spp1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(1)] <- 'Stat1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(2)] <- 'Stmn1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(3)] <- 'Il1b+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(4)] <- 'Ly6c1+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(5)] <- 'CD74+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(6)] <- 'Il1b+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(7)] <- 'Il1b+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(8)] <- 'Spp1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(9)] <- 'C1qc+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(10)] <- 'Isg15+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(11)] <- 'Mgl2+ TAM'
library(Seurat)
library(ggrepel)
DimPlot(
  object = Myeloid,
  reduction = "umap",
  group.by = "celltype",
  label = TRUE,          # 添加标签
  label.size = 3         # 调整标签字体大小（默认大小为 4）
)
library(Seurat)
library(ggrepel)
library(dplyr)
# 提取 tSNE 坐标和 celltype 信息
tsne_data <- as.data.frame(Myeloid@reductions$tsne@cell.embeddings)  # 获取 tSNE 坐标
tsne_data$celltype <- Myeloid@meta.data$celltype                     # 添加 celltype 信息
# 计算每种 celltype 的中心点
celltype_centers <- tsne_data %>%
  group_by(celltype) %>%
  summarize(tSNE_1 = mean(tSNE_1), tSNE_2 = mean(tSNE_2))  # 计算中心点
# 绘制 DimPlot 并防止标签重叠，保留横纵坐标线
DimPlot(
  object = Myeloid,
  reduction = "tsne",
  group.by = "celltype",
  label = FALSE               # 禁用默认标签
) +
  geom_text_repel(
    data = celltype_centers,  # 使用计算的中心点数据
    aes(x = tSNE_1, y = tSNE_2, label = celltype),
    size = 4,                 # 调整标签字体大小
    box.padding = 0.5,        # 增加标签之间的间距
    point.padding = 0.5,      # 增加点和标签的间距
    segment.color = "grey50", # 连接线颜色
    max.overlaps = Inf        # 允许无限数量的标签显示
  ) +
  theme_minimal() +           # 使用简洁主题
  theme(
    text = element_text(size = 12),             # 调整整体文字大小
    panel.grid.major = element_blank(),         # 去除主网格线
    panel.grid.minor = element_blank(),         # 去除次网格线
    axis.line = element_line(color = "black"),  # 保留坐标轴线（黑色）
    axis.ticks = element_line(color = "black")  # 保留坐标轴刻度线
  )
saveRDS(Myeloid, file = "solo_Myeloid新注释后.rds")
# 读取已保存的 Seurat 对象
Myeloid <- readRDS(file = "solo_Myeloid新注释后.rds")
# 检查对象是否正确加载
print(Myeloid)          # 打印对象的基本信息
DimPlot(Myeloid)        # 绘制降维图，检查数据
####注释成M1-M2-like TAM####
Idents(Myeloid) <- Myeloid$RNA_snn_res.0.9
Myeloid@meta.data$celltype <- as.character(Myeloid@meta.data$celltype)
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(0)] <- 'Spp1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(1)] <- 'Stat1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(2)] <- 'Stmn1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(3)] <- 'Il1b+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(4)] <- 'Ly6c1+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(5)] <- 'CD74+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(6)] <- 'Il1b+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(7)] <- 'Il1b+ Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(8)] <- 'Spp1+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(9)] <- 'C1qc+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(10)] <- 'Isg15+ TAM'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(11)] <- 'Mgl2+ TAM'
####M1-M2-mono重新注释####
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(0)] <- 'Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(1)] <- 'M2-like macrophages'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(2)] <- 'Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(3)] <- 'M1-like macrophages'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(4)] <- 'Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(5)] <- 'M2-like macrophages'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(6)] <- 'M1-like macrophages'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(7)] <- 'M1-like macrophages'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(8)] <- 'Mono'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(9)] <- 'M2-like macrophages'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(10)] <- 'M1-like macrophages'
Myeloid@meta.data$celltype[Myeloid@meta.data$RNA_snn_res.0.9 %in% c(11)] <- 'M2-like macrophages'

DimPlot(
  object = Myeloid,
  reduction = "tsne",
  group.by = "celltype",
  label = FALSE               # 禁用默认标签
) +
  geom_text_repel(
    data = celltype_centers,  # 使用计算的中心点数据
    aes(x = tSNE_1, y = tSNE_2, label = celltype),
    size = 4,                 # 调整标签字体大小
    box.padding = 0.5,        # 增加标签之间的间距
    point.padding = 0.5,      # 增加点和标签的间距
    segment.color = "grey50", # 连接线颜色
    max.overlaps = Inf        # 允许无限数量的标签显示
  ) +
  theme_minimal() +           # 使用简洁主题
  theme(
    text = element_text(size = 12),             # 调整整体文字大小
    panel.grid.major = element_blank(),         # 去除主网格线
    panel.grid.minor = element_blank(),         # 去除次网格线
    axis.line = element_line(color = "black"),  # 保留坐标轴线（黑色）
    axis.ticks = element_line(color = "black")  # 保留坐标轴刻度线
  )
saveRDS(Myeloid, file = "solo_Myeloid0207_02.rds")
