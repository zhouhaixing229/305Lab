#安装seurat包
#BiocManager::install("Seurat")
#BiocManager::install("harmony")
#install.packages(c('dplyr','patchwork','Rcpp','ggplot2'))
#setRepositories(ind = 1:3, addURLs = c('https://satijalab.r-universe.dev', 'https://bnprks.r-universe.dev/'))
#install.packages(c("BPCells", "presto", "glmGamPoi"))
#加载包
library(Seurat)
library(Rcpp)
library(harmony)
library(dplyr)
library(patchwork)
library(ggplot2)
#library(BPCells)
#library(presto)
#library(glmGamPoi)
##流程分析
############################################
#转换工作目录到数据及脚本文件中。切记！！！#
############################################
getwd()
dir()#查看目录下有什么
rm(list = ls())
setwd("E:/Acer2/02.singlecell/BULK/BULK3/GSE188711/第二次")
#方法 2：肘部图（碎石图），基于每个主成分对方差解释率的排名； 
load("CCA_obj.Rda")
ElbowPlot(seurat_object)

#基于PCA空间中的欧氏距离计算 nearest neighbor graph，优化任意两个细胞间的距离权重（输入上一步得到的 PC 维数）； 
#最小临近算法
seurat_object <- FindNeighbors(seurat_object, dims = 1:15)
#接着优化模型，resolution 参数决定下游聚类分析得到的分群数，对于3K左右的细胞，设为0.4-1.2能得到较好的结果(官方说明)；如果数据量增大，该参数也应该适当增大； 
#官方建议0.4-1.2之间，分辨率越低，分的群越少
seurat_object <- FindClusters(seurat_object, resolution = 0.4) 
#使用 Idents（）函数可查看不同细胞的分群； 查看前5个细胞的分群ID
head(Idents(seurat_object), 5) 

#tsne非线性降维
seurat_object <- RunTSNE(seurat_object, dims = 1:15) 
#用TSNEPlot函数绘制tsne图
tsneplot<-TSNEPlot(seurat_object,label = TRUE, pt.size = 1.5)+ NoLegend()
tsneplot
#用DimPlot函数绘制分组tsne图
tsneplot1 <- DimPlot(seurat_object, reduction = "tsne", group.by = "orig.ident", pt.size = 1.5)
tsneplot1
#绘制 Marker 基因的 tsne 图； 
FeaturePlot(seurat_object, features = c("MS4A1", "CD14")) 
#UMAP非线性降维
seurat_object <- RunUMAP(seurat_object, dims = 1:15)
head(seurat_object@reductions$umap@cell.embeddings) # 提取UMAP坐标值。
#用DimPlot函数绘制UMAP图
umapplot <- DimPlot(seurat_object, reduction = "umap",pt.size = 1.5,label = T)
umapplot
#用DimPlot函数绘制TSNE图
TSNEpplot <- DimPlot(seurat_object, reduction = "tsne",pt.size = 1.5,label = T)
TSNEpplot
levels(seurat_object$integrated_snn_res.0.5)
# 重置因子水平
seurat_object$integrated_snn_res.0.4 <- factor(seurat_object$integrated_snn_res.0.4)

#Dotplot绘图
DotPlot(
  seurat_object,
  features = c( "MS4A1", "CD79A", "VPREB3",#B cells
                "IL7R", "GIMAP7", "SARAF",#CD4+ T cells:
                "GZMK", "CCL5", "NKG7",#CD8+ T cells: 
                "IGKC", "IGHA1", "IGLC3",#Plasma cells: 
                "TFF3", "SPINK4", "AGR2",#Cancer cells:
                "TNFRSF4", "BATF", "TNFRSF18",#Treg cells: 
                "APOE", "C1QA", "C1QB",#M2-like macrophages:
                "S100A8", "CXCL8", "GOS2",#Neutrophils: 
                "IL1B", "EREG", "TIMP1",#M1-like macrophages: 
                "GNLY", "GZMA", "CCL5",#NK T cells: 
                "KLRB1", "IL7R", "CCL20",#TH17 cells: 
                "COL1A1", "COL3A1", "COL1A2",#Fibroblasts: 
                "TAGLN", "RGS5", "ACTA2",#Stromal cells: 
                "TPSB2", "TPSAB1", "CPA3",#Mast cells: 
                "PLVAP", "HSPG2", "IGFBP7",#Endothelial cells: 
                "TFF1", "PHGR1", "FABP1",#Cancer stem cells: 
                "TCL1A", "RGS13", "HIST1H4C",#Immature B cells: 
                "STMN1", "HMGB2", "HIST1H4C",#Transit amplifying cells: 
                "CCL19", "CCL22", "TXN",#Dendritic cells: 
                "MZB1", "IGHG3", "IGHM",#Unknown: 
                "XCL1", "XCL2", "AREG"#Unknown: 
  ),
  group.by = "integrated_snn_res.0.4",
  cols = c("#1e90ff", "#ff5a36")
) +theme(axis.text.x = element_text(angle = 90,hjust = 1,vjust = 0.5))

gene_list <- c( "MS4A1", "CD79A", "VPREB3", "IL7R", "GIMAP7", "SARAF",
                "GZMK", "CCL5", "NKG7", "IGKC", "IGHA1", "IGLC3",
                "TFF3", "SPINK4", "AGR2", "TNFRSF4", "BATF", "TNFRSF18",
                "APOE", "C1QA", "C1QB", "S100A8", "CXCL8", "GOS2",
                "IL1B", "EREG", "TIMP1", "GNLY", "GZMA", "CCL5",
                "KLRB1", "IL7R", "CCL20", "COL1A1", "COL3A1", "COL1A2",
                "TAGLN", "RGS5", "ACTA2", "TPSB2", "TPSAB1", "CPA3",
                "PLVAP", "HSPG2", "IGFBP7", "TFF1", "PHGR1", "FABP1",
                "TCL1A", "RGS13", "HIST1H4C", "STMN1", "HMGB2", "HIST1H4C",
                "CCL19", "CCL22", "TXN", "MZB1", "IGHG3", "IGHM",
                "XCL1", "XCL2", "AREG")

#遇到Error因此删除重复值重复行
duplicated_genes <- gene_list[duplicated(gene_list)]
print(duplicated_genes)
# 删除重复基因，保留唯一值
gene_list_unique <- unique(c( "MS4A1", "CD79A", "VPREB3", "IL7R", "GIMAP7", "SARAF",
                              "GZMK", "CCL5", "NKG7", "IGKC", "IGHA1", "IGLC3",
                              "TFF3", "SPINK4", "AGR2", "TNFRSF4", "BATF", "TNFRSF18",
                              "APOE", "C1QA", "C1QB", "S100A8", "CXCL8", "GOS2",
                              "IL1B", "EREG", "TIMP1", "GNLY", "GZMA", "CCL5",
                              "KLRB1", "IL7R", "CCL20", "COL1A1", "COL3A1", "COL1A2",
                              "TAGLN", "RGS5", "ACTA2", "TPSB2", "TPSAB1", "CPA3",
                              "PLVAP", "HSPG2", "IGFBP7", "TFF1", "PHGR1", "FABP1",
                              "TCL1A", "RGS13", "HIST1H4C", "STMN1", "HMGB2", "HIST1H4C",
                              "CCL19", "CCL22", "TXN", "MZB1", "IGHG3", "IGHM",
                              "XCL1", "XCL2", "AREG"))

# 确保没有重复
print(gene_list_unique)
DotPlot(
  seurat_object,
  features = gene_list_unique,
  group.by = "integrated_snn_res.0.5",
  cols = c("#1e90ff", "#ff5a36")
) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

#为分群重新指定细胞类型 #第一次注释
#注释信息如下：
#0 "TH 17 cells", 
#1 "NK T cells", 
#2 "Neutrophils", 
#3 "Plasma cells", 
#4 "Cancer stem cells",#也把他叫做Cancer cells
#5 "B cells", 
#6 "M2-like macropahge", 
#7 "Treg cells", 
#8 "Endothelial cells",
#9 "Cancer cells",
#10 "Mast cells"

####第二次注释-详细####
# Define cluster-to-cell type mapping
cluster_annotations <- c(
  "0" = "TH17 cells",
  "1" = "Neutrophils",
  "2" = "Cancer cells",
  "3" = "Plasma cells",
  "4" = "M2-like macrophages",
  "5" = "NK T cells",
  "6" = "B cells",
  "7" = "Treg cells",
  "8" = "B cells",
  "9" = "Plasma cells",
  "10" = "Stromal cells",
  "11" = "Mast cells",
  "12" = "Endothelial cells"
)
names(cluster_annotations)
names(cluster_annotations) <- levels(seurat_object)
#seurat_object <- RenameIdents(seurat_object, cluster_annotations) 
# Add cell type annotations to metadata
seurat_object$cell_type <- cluster_annotations[as.character(seurat_object$integrated_snn_res.0.5)]
#绘制 tsne 图(修改标签后的)； 
tsneplot2<-TSNEPlot(seurat_object,label = TRUE, pt.size = 1.4) 
tsneplot2
#右侧有图注
DimPlot(
  seurat_object,
  reduction = "tsne",
  label = TRUE,
  pt.size = 0.6
) +
  theme(
    text = element_text(size = 10),
    legend.position = "right"  # 图注放到右边
  )

####高级分析####
library(Seurat)
library(GSVA)
library(GSEABase)
# 替换为你的文件路径
setwd("E:/Acer2/02.singlecell/BULK/BULK3/GSE188711/第二次")
seurat_object <- readRDS("seurat_object_第二版_250328type整合.rds")
#------------------------------------------------------------------------------------------------------------
####提取M2-like macrophages####
m2_cells <- subset(seurat_object, idents = "M2-like macrophages")
####细胞堆叠图####
#加载相关R包
library(Seurat)
library(ggplot2)
dim(m2_cells)
#提取细胞在细胞亚群和样本的分布数据
m2_cells[["celltype"]]<-Idents(m2_cells)
stat<-table(m2_cells$type,m2_cells$celltype)
stat<-as.data.frame(stat)
colnames(stat)<-c('type','celltype','Freq')
# 修改Sample列的因子顺序
m2_cells$type <- factor(m2_cells$type, levels = c("MAGI3 low", "MAGI3 high"))
#绘制基础的数量堆叠图形
p1<-ggplot(data = stat,aes(x = type,y = Freq, fill = celltype))+
  geom_bar(stat = 'identity',position = 'stack')
#position='stack'是数量堆叠图,positon='fill'是比例堆叠图
p1

#更改配色、坐标轴名称、柱子的大小
color<-c("#00468B","#925E9F","#759EDD","#0099B4","#42B540","#76D1B1","#B8D24D",
         "#EDE447","#FAB158","#FF7777","#FD0000","#AD002A","#AE8691","#CE9573",
         "#756455")
p2<-ggplot(data = stat,aes(x = type,y = Freq, fill = celltype))+
  geom_bar(stat = 'identity',position = 'stack',width = 0.5)+
  labs(x = "Sample",y = "Cell Number")+
  scale_fill_manual(values = color)+
  guides(fill = guide_legend(ncol = 1,bycol = T,override.aes = list(size = 5)))
p2

#自定义主题
mytheme<-theme(panel.background = element_rect(fill = 'white',color = 'black'),
               panel.grid = element_line(color = 'white'),
               axis.title.y = element_text(face = 'bold',color = 'black',size = 14),
               axis.title.x = element_text(face = 'bold',color = 'black',size = 14),
               axis.text.y = element_text(colour = 'black',size = 12),
               axis.text.x = element_text(color = 'black',size = 12,angle = 45,vjust = 0.6),
               legend.title = element_blank(),
               legend.text = element_text(color = 'black',size = 14),
)
p3<-p2+mytheme
p3
####提取M2-like macrophages####
#-------------------------------------------------------------------------------------------------
####炎症图####
# 假设你的长表数据为 df，至少包含这三列：
#   HALLMARK_INFLAMMATORY_RESPONSE1         —— 炎症评分 (数值)
#   Sample        —— 样本编号/名称（因子/字符）
#   group   —— "Low MAGI3" / "High MAGI3" 两组标签
#
# 如果你的列名不同，改成相应的列名即可：
# df <- read.delim("your_file.txt", check.names = FALSE)
FeaturePlot(
  seurat_object, 
  features = "HALLMARK_INFLAMMATORY_RESPONSE1",  # 替换为实际基因名称
  reduction = "tsne",# 指定使用 t-SNE 结果
) +
  ggtitle("t-SNE Visualization of Gene Expression")  # 可选：添加标题

## ========= 面板 K：按样本的提琴图 + 抖动散点 =========
p <- VlnPlot(
  seurat_object,
  features = "HALLMARK_INFLAMMATORY_RESPONSE1",
  group.by = "orig.ident",
  pt.size = 0.3,              # 更小的点
  adjust = 1
) +
  geom_boxplot(
    width = 0.15, 
    alpha = 0.3, 
    outlier.shape = NA, 
    colour = "black"
  ) +
  scale_fill_manual(
    values = c("#E64B35", "#4DBBD5", "#00A087", 
               "#F39B7F", "#3C5488", "#8491B4")
  ) +
  coord_cartesian(ylim = c(-0.2, 0.6)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "right"
  ) +
  labs(y = "Inflammatory score", fill = "Sample")
p + geom_jitter(size = 0.1, alpha = 0.1, color = "grey40", width = 0.15)
print(p)
####MAGI3分组####
library(ggpubr)
seurat_object@meta.data$MAGI3_group <- ifelse(
  seurat_object@meta.data$type == "MAGI3 high", "Low MAGI3", "High MAGI3"
)
# 调整分组顺序
seurat_object@meta.data$MAGI3_group <- factor(
  seurat_object@meta.data$MAGI3_group,
  levels = c("Low MAGI3", "High MAGI3")   # 这里定义顺序，Low 在左
)

# 画图
p <- VlnPlot(
  seurat_object,
  features = "HALLMARK_INFLAMMATORY_RESPONSE1",
  group.by = "MAGI3_group",
  pt.size = 0.3,
  adjust = 1
) +
  geom_boxplot(width = 0.15, alpha = 0.3, outlier.shape = NA, colour = "black") +
  scale_fill_manual(values = c("Low MAGI3"="#E64B35", "High MAGI3"="#4DBBD5")) +
  coord_cartesian(ylim = c(-0.2, 0.6)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "right"
  ) +
  labs(y = "Inflammatory score", fill = "Sample")

p + geom_jitter(size = 0.1, alpha = 0.1, color = "grey40", width = 0.15)

#统计学计算
# 取出数值和分组
scores <- seurat_object@meta.data$HALLMARK_INFLAMMATORY_RESPONSE1
groups <- seurat_object@meta.data$MAGI3_group

# Wilcoxon 秩和检验
res <- wilcox.test(scores ~ groups)
res$p.value

# 添加统计学检验（Wilcoxon）
p <- VlnPlot(
  seurat_object,
  features = "HALLMARK_INFLAMMATORY_RESPONSE1",
  group.by = "MAGI3_group",
  pt.size = 0.3,
  adjust = 1
) +
  geom_boxplot(width = 0.15, alpha = 0.3, outlier.shape = NA, colour = "black") +
  scale_fill_manual(values = c("Low MAGI3"="#E64B35", "High MAGI3"="#4DBBD5")) +
  coord_cartesian(ylim = c(-0.2, 0.6)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 12),
    axis.text.y = element_text(size = 12),
    legend.position = "right"
  ) +
  labs(y = "Inflammatory score", fill = "Sample") +
  geom_jitter(size = 0.1, alpha = 0.1, color = "grey40", width = 0.15) +
  stat_compare_means(
    method = "wilcox.test",           # 或 "t.test"
    label = "p.signif",               # 显示星号（****）
    comparisons = list(c("Low MAGI3", "High MAGI3")),
    tip.length = 0.01,
    bracket.size = 0.6,
    size = 6                          # 星号字号
  )

print(p)
