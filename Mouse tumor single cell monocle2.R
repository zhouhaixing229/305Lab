
setwd('C:/Users/Fancy/Desktop/桌面/DYKR-202410-S201_Deliverables_2024-12-18/西柚云_0205_monocle2/0205_monocle2/new2')
load("0207MC38_MAG_WTmice.rdata")
rm(list = ls()) # 删除已存在的所有变量
#小鼠单细胞测序数据开始跑GO!GO!GO!
library(Seurat)
#没有安装包的需要先安装这些包
library(tidyverse)
library(magrittr)
library(RColorBrewer)
library(reshape2)
library(Biobase)
library(ggsci)
library(ggpubr)
library(data.table)

#BiocManager::install("monocle")
# install.packages("./monocle_2.24.0.tar(1).gz", repos = NULL, type = "source")
# 加载Biobase包
library(monocle)#没有安装包的需要先安装这些包
seurat <- readRDS('solo_Myeloid0207_02.rds')
# 确认元数据的结构
head(seurat@meta.data)
# 筛选细胞属于目标样本的其中一个样本
target_cells <- rownames(seurat@meta.data)[seurat@meta.data$orig.ident %in% c("MC38_MAGI3_WTmice")]
# 筛选细胞属于目标样本的"GSM5585121", "GSM5585119"两个样本
target_cells <- rownames(seurat@meta.data)[seurat@meta.data$orig.ident %in% c("MC38_MAGI3_WTmice", "MC38_NC_WTmice")]
# 提取目标样本对应的 Seurat 子集
seurat_subset <- subset(seurat, cells = target_cells)
seurat <- seurat_subset 
rm(seurat_subset)
#省去后面JoinLayers的步骤，因为不需要，小鼠单细胞测序数据是很好的数据结构，标准v5
#因为Seurat v5版本新增一个Layers，这里得join一下断层数据，不然后边findallmarkers要报错
#seurat<- JoinLayers(seurat)
#seurat <- readRDS("seurat_object.rds")
#saveRDS(seurat, file = "seurat_object.rds")

set.seed(12345)
setwd('~/YYM/0205')

#先看一下都有哪些细胞类型
unique(seurat$celltype)
#将seurat对象的celltype赋予给ident
Idents(seurat) <- seurat@meta.data$celltype
# 01选择需要构建细胞分化轨迹的细胞类型（subset提取感兴趣的名字，上面已经准备好名字了）
seurat=subset(seurat,idents = c("M2-like macrophages","M1-like macrophages","Mono"))
unique(seurat$celltype)
table(seurat$celltype)
# 02构建monocle独有的celldata对象
expr_matrix=seurat@assays[["RNA"]]@counts#使用counts表达值(第一个准备文件：基因count矩阵)
sample_sheet<-seurat@meta.data#将实验信息赋值新变量（第二个准备文件：细胞表型信息-metadata）
gene_annotation=data.frame(gene_short_name=rownames(seurat))#构建一个含有基因名字的数据框
rownames(gene_annotation)=rownames(seurat)#（第三个文件：基因名为行名的基因名数据框）
pd <- new("AnnotatedDataFrame", data = sample_sheet)#将实验信息变量转化为monocel可以接收的对象
fd <- new("AnnotatedDataFrame", data = gene_annotation)#将基因注释变量转化为monocle可以接收的对象
cds <- newCellDataSet(expr_matrix, phenoData = pd, featureData = fd,expressionFamily=negbinomial.size())#创建一个monocle的对象
cds #cellData对象；monocle独有
# 03相当于归一化Size factors帮助标准化基因在细胞间的差异, "dispersion"值帮助后面的差异表达分析执行。
cds <- estimateSizeFactors(cds) 
cds <- estimateDispersions(cds)
#04.数据降维_UP主：小碗爱豌豆_数据降维方法
# 过滤掉表达量小于10个细胞的基因
cds = detectGenes(cds, min_expr = 0.1)
print(head(fData(cds)))
expressed_genes = row.names(subset(fData(cds), num_cells_expressed >= 10))

# 选择一、使用Monocle选择高变基因
disp_table = dispersionTable(cds)
disp.genes = subset(disp_table, mean_expression >= 0.01 & 
                      dispersion_empirical >= 1 * dispersion_fit)$gene_id  # 基因表达的变化程度较大

# 将高变基因加入cds对象中
cds = setOrderingFilter(cds, disp.genes)
plot_ordering_genes(cds)

# 选择二、使用Seurat选择高变基因
#Variable_gene = VariableFeatures(scRNAsub)
#cds = setOrderingFilter(cds, Variable_gene)
#plot_ordering_genes(cds)

# 选择三、使用cluster的差异基因
#marker = FindAllMarkers(scRNAsub)
#marker_gene = subset(marker, p_val_adj < 0.05)$gene
#cds = setOrderingFilter(cds, marker_gene)
#plot_ordering_genes(cds)
# 降级到旧版本的 igraph
#remove.packages("igraph")
library(igraph)
# 降维（运行速度较慢）
cds = reduceDimension(cds, max_components = 2, reduction_method = "DDRTree")
# 排序
cds = orderCells(cds, reverse = F)
# 手动设置轨迹的起点
cds = orderCells(cds, root_state = 1)#MAGI3
# 保存 cds 对象
save(cds, file = "new2/0207MC38_zong_WTmice.rdata")

#画图
#第一版基础绘图
p1 = plot_cell_trajectory(cds, color_by = "State") +
  scale_colour_manual(values = c("#7A0010", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B")) +
  theme(axis.title = element_text(size = 20),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(1.5, "mm"),
        axis.text = element_text(size = 12),
        plot.background = element_rect(colour = "white"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
        plot.title = element_text(size = 25, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 18, vjust = 0),
        legend.text = element_text(size = 12),
        legend.position = "right")
p2 = plot_cell_trajectory(cds, color_by = "celltype") +
  scale_colour_manual(values = c("#4B3F91","#BB66FF","#1B5A31","#66C2A5","#ABDDA4","#E6F598" )) +
  theme(axis.title = element_text(size = 20),
        axis.line = element_blank(), 
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(1.5, "mm"),
        axis.text = element_text(size = 12),
        plot.background = element_rect(colour = "white"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
        plot.title = element_text(size = 25, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 18, vjust = 0),
        legend.text = element_text(size = 12),
        legend.position = "right")
p3 = plot_cell_trajectory(cds, color_by = "Pseudotime") +
  theme(axis.title = element_text(size = 20),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(1.5, "mm"),
        axis.text = element_text(size = 12),
        plot.background = element_rect(colour = "white"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
        plot.title = element_text(size = 25, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 18, vjust = 0),
        legend.text = element_text(size = 12),
        legend.position = "right")
# 将 p1, p2 和 p3 合并为一个图形
plot1 = p1 + p2 + p3
plot1

#特定基因表达#这里的State变量可以变换，变换成celltype
s.genes = c("Arg1","Mrc1","Il1b")
p1 = plot_genes_jitter(cds[s.genes, ], grouping = "celltype", color_by = "celltype") +
  scale_colour_manual(values = c("#7A0010", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B")) +
  theme(axis.title = element_text(size = 20),
        axis.line.x = element_blank(),
        axis.line.y = element_blank(),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(1.5, "mm"),
        axis.text = element_text(size = 12),
        plot.background = element_rect(colour = "white"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
        plot.title = element_text(size = 25, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 18, vjust = 0),
        legend.text = element_text(size = 12),
        legend.position = "right")
p2 = plot_genes_violin(cds[s.genes, ], grouping = "celltype", color_by = "celltype") +
  scale_fill_manual(values = c("#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B")) +
  theme(axis.title = element_text(size = 20),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(1.5, "mm"),
        axis.text = element_text(size = 12),
        plot.background = element_rect(colour = "white"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
        plot.title = element_text(size = 25, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 18, vjust = 0),
        legend.text = element_text(size = 12),
        legend.position = "right")
p3 = plot_genes_in_pseudotime(cds[s.genes, ], color_by = "celltype") +
  scale_colour_manual(values = c("#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B")) +
  theme(axis.title = element_text(size = 20),
        axis.line = element_blank(),
        axis.ticks = element_line(color = "black", linewidth = 1),
        axis.ticks.length = unit(1.5, "mm"),
        axis.text = element_text(size = 12),
        plot.background = element_rect(colour = "white"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 1.5),
        plot.title = element_text(size = 25, face = "bold", hjust = 0.5),
        legend.title = element_text(size = 18, vjust = 0),
        legend.text = element_text(size = 12),
        legend.position = "right") 
plot2 = p1 + p2 + p3
plot2
ggsave("graph/monocle2_gene_plot.pdf", plot = plot2, width = 15, height = 4)
ggsave("graph/monocle2_gene_plot.tiff", plot = plot2, width = 15, height = 4, dpi = 300)

#细胞密度图
p4 = ggplot(pData(cds), aes(Pseudotime, colour = celltype, fill = celltype)) +
  geom_density(bw = 0.5, linewidth = 1, alpha = 0.5) +
  scale_color_manual(values = c("#E6F598", "#ABDDA4", "#66C2A5", "#3288BD", "#5E4FA2")) +
  scale_fill_manual(values = c("#E6F598", "#ABDDA4", "#66C2A5", "#3288BD", "#5E4FA2")) +
  theme_classic() +
  theme(axis.title = element_text(size = 20),
        axis.text = element_text(size = 12),
        axis.line = element_line(linewidth = 1.2),
        axis.ticks = element_line(linewidth = 1.2),
        axis.ticks.length = unit(2, "mm"),
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 18),
        legend.position = "top")
p4
ggsave("graph/monocle2_Cell_Density_cell.types.pdf", plot = p4, width = 8, height = 6)
ggsave("graph/monocle2_Cell_Density_cell.types.tiff", plot = p4, width = 8, height = 6, dpi = 300)

# 寻找差异基因, 基于monocle方法 (运行时间较长)
Pseudotime_diff = differentialGeneTest(cds, cores = 20, fullModelFormulaStr = "~sm.ns(Pseudotime)")
head(Pseudotime_diff)
Pseudotime_diff = Pseudotime_diff[order(Pseudotime_diff$qval), ]
write.csv(Pseudotime_diff, "data/Pseudotime_diff.csv")

# 筛选显著基因
Pseudotime_diff = read.csv("data/Pseudotime_diff.csv", row.names = 1, check.names = F)
DEGs = Pseudotime_diff[which(Pseudotime_diff$qval < 0.01 & Pseudotime_diff$num_cells_expressed > 100), ]

# 绘制热图
gene = DEGs[order(DEGs$qval), "gene_short_name"][1:200]
plot3 = plot_pseudotime_heatmap(cds[gene, ], 
                                num_clusters = 2,
                                cores = 2, 
                                show_rownames = T,
                                return_heatmap = T,
                                use_gene_short_name = T)
plot3
pdf("graph/Liver_tumor_Myeloid_monocle2_heatmap.pdf", width = 12, height = 18)
print(plot3)
dev.off()


# 如果您使用的是CRAN源，降级方法如下：
#remove.packages("igraph")
#install.packages("igraph", version = "1.2.11")
#remove.packages(c("ggraph", "monocle", "tidygraph", "leidenbase", "leiden", "Seurat"))
#packageVersion("monocle")
#find.package("igraph")
#unlink(find.package("igraph"), recursive = TRUE)
#library("igraph")
####运行完orderCells，保存数据####
save.image(file = "20250201_cds_done.RData")  # 保存所有对象到my_workspace.RData
#rm(list = ls()) # 删除已存在的所有变量

load("orderCells_cds_done.RData")
p1=plot_cell_trajectory(cds, color_by = "State") +theme(text = element_text(size = 18))  
#设置字体大小为 18 #可视化鉴定的State
p1
ggsave(p1,filename = 'monocle2_state_trajectory.pdf', width = 12, height = 9)
p1=plot_cell_trajectory(cds, color_by = "celltype") +  #可视化细胞类型
  theme(text = element_text(size = 18))  # 设置字体大小为 18

p1
ggsave(p1,filename = 'monocle2_celltype_trajectory.pdf', width = 12, height = 9)
# 保存排序所需要的拟时间值与细胞state值

#4.按发育时间分类画轨迹图，可以与state的图对应上
p2=plot_cell_trajectory(cds, color_by = "Pseudotime")+
  theme(text = element_text(size = 18))  # 设置字体大小为 18
p2
ggsave(p2,filename = 'monocle2_Pseudotime.pdf', width = 12, height = 9) 

#####注意 拟时间可能会与实际的生物学方向相反，如果你具有一定的先验知识，那么你可以反转这一进程
ori.pse <- plot_cell_trajectory(cds, color_by = "Pseudotime")
suppressWarnings(cds <- orderCells(cds,reverse = T))
revserse.pse <- plot_cell_trajectory(cds, color_by = "Pseudotime")
ori.pse|revserse.pse#很明显，拟时序进行了一个重新排序

#指定细胞分化轨迹的起始点，即设置root cell。
#自定义了一个名为GM_state的函数，函数主要计算包含特定类型细胞最多的state，并返回state编号
#即特定细胞类型最多的state为指定起点
GM_state <- function(cds){
  if (length(unique(pData(cds)$State)) > 1){
    T0_counts <- table(pData(cds)$State, pData(cds)$celltype)[,"Mono"]
    return(as.numeric(names(T0_counts)[which(T0_counts == max(T0_counts))]))
  } else {return (1)}
}
#有时间点采样，就将imm_cell_type改成hours；0时刻为起始状态
cds <- orderCells(cds, root_state = GM_state(cds)) #指定分化起始点，排序细胞

#cds=orderCells(cds,root_state=2)  
#plot_cell_trajectory(cds,color_by = "Pseudotime")

# 指定起点后，绘制细胞伪时间轨迹图与分支图
p2=plot_cell_trajectory(cds, color_by = "Pseudotime")#按pseudotime（伪时间）来可视化细胞分化轨迹
p2
ggsave(p2,filename = 'monocle2_Pseudotime.pdf', width = 12, height = 9) 

p1+p2
ggsave('monocle2_celltype_Pseudotime.pdf', width = 20, height = 9)


plot_cell_trajectory(cds, color_by = "State")+
  facet_wrap(~State, nrow = 2)#facet_wrap函数可以把每个state单独highlight
ggsave(filename = 'monocle2_facet_celltype.pdf') 

####按celltype分类画轨迹图，并按分支点分类，每个celltype的细胞分别标出####
p3=plot_cell_trajectory(cds, color_by = "celltype")+
  facet_wrap(~celltype, nrow = 5) +
  theme(text = element_text(size = 25))  # 设置字体大小为 18
p3
ggsave(p3,file='monocle2_celltype分开.pdf', width = 12, height = 18)

## 可视化特定基因在各个state的表达(可辅助判断细胞起点)
#注意：可以可视化一些增殖基因在哪些state高表达（一般干性细胞高表达或细胞周期marker）
#然后可以假设其为分化起点。（当然也可以看自身感兴趣的）
blast_genes <- row.names(subset(fData(cds),gene_short_name %in% c("Ccl2")))#获取特定基因向量
plot_genes_jitter(cds[blast_genes,],grouping = "State",min_expr = 0.1)
ggsave(filename = 'monocle2_cycling_gene_state.pdf')
blast_genes <- row.names(subset(fData(cds),gene_short_name %in% c("CCL5", "TCEA1", "RB1CC1")))#获取特定基因向量
plot_genes_jitter(cds[blast_genes,],grouping = "State",min_expr = 0.1)#可视化基因表达，散点图
ggsave(filename = 'monocle2_specific_gene_state.pdf') 
plot_genes_jitter(cds[blast_genes,],grouping = "celltype",min_expr = 0.1)#可视化基因表达，散点图
ggsave(filename = 'monocle2_specific_gene_celltype.pdf') 
#以上是源代码，为了便利，看M1M2评分
blast_genes <- row.names(subset(fData(cds),gene_short_name %in% c("Cd86", "Cd80", "Nos2", "Il1b", "Tnf", "Cxcl9", "Cxcl10", "Cxcl11")))#获取特定基因向量
plot_genes_jitter(cds[blast_genes,],grouping = "State",min_expr = 0.1)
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
cds_expressed_genes <-  row.names(subset(fData(cds),num_cells_expressed >= 10))
cds_filtered <- cds[cds_expressed_genes,]
cds_subset <- cds_filtered[c('Ccl2'),]
plot_genes_in_pseudotime(cds_subset, color_by = "celltype")

#3.鉴定伪时间相关的基因，即分化过程相关 ----------------------------------------------------
#鉴定伪时间相关的基因，即分化过程（state）相关的差异基因（可以指定计算个数，20可为100）
expressed_genes <- row.names(subset(fData(cds),num_cells_expressed >= 10))#（数量过滤低表达基因）
diff_test_res=differentialGeneTest(cds[expressed_genes[1:1000],],fullModelFormulaStr = "~sm.ns(Pseudotime)",cores=4)#鉴定伪时间相关的基因，即分化过程相关
write.csv(diff_test_res,file='diff_test_res.csv') 
## 注意可以将top3g改成任何自身感兴趣的基因，进行可视化
top5g = c("Il1b","Mrc1","Ccl2")
top5g = c("Ccl2")
top5g=rownames(diff_test_res[order(diff_test_res$qval),])[1:5]           #top 5个显著基因
plot_genes_in_pseudotime(cds[top5g,], color_by="celltype", ncol = 1) +   #top 5个显著基因，可视化，pseudotime作为横坐标
  theme(text = element_text(size = 15))     #设置字体大小为 18
ggsave(filename = 'monocle2_significant_gene.pdf') 
write.csv(top5g,file='monocle_deg_top5.csv')#可以top10、top100按需改动数字即可
while (!is.null(dev.list())) {
  dev.off()
}


####伪时间相关基因热图####
library(viridis)
#伪时间基因排序
diff_test_res = diff_test_res[order(diff_test_res$qval),]
diff_test_res = diff_test_res[1:100,]
write.csv(diff_test_res,file='diff_test_res.csv')
plot_pseudotime_heatmap(cds[rownames(diff_test_res),], #挑选的20个计算了分化差异的基因
                        num_clusters = 4,
                        cores = 1, #指定线程数
                        show_rownames = T)#对伪时间相关的基因绘制热图，查看具备相似表达模式的基因簇
ggsave(filename = 'monocle2_gene_pheatmap.pdf') 
# 保存为 TIFF 格式
tiff("pseudotime_heatmap8.tiff",            # 文件名
     width = 11,               # 宽度（英寸）
     height = 16,              # 高度（英寸）
     units = "in",             # 单位（英寸）
     res = 800)                # 分辨率（DPI）

plot_pseudotime_heatmap(cds[rownames(diff_test_res),], #挑选的20个计算了分化差异的基因
                        num_clusters = 4,
                        cores = 1, #指定线程数
                        show_rownames = T)#对伪时间相关的基因绘制热图，查看具备相似表达模式的基因簇

# 关闭图形设备
dev.off()


#改个颜色
plot_pseudotime_heatmap(cds[rownames(diff_test_res),],
                        num_clusters = 3,
                        cores = 1,
                        show_rownames = T,
                        hmcols = colorRampPalette(viridis(4))(1000))#对伪时间相关的基因绘制热图，查看具备相似表达模式的基因簇


marker_genes<- row.names(subset(fData(HSMM)),
                         gene_short_name %in% c("MCM2", "CDC20", 
                                                "IL18", "PLAU", 
                                                "FEN1", "AURKB", 
                                                "RRM2", "KIF23", 
                                                "AURKA", "CENPN", 
                                                "COL1A1", "TRIP1", 
                                                "CDK1", "ISG15", 
                                                "ORC6", "CXCL10")))
# 绘制伪时序热图，展示基因在不同时间点的表达模式
plot_pseudotime_heatmap(HSMM[sig_gene_names, ],
                        num_clusters = 5,  # 聚类成5组
                        cores = 1,         # 使用1个核心计算
                        show_rownames = TRUE)  # 显示基因名

                        
# 4.鉴定分支依赖基因--------------------------------------------------------------
### 分支比较后，分支依赖基因的鉴定（热图重现）
# 基因簇按照自身需求，设置；图形上侧显示两个分支（朝不同方向分化）
BEAM_res <- BEAM(cds[expressed_genes[1:1000]],branch_point = 1, cores = 4)#分支依赖基因鉴定，这里只选择了20个基因进行演示
BEAM_res = BEAM_res[order(diff_test_res$qval),]
BEAM_res = BEAM_res[1:20,]


#BEAM #鉴定分支依赖的基因
plot_genes_branched_heatmap(cds[rownames(BEAM_res),],
                            branch_point = 1,
                            num_clusters = 3,
                            cores = 1,
                            use_gene_short_name = T,
                            show_rownames = T
)#绘制分支热图
ggsave(filename = 'monocle2_beam_heatmap.pdf') 

### 选取BEAM的三个基因做例证(感兴趣基因可以替换rownames(BEAM_res)[]可视化)
plot_genes_branched_pseudotime(cds[rownames(BEAM_res),][7:10],
                               branch_point = 1,
                               color_by = "celltype",ncol = 1)#绘制分支pseudotime散点图
ggsave(filename = 'monocle2_beam_gene.pdf') 
plot_genes_branched_pseudotime(cds[rownames(BEAM_res)[1:5],],
                               branch_point = 1,
                               color_by = "State",ncol = 1)#绘制分支pseudotime散点图


expressed_genes <- rownames(cds)  # 确保选择的基因在cds对象中
str(cds)  # 查看cds对象结构
minSpanningTree <- cds@minSpanningTree
print(minSpanningTree)

# 查看所有分支点
cds <- learnGraph(cds)  # 确保图谱已经学习
branch_points <- get_all_branch_points(cds)  # 获取所有分支点
print(branch_points)

####Biomamba分支依赖的基因####
plot_cell_trajectory(cds)
plot_cell_trajectory(cds,color_by = 'Pseudotime')
BEAM_res <- BEAM(cds, branch_point = 5,cores = 2)#查看分支点1两侧的基因表达变化
## Warning in if (progenitor_method == "duplicate") {: the condition has length > 1
## and only the first element will be used
## Warning in if (progenitor_method == "sequential_split") {: the condition has
## length > 1 and only the first element will be used
BEAM_res <- BEAM_res[order(BEAM_res$qval),]
BEAM_res <- BEAM_res[,c("gene_short_name", "pval", "qval")]
BEAM_geme <- row.names(subset(BEAM_res,qval < 0.01))
length(BEAM_geme)
## [1] 1537
plot_genes_branched_heatmap(mycds[BEAM_geme[1:50],],
                            branch_point = 1,
                            num_clusters = 4,
                            cores = 1,
                            use_gene_short_name = T,
                            show_rownames = T)
## Warning in if (isSparseMatrix(exprs(X))) {: the condition has length > 1 and
## only the first element will be used
