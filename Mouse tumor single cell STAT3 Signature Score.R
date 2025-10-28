setwd('C:/Users/Fancy/Desktop/桌面/DYKR-202410-S201_Deliverables_2024-12-18')
rm(list = ls()) # 删除已存在的所有变量
#load("seu_obj_NC.Rda")
Seurat <- readRDS('Seurat注释后.Rds')
# 设置工作目录和加载必要的库
library(clusterProfiler)
library(Seurat)

# ---- 1) 自定义基因集（例如 IL6–JAK–STAT3 信号通路） ----
Il6_Jak_Stat3_Signaling <- list(
  Il6_Jak_Stat3_Signaling = c("Stat3", "Il6st", "Jak1", "Jak2", "Il6", "Socs3","Ccl2")
)
Il6_Jak_Stat3_Signaling <- list(
  Il6_Jak_Stat3_Signaling = c(
    "Stat3", "Il6st", "Jak1", "Jak2", "Il6", "Socs3", "Ccl2", 
    "Il6ra", "Stat1", "Stat5", "Tgfbr1", "Myc", "Ccr2", "Arg1", 
    "Mrc1", "Cd274", "Tnfa", "Il1b"
  )
)
# ---- 2) 添加模块评分 ----
# 假设 seurat_object 是你已有的 Seurat 对象
Seurat <- AddModuleScore(
  object = Seurat,
  features = Il6_Jak_Stat3_Signaling,  # 这里替换为你自己的基因集
  name = "IL6_STAT3_Score",  # 给打分列一个名字
  nbin = 10  # 分成 10 个 bins 用于评分
)
# ---- 3) 可视化 ----
score_col <- "IL6_STAT3_Score1"  # 通常列名为：name1, name2等
FeaturePlot(Seurat, features = score_col, reduction = "tsne",split.by = "group")
cancer_cells <- subset(Seurat, subset = celltype == "Cancer cell")
####普通点
FeaturePlot(
  object = cancer_cells,
  features = score_col,     
  reduction = "tsne",                
  cols = c("lightgrey", "darkred"),  # 增强对比：灰 → 深红
  pt.size = 1.2,                      # 增大点大小（更醒目）
  label = TRUE,                       
  split.by = "group"                  
) + 
  scale_color_gradient(low = "lightgrey", high = "darkred", name = "Expression") +  # 显式标尺
  theme(
    legend.position = "right",   # 保证标尺在右侧
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10)
  )

####加透明点####
FeaturePlot(
  object = cancer_cells,
  features = score_col,  # 使用评分列
  reduction = "tsne",    # 使用tSNE降维
  cols = c("lightgrey", "darkred"),  # 颜色渐变：从浅灰色到深红色
  pt.size = 2,  # 增大点的大小
  label = TRUE,  # 显示标签
  split.by = "group",  # 按组分割
  alpha = 0.6  # 调整透明度，突出高表达
) + 
  scale_color_gradient(low = "lightgrey", high = "darkred", name = "Expression") +  # 显式标尺
  theme(
    legend.position = "right",   # 标尺在右侧
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 16),  # 设置标题加粗
    axis.title = element_text(size = 12),  # 设置坐标轴标题大小
    axis.text = element_text(size = 10)   # 设置坐标轴文字大小
  )
####普通点
FeaturePlot(
  object = cancer_cells,
  features = c("Ccl2"),   # 这里可以继续根据需要调整基因
  reduction = "tsne",              # 使用tSNE降维
  cols = c("lightgrey", "darkred"), # 增强对比：灰到深红
  pt.size = 1.5,                    # 增大点大小（更显眼）
  label = TRUE,                     # 显示标签
  split.by = "group"                # 按照group分组
) + 
  scale_color_gradient(low = "lightgrey", high = "darkred", name = "Expression") +  # 明确标尺
  theme(
    legend.position = "right",         # 将标尺放置在右侧
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 16),  # 设置标题加粗和大小
    axis.title = element_text(size = 12),  # 设置坐标轴标题大小
    axis.text = element_text(size = 10)   # 设置坐标轴文字大小
  )
####加透明点####
FeaturePlot(
  object = cancer_cells,
  features = c("Ccl2"),  # 使用评分列
  reduction = "tsne",    # 使用tSNE降维
  cols = c("lightgrey", "darkred"),  # 颜色渐变：从浅灰色到深红色
  pt.size = 2,  # 增大点的大小
  label = TRUE,  # 显示标签
  split.by = "group",  # 按组分割
  alpha = 0.6  # 调整透明度，突出高表达
) + 
  scale_color_gradient(low = "lightgrey", high = "darkred", name = "Expression") +  # 显式标尺
  theme(
    legend.position = "right",   # 标尺在右侧
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 10),
    plot.title = element_text(face = "bold", size = 16),  # 设置标题加粗
    axis.title = element_text(size = 12),  # 设置坐标轴标题大小
    axis.text = element_text(size = 10)   # 设置坐标轴文字大小
  )