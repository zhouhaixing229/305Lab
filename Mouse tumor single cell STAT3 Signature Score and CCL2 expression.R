####细胞比例图####
####细胞堆叠图####
#加载相关R包
library(Seurat)
library(ggplot2)
setwd('C:/Users/Fancy/Desktop/桌面/DYKR-202410-S201_Deliverables_2024-12-18')
rm(Seurat)
seurat_object <- readRDS('Seurat注释后.Rds')
dim(seurat_object)
#提取细胞在细胞亚群和样本的分布数据
seurat_object[["celltype"]]<-Idents(seurat_object)
stat<-table(seurat_object$group,seurat_object$celltype)
stat<-as.data.frame(stat)
colnames(stat)<-c('type','celltype','Freq')
# 修改Sample列的因子顺序
seurat_object$type <- factor(seurat_object$type, levels = c("MAGI3 low", "MAGI3 high"))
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
  geom_bar(stat = 'identity',position = 'fill',width = 0.5)+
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
####细胞比例图髓系继续分组####
library(Seurat)
library(ggplot2)
rm(Seurat)
Myeloid <- readRDS('Myeloid_Cancer cell.rds')
dim(seurat_object)
#提取细胞在细胞亚群和样本的分布数据
Myeloid[["celltype"]]<-Idents(Myeloid)
stat<-table(Myeloid$group,Myeloid$celltype)
stat<-as.data.frame(stat)
colnames(stat)<-c('type','celltype','Freq')
# 修改Sample列的因子顺序
Myeloid$type <- factor(seurat_object$type, levels = c("MAGI3 low", "MAGI3 high"))
#绘制基础的数量堆叠图形
p1<-ggplot(data = stat,aes(x = type,y = Freq, fill = celltype))+
  geom_bar(stat = 'identity',position = 'fill')
#position='stack'是数量堆叠图,positon='fill'是比例堆叠图
p1

#更改配色、坐标轴名称、柱子的大小
color<-c("#00468B","#925E9F","#759EDD","#0099B4","#42B540","#76D1B1","#B8D24D",
         "#EDE447","#FAB158","#FF7777","#FD0000","#AD002A","#AE8691","#CE9573",
         "#756455")
p2<-ggplot(data = stat,aes(x = type,y = Freq, fill = celltype))+
  geom_bar(stat = 'identity',position = 'fill',width = 0.5)+
  labs(x = "Sample",y = "Cell Number")+
  scale_fill_manual(values = color)+
  guides(fill = guide_legend(ncol = 1,bycol = T,override.aes = list(size = 5)))
p2
####甜甜圈图####
# 并没有直接画甜甜圈图的R包，所以在饼图源代码的基础上改改
doughnut <- function (x, labels = names(x), edges = 200, outer.radius = 0.8,
                      inner.radius=0.6, clockwise = FALSE,
                      init.angle = if (clockwise) 90 else 0, density = NULL,
                      angle = 45, col = NULL, border = FALSE, lty = NULL,
                      main = NULL, ...)
{
  if (!is.numeric(x) || any(is.na(x) | x < 0))
    stop("'x' values must be positive.")
  if (is.null(labels))
    labels <- as.character(seq_along(x))
  else labels <- as.graphicsAnnot(labels)
  x <- c(0, cumsum(x)/sum(x))
  dx <- diff(x)
  nx <- length(dx)
  plot.new()
  pin <- par("pin")
  xlim <- ylim <- c(-1, 1)
  if (pin[1L] > pin[2L])
    xlim <- (pin[1L]/pin[2L]) * xlim
  else ylim <- (pin[2L]/pin[1L]) * ylim
  plot.window(xlim, ylim, "", asp = 1)
  if (is.null(col))
    col <- if (is.null(density))
      palette()
  else par("fg")
  col <- rep(col, length.out = nx)
  border <- rep(border, length.out = nx)
  lty <- rep(lty, length.out = nx)
  angle <- rep(angle, length.out = nx)
  density <- rep(density, length.out = nx)
  twopi <- if (clockwise)
    -2 * pi
  else 2 * pi
  t2xy <- function(t, radius) {
    t2p <- twopi * t + init.angle * pi/180
    list(x = radius * cos(t2p),
         y = radius * sin(t2p))
  }
  for (i in 1L:nx) {
    n <- max(2, floor(edges * dx[i]))
    P <- t2xy(seq.int(x[i], x[i + 1], length.out = n),
              outer.radius)
    polygon(c(P$x, 0), c(P$y, 0), density = density[i],
            angle = angle[i], border = border[i],
            col = col[i], lty = lty[i])
    Pout <- t2xy(mean(x[i + 0:1]), outer.radius)
    lab <- as.character(labels[i])
    if (!is.na(lab) && nzchar(lab)) {
      lines(c(1, 1.05) * Pout$x, c(1, 1.05) * Pout$y)
      text(1.1 * Pout$x, 1.1 * Pout$y, labels[i],
           xpd = TRUE, adj = ifelse(Pout$x < 0, 1, 0),
           ...)
    }      
    Pin <- t2xy(seq.int(0, 1, length.out = n*nx),
                inner.radius)
    polygon(Pin$x, Pin$y, density = density[i],
            angle = angle[i], border = border[i],
            col = "white", lty = lty[i])
  }
  
  title(main = main, ...)
  invisible(NULL)
}

# 绘图
# 总数据，并计算 celltype 的频数
df <- table(Myeloid$celltype) %>% as.data.frame()
labs <- paste0(df$Var1," (", round(df$Freq/sum(df$Freq)*100,2), "%)")
p.circle <- doughnut(
  df$Freq,
  labels=labs, 
  init.angle=90,     # 设置初始角度
  col = color, # 设置颜色 
  border="white",    # 边框颜色 
  inner.radius= 0.4, # 内环大小
  cex = 0.7)           # 字体大小
# 筛选 group == "WT" 的数据，并计算 celltype 的频数
df <- Myeloid@meta.data %>%
  filter(group == "MC38_NC_WTmice") %>%  # 筛选 WT 组
  group_by(celltype) %>%     # 按 celltype 分组
  summarise(Freq = n()) %>%  # 计算每种 celltype 的频数
  as.data.frame()
# 计算百分比并添加标签
df$Percentage <- round(df$Freq / sum(df$Freq) * 100, 2)  # 计算百分比
labs <- paste0(df$celltype, " (", df$Percentage, "%)")   # 标签：细胞类型 (百分比)
p.circle <- doughnut(
  df$Freq,
  labels=labs, 
  init.angle=90,     # 设置初始角度
  col = color, # 设置颜色 
  border="white",    # 边框颜色 
  inner.radius= 0.4, # 内环大小
  cex = 0.8)           # 字体大小

library(ggplot2)
library(dplyr)
# 加载必要的库
library(ggplot2)
library(dplyr)

# 假设 Myeloid@meta.data 包含 celltype 和 group 两列
# 筛选 WT 和 MAGI3 两组的数据
df <- Myeloid@meta.data %>%
  group_by(group, celltype) %>%
  summarise(Freq = n()) %>%
  ungroup()

# 计算百分比
df <- df %>%
  group_by(group) %>%
  mutate(Percentage = Freq / sum(Freq) * 100) %>%
  ungroup()

# 添加标签
df <- df %>%
  mutate(Label = paste0(celltype, " (", round(Percentage, 2), "%)"))

# 定义颜色
color <- RColorBrewer::brewer.pal(n = length(unique(df$celltype)), "Set3")

# 绘制 WT 组
df_wt <- df %>% filter(group == "MC38_MAGI3_WTmice")
p.circle_wt <- ggplot(df_wt, aes(x = 2, y = Freq, fill = celltype)) +
  geom_bar(stat = "identity", color = "white", width = 1) +
  coord_polar(theta = "y", start = 0) +
  scale_fill_manual(values = color) +
  xlim(0.5, 2.5) +
  theme_void() +
  labs(title = "WT Group", fill = "Cell Type") +
  theme(text = element_text(size = 14))
print(p.circle_wt)
# 绘制 MAGI3 组
df_magi3 <- df %>% filter(group == "MAGI3")
p.circle_magi3 <- ggplot(df_magi3, aes(x = 2, y = Freq, fill = celltype)) +
  geom_bar(stat = "identity", color = "white", width = 1) +
  coord_polar(theta = "y", start = 0) +
  scale_fill_manual(values = color) +
  xlim(0.5, 2.5) +
  theme_void() +
  labs(title = "MAGI3 Group", fill = "Cell Type") +
  theme(text = element_text(size = 14))

# 打印图形
print(p.circle_wt)
print(p.circle_magi3)
## Warning in rep(lty, length.out = nx): 'x' is NULL so the result will be NULL
## Warning in rep(density, length.out = nx): 'x' is NULL so the result will be NULL
#加载 GMT 文件中的基因集
setwd('/home/ccmu305/YYM/1227')
library(clusterProfiler)
# 读取 GMT 文件，包含基因集和基因信息
IL6_JAK_STAT3 <- read.gmt("/home/ccmu305/YYM/genelist/AZARE_STAT3_TARGETS.v2024.1.Hs.gmt")  #替换为实际路径
# 将 Hallmarker 数据框中的基因按基因集拆分
GeneSets <- split(IL6_JAK_STAT3$gene, IL6_JAK_STAT3$term)
# 将 GeneSets 列表的名称设置为每个基因集的名称
names(GeneSets) <- unique(IL6_JAK_STAT3$term)
# AddModuleScore 评分
# 计算每个基因集中基因在每个细胞中的平均表达值
Seurat <- AddModuleScore(
  object = Seurat, 
  features = GeneSets, 
  name = names(GeneSets),
  nbin = 10
)

# 可视化
FeaturePlot(
  Seurat, 
  features = "AZARE_STAT3_TARGETS1",
  reduction = "tsne"  # 或者 "tsne"，根据您的分析
  ,split.by = "group"
)
FeaturePlot(
  Seurat,
  features = "AZARE_STAT3_TARGETS1",
  reduction = "tsne",
  split.by = "group",
  cols = c("lightgrey", "blue", "red"),  # 三色渐变
  pt.size = 1,                          # 增大点的大小
  min.cutoff = "q5",                    # 限制最小表达值（第5百分位）
  max.cutoff = "q95"                    # 限制最大表达值（第95百分位）
)

VlnPlot(Seurat,features = "AZARE_STAT3_TARGETS1",
        pt.size = 0.1, adjust = 1,group.by = "group") 
FeaturePlot(
  object = Seurat,
  features = "Ccl2",
  reduction = "tsne",
  split.by = "group",                     # 根据分组绘图
  cols = c("lightgrey", "blue", "red"),   # 设置三色渐变
  pt.size = 1,                            # 增大点的大小
  min.cutoff = "q10",                     # 限制最小表达值（第10百分位）
  max.cutoff = "q90"                      # 限制最大表达值（第90百分位）
) +
  theme(
    legend.position = "right",            # 确保颜色条显示在右侧
    legend.title = element_text(size = 14), # 设置颜色条标题大小
    legend.text = element_text(size = 12)   # 设置颜色条标签大小
  )

library(ggplot2)
VlnPlot(
  object = Seurat,
  features = "Ccl2",
  group.by = "group",    # 按分组显示
  pt.size = 0.1,         # 调整点大小
  adjust = 1             # 调整密度平滑程度
) +
  geom_boxplot(width = 0.1, alpha = 0.5, outlier.shape = NA) +   # 添加箱线图层
  stat_summary(fun = mean, geom = "point", color = "blue", size = 2) +  # 显示每组的均值
  theme_minimal() +                                             # 简洁主题
  theme(
    text = element_text(size = 15),                # 设置全局字体大小
    axis.title.x = element_text(size = 14),        # X轴标题大小
    axis.title.y = element_text(size = 14),        # Y轴标题大小
    axis.text.x = element_text(angle = 45, hjust = 1), # X轴标签旋转角度
    legend.position = "right"                      # 图例位置
  ) +
  labs(
    title = "Ccl2 Expression Across Groups",       # 图形标题
    x = "Group",                                   # X轴标题
    y = "Expression Level"                         # Y轴标题
  )
library(Seurat)
library(ggpubr)
library(ggplot2)
# 绘制小提琴图并添加统计学检验
VlnPlot(
  object = Seurat,
  features = "Ccl2",
  group.by = "group",         # 按组分组
  pt.size = 0.1,              # 点大小
  adjust = 1                  # 密度平滑
) +
  geom_boxplot(width = 0.1, alpha = 0.5, outlier.shape = NA) +   # 添加箱线图
  stat_summary(fun = mean, geom = "point", color = "red", size = 2) +  # 显示均值
  theme_minimal() +                                              # 简洁主题
  theme(
    text = element_text(size = 15),                 # 字体大小
    axis.text.x = element_text(angle = 45, hjust = 1)  # 旋转X轴标签
  ) +
  stat_compare_means(                                 # 添加统计学检验
    comparisons = list(                               # 定义比较组
      c("MC38_MAGI3_WTmice", "MC38_NC_WTmice"),                          # 示例：两组比较
      c("MC38_NC_WTmice", "MC38_NC_MAGI3KOmice")
    ),
    method = "wilcox.test",                           # 使用 Wilcoxon 检验
    label = "p.signif"                                # 显示显著性符号（*，**，***）
  ) +
  labs(
    title = "Ccl2 Expression with Statistical Comparison",  # 图形标题
    x = "Group",                                            # X轴标题
    y = "Expression Level"                                  # Y轴标题
  )

VlnPlot(
  object = Seurat,
  features = "Ccl2",
  group.by = "group",         # 按组分组
  pt.size = 0.1,              # 点大小
  adjust = 1                  # 密度平滑
) +
  geom_boxplot(width = 0.1, alpha = 0.5, outlier.shape = NA) +   # 添加箱线图
  stat_summary(fun = mean, geom = "point", color = "red", size = 2) +  # 显示均值
  theme_minimal() +                                              # 简洁主题
  theme(
    text = element_text(size = 15),                 # 字体大小
    axis.text.x = element_text(angle = 45, hjust = 1)  # 旋转X轴标签
  ) +
  stat_compare_means(                                 # 添加统计学检验
    comparisons = list(                               # 定义比较组
      c("MC38_MAGI3_WTmice", "MC38_NC_WTmice"),       # 两组比较
      c("MC38_NC_WTmice", "MC38_NC_MAGI3KOmice")
    ),
    method = "t.test",                                # 使用 t 检验
    label = "p.format"                                # 显示具体的 p 值
  ) +
  labs(
    title = "Ccl2 Expression with Statistical Comparison",  # 图形标题
    x = "Group",                                            # X轴标题
    y = "Expression Level"                                  # Y轴标题
  )
VlnPlot(
  object = Seurat,
  features = "Ccl2",
  group.by = "group",         # 按组分组
  pt.size = 0.1,              # 点大小
  adjust = 1                  # 密度平滑
) +
  geom_boxplot(width = 0.1, alpha = 0.5, outlier.shape = NA) +   # 添加箱线图
  stat_summary(fun = mean, geom = "point", color = "red", size = 2) +  # 显示均值
  theme_minimal() +                                              # 简洁主题
  theme(
    text = element_text(size = 15),                 # 字体大小
    axis.text.x = element_text(angle = 45, hjust = 1)  # 旋转X轴标签
  ) +
  stat_compare_means(method = "anova", label = "p.format") +     # 使用 ANOVA 检验
  labs(
    title = "Ccl2 Expression with Statistical Comparison",  # 图形标题
    x = "Group",                                            # X轴标题
    y = "Expression Level"                                  # Y轴标题
  )


# 1. 提取 Cancer cell 类型的细胞
cancer_cells <- subset(Seurat, subset = celltype == "Cancer cell")

# 2. 提取目标基因表达数据和分组信息
expression_data <- FetchData(cancer_cells, vars = c("AZARE_STAT3_TARGETS1", "group"))

# 检查提取的数据结构
head(expression_data)

# 3. 绘制箱式图比较两组间的表达水平
# 提供三个组对应的颜色
# 绘制小提琴图并调整散点样式
# 绘制小提琴图并用横线替代中位数标记
p <- ggplot(expression_data, aes(x = group, y = AZARE_STAT3_TARGETS1, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.8) +  # 小提琴图
  geom_jitter(aes(color = group), size = 0.5, alpha = 0.4, width = 0.2) +  # 散点图
  scale_fill_manual(values = c("blue", "red", "green")) +  # 自定义填充颜色
  scale_color_manual(values = c("blue", "red", "green")) +  # 自定义散点颜色
  labs(title = "AZARE_STAT3_TARGETS1 Expression in Cancer Cells",
       x = "Group",
       y = "Expression Level") +
  theme_minimal(base_size = 15) +
  theme(legend.position = "none") +  # 去除图例
  stat_summary(fun = "median", geom = "crossbar", width = 0.5, color = "black")  # 添加横线标记中位数

# 显示结果
print(p)
####cellchat分析流程####
