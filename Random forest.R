setwd("E:/Rstudio")  # 设置工作目录

# 加载 ggthemes 包
library(ggthemes)
# 然后重新运行您的绘图代码即可使用 theme_few()

# 引用包
library(randomForest) 
library(limma)
library(ggpubr)
set.seed(123)
#install.packages("randomForest")


## 从指定路径读取基因表达矩阵文件，并将第一列设为行名
data <- read.csv("GSE9348表达矩阵.csv", row.names = 1)

# 读取你的目标基因
genelist <- read.csv("GSE9348分类信息.csv", row.names = 1)

# 将分类信息中的 'type' 列转换为字符型变量，作为样本的分组标签
group <- as.character(genelist$type)

# 随机森林树
# 使用随机森林算法构建模型，响应变量为 `group`，自变量为 `data`
# ntree=500指定构建500棵树
rf = randomForest(as.factor(group)~., data=data, ntree=500)
# 输出为PDF文件，指定文件名和图形的宽高
pdf(file="GSE9348随机森林图.pdf", width=6, height=6)
# 绘制随机森林模型
plot(rf, main="Random forest", lwd=2)
# 关闭图形设备
dev.off()

# 在随机森林模型中，找到分类误差率最小的树目
# which.min 返回误差最小的那一行，指示最小的树数目
optionTrees = which.min(rf$err.rate[,1])

# 输出误差最小的树数目，用于继续优化模型
optionTrees

# 重新构建随机森林模型，使用刚才确定的最优树数目 'optionTrees'
rf2 = randomForest(as.factor(group)~., data=data, ntree=optionTrees)

# 绘制随机森林图
plot(rf2, main="Random forest", lwd=2)

# 计算并输出基因的重要性
importance = importance(x=rf2)

# 将计算出的基因重要性转换为数据框格式，方便后续操作
importance = as.data.frame(importance)

# 将重要性指标转换为数据框的大小，以便继续操作
importance$size = rownames(importance)
# 将行名（基因名）作为新列添加到数据框中
importance = importance[,c(2,1)]

# 给数据框添加列名
names(importance) = c("Gene", "importance")

# 展示前20个基因的重要性
# 按照重要性从高到低对基因进行排序
af = importance[order(importance$importance, decreasing = T),]

# 显示排序后的前15个基因
af = af[1:15,]
## 绘制柱状图
p1 = ggplot(af, aes(x=reorder(Gene, importance), y=importance, fill=importance)) +
  geom_bar(stat="identity", width=0.7) +
  coord_flip() +
  scale_fill_gradient(low=ggsci::pal_npg()(2)[1], high=ggsci::pal_npg()(2)[2]) +
  labs(x="Gene", y="Importance", title="Top 15 Genes by Importance") +
  theme_bw() +
  theme(axis.text.x=element_text(angle=0, hjust=1),
        axis.text.y=element_text(size=12),
        plot.title=element_text(hjust=0.5),
        panel.grid.major=element_blank(),
        panel.grid.minor=element_blank())

# 保存图片
pdf(file="GSE9348重要性基因1.pdf", width=6, height=6)
print(p1)
dev.off()

p2 = ggdotchart(af, x = "Gene", y = "importance",
                color = "importance", 
                sorting = "descending", 
                add = "segments", 
                add.params = list(color = "lightgray", size = 2),
                dot.size = 6,
                font.label = list(color = "white", size = 9, vjust = 0.5),
                ggtheme = theme_bw(), 
                rotate = TRUE)

p3 = p2 + geom_hline(intercept = 0, linetype = 2, color = "lightgray") + 
  gradient_color(palette = c(ggsci::pal_npg()(2)[2], ggsci::pal_npg()(2)[1]))
# 保存图片
p3
pdf(file="GSE19804重要性基因2.pdf", width=6, height=6)
print(p3)
dev.off()

# 假设 importance 已经是数据框，并且含有 importance 这一列
rfGenes <- importance[order(importance$importance, decreasing = TRUE), ]

# 保存排序后的基因信息为CSV文件
write.csv(rfGenes, "GSE9348基因特征.csv")

# 读取 CSV 文件，确保文件路径正确
rfGenes <- read.csv("GSE9348基因特征.csv", header = TRUE, stringsAsFactors = FALSE)

####接下来就是绘制柱状图####
# 绘制柱状图
p1 <- ggplot(importance, aes(x = reorder(Gene, importance), y = importance)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  theme_few() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    plot.caption = element_text(size = 12),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 15)
  ) +
  labs(title = "Important", x = "ID", y = "Importance") +
  coord_flip()  # 横向柱状图更易读

p1

# 设置渐变颜色范围
color_range <- c("#D8BFD8", "#8B008B")

# 绘制柱状图（带渐变颜色填充）
p2 <- ggplot(importance, aes(x = reorder(Gene, importance), y = importance, fill = importance)) +
  geom_bar(stat = "identity") +
  scale_fill_gradient(low = color_range[1], high = color_range[2]) +  # 使用渐变填充
  theme_few() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    plot.caption = element_text(size = 12),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 15)
  ) +
  labs(title = "Top 15 Important", x = "Gene", y = "Importance") +
  coord_flip()  # 横向柱状图更易读

# 显示图形
p2

# 在图上加上数字
p3 <- ggplot(importance, aes(x = reorder(Gene, importance), y = importance, fill = importance, label = importance)) +
  geom_bar(stat = "identity") +
  geom_text(size = 3, position = position_stack(vjust = 0.5), color = "white") +  # 添加标签
  scale_fill_gradient(low = color_range[1], high = color_range[2]) +  # 使用渐变填充
  theme_few() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16),
    plot.caption = element_text(size = 12),
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 15)
  ) +
  labs(title = "Important", x = "ID", y = "Importance") +
  coord_flip()

p3


