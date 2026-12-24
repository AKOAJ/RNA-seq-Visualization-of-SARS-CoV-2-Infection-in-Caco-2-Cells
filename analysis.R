# Load the required packages 
library(DESeq2)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(RColorBrewer)

# Read and prepare count data 
rawCounts=read.table("sarsCov2_rawCounts_smybols.txt", header = T)

colNamesList <- strsplit(colnames(rawCounts),"X") # Splits the string
colnames(rawCounts) <- sapply(colNamesList, "[[", 2) # keeps only the second part and use it as column names
rawCounts[] <- lapply(rawCounts, as.numeric) # Convert entries to numerics

# Read and prepare sample metadata 
sampleTable <- read.table("sarsCov2_sampleTable_smybols.txt")
sampleTable <- mutate(sampleTable, timepoint = factor(sampleTable$timepoint,c("0h","3h","6h","12h","24h"))) #Experimental conditions
ddsMat <- DESeqDataSetFromMatrix(countData = rawCounts, colData = sampleTable, design = ~timepoint) # Create DESeqDataSet object and transform counts

# perform PCA
rld <- rlog(ddsMat, blind = F) # blind = FALSE retains the experimental design during transformation.
data <- plotPCA(rld, intgroup=c("virus", "timepoint"), returnData=T)
percentVar <- round(100*attr(data,"percentVar"))
png(filename = "PCA plot of Virus vs Timepoint.png", res = 300)
ggplot(data, aes(PC1, PC2, color=timepoint, shape=virus))+geom_point(size=3)+
  xlab(paste0("PC1: ",percentVar[1],"% variance")) + ylab(paste0("PC2: ", percentVar[2],"%
variance"))
dev.off()

# perform DESeq2 for normalization and identification of differentially expressed gene
dds <- ddsMat
ddsDEG <- DESeq(dds)
select <- order(rowMeans(counts(ddsDEG,normalized=TRUE)), decreasing=TRUE)[1:50] # Select 50 highly differential genes over all samples
df <- as.data.frame(colData(ddsDEG)[,c("virus","timepoint")])
annColors = list(timepoint = c('0h'="#B3E5FC",'3h'="#66C2A5", '6h'="#FC8D62", '12h'="#8DA0CB",
                               '24h'="#E78AC3"),
                 virus = c(mock= "#ded4d4", infected="#b9b0b0")) # Explicit colours make annotations consistent across plots.
png(filename = "Top 50 highest Variant genes (heatmap).png") # Create and save Heatmap plot
pheatmap(assay(rld)[select,], cluster_rows=T,
         show_rownames=FALSE, cluster_cols=T, annotation_col=df,
         annotation_colors = annColors)
dev.off()

res <- read.table("sarsCov2_DEG_smybols.txt", header = T)
res <- filter(res, log2FoldChange < (-1) | log2FoldChange > 1)
#We want to add a column telling us whether a gene is up or down regulated.
res$direction <- NA
res$direction[res$log2FoldChange < 0] <- "down"
res$direction[res$log2FoldChange > 0] <- "up"

# Specify order with factor function
res <- mutate(res, condition = factor(condition, levels = c("timepoint_3h_vs_0h", "timepoint_6h_vs_0h", "timepoint_12h_vs_0h", "timepoint_24h_vs_0h")))

# Total number of differentially expressed genes per timepoint
res$TotalNumDEGs <- NA
for (i in 1:length(unique(res$condition))) {
  res$TotalNumDEGs[res$condition == unique(res$condition)[i]] <- length(res$Gene[res$condition == unique(res$condition)[i]])
}


# How many gene of a certain timepoint are up and down regulated
res$NumDEGs <- NA
for (i in 1:length(unique(res$condition))) {
  res$NumDEGs[res$condition == unique(res$condition)[i] & res$direction == "up"] <-
    length(res$Gene[res$condition == unique(res$condition)[i] & res$direction == "up"])
  res$NumDEGs[res$condition == unique(res$condition)[i] & res$direction == "down"] <-
    length(res$Gene[res$condition == unique(res$condition)[i] & res$direction == "down"])
}

# Create Barplot
bar= (res$log2FoldChange)
png(filename = "Barplot.png")
ggplot(res, aes(x=condition, fill=condition)) +
  geom_bar( ) + scale_fill_brewer(palette = "Set2") + theme(legend.position="none")
dev.off()

# Plot up and downregulated genes separately
png(filename = "Barplot_direction.png")
ggplot(res, aes(fill=direction, y=NumDEGs, x=condition)) +
  geom_bar(position='dodge', stat='identity') +
  theme_minimal() +
  labs(x='Condition', y='#DEGs') +
  scale_fill_manual('Direction', values=c('red', 'pink'))
dev.off()

# Create Piechart for samples after 24hours post infection
res024 <- unique(select(filter(res, condition == "timepoint_24h_vs_0h"),condition, direction, NumDEGs))
png(filename = "Piechart(24h vs 0h.png")
ggplot(res024, aes(x="", y=NumDEGs, fill=direction)) +
  geom_bar(stat="identity", width=1, color="white") +
  coord_polar("y", start=0) +
  theme_void() +
  # remove background, grid, numeric labels
  scale_fill_brewer(palette = "Dark2")
dev.off()

# Create Piechart for samples after 12hours post infection
res012 <- unique(select(filter(res, condition == "timepoint_12h_vs_0h"),condition, direction, NumDEGs))
png(filename = "Piechart(12h vs 0h.png")
ggplot(res012, aes(x="", y=NumDEGs, fill=direction)) +
  geom_bar(stat="identity", width=1, color="magenta") +
  coord_polar("y", start=0) +
  theme_void() + # remove background, grid, numeric labels
  scale_fill_brewer(palette = "Dark1")
dev.off()
