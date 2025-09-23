setwd("/Users/swopnilpradhan/Downloads/spol_55vc200_data")

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

#BiocManager::install("cqn") #optional for cqn normalisation
BiocManager::install("DESeq2", force = T)
BiocManager::install("tximport", force = T)
BiocManager::install("biomaRt")
BiocManager::install("apeglm")

library(DESeq2)
#Read in the files with the sample information
samples = read.table('samples_go_Spol_v00_v55.txt', header = TRUE, stringsAsFactors = FALSE)
head(samples)


#Read in the gene/transcript IDs 
tx2gene = read.table('schPol2_trans_to_gene.txt', sep = '\t')

library(tximport)
#Column 2 of samples, samples[,2], contains the paths to the quant.sf files
files <- setNames(as.character(samples$Salmon_quant_output),
                  samples$Sample)

counts.imported <- tximport(files, type = "salmon", tx2gene = tx2gene)
colnames(counts.imported$counts)

rownames(samples) <- samples$Sample

all(rownames(samples) == colnames(counts.imported$counts))
# should return TRUE

#Import to DEseq2
counts.DEseq <- DESeqDataSetFromTximport(counts.imported,
                                         colData = samples,
                                         design = ~ Strain)
dds <- DESeq(counts.DEseq)
resultsNames(dds) #lists the coefficients

plotDispEsts(dds)

library(apeglm)

#List the names of the coefficients and choose your comparison
resultsNames(dds)

#Substitute the '????' with a comparison, selected from the resultsNames(dds) shown above
LFC <- lfcShrink(dds, coef = "Strain_Spol_v55_vs_Spol_v00", type = "apeglm")
head(LFC)

colnames(colData(dds))

#PCA (Principal component analysis)
vst.r <- vst(dds, blind = TRUE)
vst_mat <- assay(vst.r)
pca <- prcomp(t(vst_mat))


#Plotting the PCA
library(ggplot2)

z = plotPCA(vst.r, "Strain")
nudge <- position_nudge(y = 2,x=6)
z + geom_text(aes(label = name), position = nudge) +theme ()

#plotPCA from DEseq2 plots uses the top 500 genes:
data = plotPCA(rld, intgroup = c("Strain"), returnData = TRUE)
p <- ggplot(data, aes(x = PC1, y = PC2, color = Strain ))
p <- p + geom_point() + theme ()
print(p)

#Alternatively, PCA can be carried out using all genes:
df_out <- as.data.frame(pca$x)
df_out$group <- samples[,3]

#Include the next two lines to add the PC % to the axis labels
#percentage <- round(pca$sdev / sum(pca$sdev) * 100, 2)
#percentage <- paste( colnames(df_out), paste0(" (", as.character(percentage), "%", ")"), sep="") 

p <- ggplot(df_out, aes(x = PC1, y = PC2, color = group))
p <- p + geom_point() + theme () #+ xlab(percentaggroupp <- p + geom_point() + theme () #+ xlab(percentage[1]) + ylab(percentage[2])

print(p)

plotMA(LFC, main = 'MA_plot_sPol55_vs_sPol00', cex = 0.5)

#The distribution of p-values
hist(LFC$pvalue, breaks = 50, col = 'grey', main = 'p-value_distribution', xlab = 'p-value')

#The false-discovery rate distribution
hist(LFC$padj, breaks = 50, col = 'grey', main = 'FDR_distribution', xlab = 'Adjusted p-value')

#Volcano Plots
#Allow for more space around the borders of the plot
par(mar = c(5, 4, 4, 4))

#Set your log-fold-change and p-value thresholds
lfc = 2
pval = 0.05

tab = data.frame(logFC = LFC$log2FoldChange, negLogPval = -log10(LFC$padj))#make a data frame with the log2 fold-changes and adjusted p-values

plot(tab, pch = 16, cex = 0.4, xlab = expression(log[2]~fold~change),
     ylab = expression(-log[10]~pvalue), main = 'Volcano_plot_sPol00_vs_sPol55') #replace main = with your title

#Genes with a fold-change greater than 2 and p-value<0.05:
signGenes = (abs(tab$logFC) > lfc & tab$negLogPval > -log10(pval))

#Colour these red
points(tab[signGenes, ], pch = 16, cex = 0.5, col = "red")

#Show the cut-off lines
abline(h = -log10(pval), col = "green3", lty = 2)
abline(v = c(-lfc, lfc), col = "blue", lty = 2)

mtext(paste("FDR =", pval), side = 4, at = -log10(pval), cex = 0.6, line = 0.5, las = 1)
mtext(c(paste("-", lfc, "fold"), paste("+", lfc, "fold")), side = 3, at = c(-lfc, lfc),
      cex = 0.6, line = 0.5)

#increased expression
attach(as.data.frame(LFC))

#The total number of DEGs with an adjusted p-value<0.05
summary(LFC, alpha=0.05)

#The total number of DEGs with an adjusted p-value<0.05 AND absolute fold-change > 2
sum(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) >2)

#Decreased expression:
sum(!is.na(padj) & padj < 0.05 & log2FoldChange <0) #any fold-change
sum(!is.na(padj) & padj < 0.05 & log2FoldChange <(-2)) #fold-change greater than 2

#Increased expression:
sum(!is.na(padj) & padj < 0.05 & log2FoldChange >0) #any fold-change
sum(!is.na(padj) & padj < 0.05 & log2FoldChange >2) #fold-change greater than 2


#At this stage it may be useful to create a copy of the results with the gene version removed from the gene name, to make it easier for you to search for the gene name etc. 
#The rownames currently appear as 'ENSG00000175197.12, ENSG00000128272.15' etc.
#To change them to 'ENSG00000175197, ENSG00000128272'
LFC.gene = as.data.frame(LFC)

#Some gene names are repeated if they are in the PAR region of the Y chromosome. Since dataframes cannot have duplicate row names, we will leave these gene names as they are and rename the rest.
whichgenes = which(!grepl('PAR', rownames(LFC.gene)))
rownames(LFC.gene)[whichgenes] = unlist(lapply(strsplit(rownames(LFC.gene)[whichgenes], '\\.'), '[[',1))

#subset the significant genes
LFC.sig = LFC.gene[padj < 0.05 & !is.na(padj),]#subset the significant genes

#We can add a column with the HGNC gene names
library(biomaRt)
ensembl = useMart("ensembl",dataset="hsapiens_gene_ensembl")

converted <- getBM(attributes=c('hgnc_symbol','ensembl_gene_id'), filters = 'ensembl_gene_id',
                   values = rownames(LFC.sig), mart = ensembl)

#Add gene names to the LFC.sig data-frame
LFC.sig$hgnc = converted[converted[,2] == rownames(LFC.sig),1]

#View the top 10 genes with the most significant (adjusted) p-values
head(LFC.sig, n = 10)

#The largest fold-changes with a significant p-value
top_10_genes <- LFC.sig[order(abs(LFC.sig$log2FoldChange), decreasing = TRUE),][1:10,] #add the [1:10,] to see the top 10 rows
top_10_genes

library(tibble)
library(dplyr)

top_10_genes <- top_10_genes %>%
  rownames_to_column(var = "gene_name")

head((top_10_genes$gene_name), 10)
#Select your chosen gene 
tmp = plotCounts(dds, gene = grep('SpolnG0021214', names(dds), value = TRUE), intgroup = "Strain", pch = 18, main = 'Gene_expression_for_SpolnG0021214', returnData = TRUE)

theme <- theme(panel.background = element_blank(), panel.border = element_rect(fill = NA),
               plot.title = element_text(hjust = 0.5))

p <- ggplot(tmp, aes(x = Strain, y = count)) + geom_boxplot() + 
  geom_dotplot(binaxis = 'y', stackdir = 'center', dotsize = 0.6) + ggtitle('Gene_expression_for_SpolnG0021214') + theme

print(p)

BiocManager::install("goseq")
library(goseq)

#Extract the differential expression data, with false discovery rate correction
groups12.table <- as.data.frame(topTags(ql.groups12, n = Inf))

#Remove the version numbers from the ENSEMBL gene IDs
rownames(groups12.table) <- unlist(lapply(strsplit(rownames(groups12.table), '\\.'), `[[`, 1))
