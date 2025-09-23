# Differential_expression_analysis

This is a differential expression analysis for two species of _Schmitdea polychroa_ Sp00 (Dark pigmented) and SP55 (White pigmented).

_**All the following code should be run in R.**_

The differential expression analysis contains the following steps:
  1. Import count data
  2. Import data to DESeq2
  3. Differential gene expression
  4. QC plots, MA plot, PCA and Volcano Plots

Install the required packages:
```
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

#BiocManager::install("cqn") #optional for cqn normalisation
BiocManager::install("DESeq2", force = T)
BiocManager::install("tximport", force = T)
BiocManager::install("biomaRt")
BiocManager::install("apeglm")
```
>  Importing the count data

**1. Creating matrix comprising of the sample IDs.** The matrix should contain at least three columns: the first with sample ID's, the second with path to the salmon quant.sf files, and the third with group info (e.g. treatment, sample, genotype, strain etc). It can be in a tab-delimited txt file.

```
#Read in the files with the sample information
samples = read.table('samples_go_Spol_v00_v55.txt', header = TRUE, stringsAsFactors = FALSE)
head(samples)
```
**2. Read in the transcript to gene ID file**
```
tx2gene = read.table('schPol2_trans_to_gene.txt', sep = '\t')
```
**3. Read in the count data using tximport.** It combines the transcript-level counts to gene-level
```
library(tximport)
#Column 2 of samples, samples[,2], contains the paths to the quant.sf files
files <- setNames(as.character(samples$Salmon_quant_output),
                  samples$Sample)

counts.imported <- tximport(files, type = "salmon", tx2gene = tx2gene)
colnames(counts.imported$counts)

rownames(samples) <- samples$Sample

all(rownames(samples) == colnames(counts.imported$counts))
# should return TRUE

```
Now, we can perform Differential expression using DESeq2. It basically uses the counts informations and a data-frame called colData should be generated. The design is key part of the analysis as it tells the software how to model the experiment and which sources of variations to test for. It specifies the **experimental design** that explains the samples' differences. 
>  Import data to DEseq2
```
#Import to DEseq2
counts.DEseq <- DESeqDataSetFromTximport(counts.imported,
                                         colData = samples,
                                         design = ~ Strain)
dds <- DESeq(counts.DEseq)
resultsNames(dds) #lists the coefficients
plotDispEsts(dds)
```
>  Differential gene expression

```
#List the names of the coefficients and choose your comparison
resultsNames(dds)

#Substitute the 'coef' with a comparison, selected from the resultsNames(dds)
LFC <- lfcShrink(dds, coef = "Strain_Spol_v55_vs_Spol_v00", type = "apeglm")
head(LFC)

colnames(colData(dds))
```

The contents of LFC dataframe comprises of gene names, baseMean, log2 fold-change, as well as the p-value and adjusted p-value.
<img width="488" height="267" alt="image" src="https://github.com/user-attachments/assets/e2ed0e2e-ce99-4a1c-87fb-b9b061ce9128" />


>  QC plots
> 
Doing some quality control checks or "sanity checks" are always good to ensure the data is reliable before trusting downstream results.
Some examples of QC plots which we are going to prepare for our analysis includes:
  1. MA plots
  2. Dispersion plots
  3. PCA

<img width="2879" height="1799" alt="image" src="https://github.com/user-attachments/assets/284211cb-8f70-4b26-a865-caec7e18d10f" />

## Principal Component Analysis (PCA)
PCA in DESeq2 is an exploratory QC step which helps verify that the biological replicates behaved as expected. Additionally, it helps detect outliers and unicever technical effect which could bias your differential expression results. 

```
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
```

<img width="2591" height="1619" alt="image" src="https://github.com/user-attachments/assets/cdf5eea4-a0a7-45b9-98a6-ceb6137214d6" />

```
#plotPCA from DEseq2 plots uses the top 500 genes:
data = plotPCA(rld, intgroup = c("Strain"), returnData = TRUE)
p <- ggplot(data, aes(x = PC1, y = PC2, color = Strain ))
p <- p + geom_point() + theme ()
print(p)
```
<img width="2591" height="1619" alt="image" src="https://github.com/user-attachments/assets/570eb046-5116-4465-b96f-10c4a34eaec9" />

```
#Alternatively, PCA can be carried out using all genes:
df_out <- as.data.frame(pca$x)
df_out$group <- samples[,3]

#Include the next two lines to add the PC % to the axis labels
#percentage <- round(pca$sdev / sum(pca$sdev) * 100, 2)
#percentage <- paste( colnames(df_out), paste0(" (", as.character(percentage), "%", ")"), sep="") 

p <- ggplot(df_out, aes(x = PC1, y = PC2, color = group))
p <- p + geom_point() + theme () #+ xlab(percentaggroupp <- p + geom_point() + theme () #+ xlab(percentage[1]) + ylab(percentage[2])

print(p)
```
<img width="2591" height="1619" alt="image" src="https://github.com/user-attachments/assets/d5bb6bbd-1d62-4525-aba5-2349a8221e80" />

## MA Plot
MA plot is one of the core interpretation tools in DESeq2 and other RNA-seq differential expression workflows. It helps in visualization of effect size vs expression level. X-axis (average expression): mean of normalized counts across samples on log scale and Y-axis (log2 fold change): estimated effect size i.e difference between the two condition. In a summary, MA plot helps summarize differential expression results across all genes from a single plot, helps check for bias and determine which genes are significant. 

```
plotMA(LFC, main = 'MA_plot_sPol55_vs_sPol00', cex = 0.5)
```
<img width="2879" height="1799" alt="image" src="https://github.com/user-attachments/assets/1daf4917-3950-47cf-8763-3bb5d13f6986" />

## Distribution of p-values and FDRs
Visualizing the distribution of p-values and false discovery rates (FDRs) in DESeq2 analysis helps assess whether the results obtained are meaningful and whether the assumptions of the model fit with our data.
If there are no true differences, p-values should be roughly uniformly distributed between 0 and 1. 
If real signal (true differential expression) does exist, the histogram should reveal a peak near 0. Peaks near the middle suggests issues with normalization, improper design selection or even possible outliers. 

```
#The distribution of p-values
hist(LFC$pvalue, breaks = 100, col = 'grey', main = 'p-value_distribution', xlab = 'p-value')
```

<img width="2879" height="1799" alt="image" src="https://github.com/user-attachments/assets/5d0bc04b-f264-41ff-b0bd-9783a2e6a0c8" />

>  Visualizing FDRs or adjusted p-values
This helps us understand how many genes actually pass the chosen threshold (p.adjust < 0.05). It tells us whether there is a sharp separation between significant and non-significant genes after mulitple correction.

```
#The false-discovery rate distribution
hist(LFC$padj, breaks = 100, col = 'grey', main = 'FDR_distribution', xlab = 'Adjusted p-value')
```
<img width="2879" height="1799" alt="image" src="https://github.com/user-attachments/assets/751c175f-6d2f-49c3-8398-d707d39b89c5" />

## Volcano Plots
Volcano plot is a visualization which combines statistical significance and effect size for each gene, which makes it ideally easier to identify biologically meaningful hits. 

The X-axis (log2 fold change) measures the magnitude of change in expression between the two conditions. Negative values indicates downregulated genes (treatment < control), while positive values indicates upregulated genes (treatment > control). The Y-axis measures the strength of statistical significance, meaning higher values infer more statistical differences. 

Simply put, genes far left/right = large fold differences, Genes high up = strong significance and genes in the corner = most biologically interesting candidates. 

```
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
```
<img width="2591" height="1619" alt="image" src="https://github.com/user-attachments/assets/e036050b-8033-4bfb-a582-a4da61023ecb" />

# Data exploration
**1. How many genes are differentially expressed?**
Now, we take a look at how many genes are actually differentially expressed in our data.
```
# Data exploration

total_DEG <- LFC[which(LFC$padj < 0.05 & abs(LFC$log2FoldChange) > 2),] 
dim(total_DEG) # to check the number of DEGs.
#The total number of DEGs with an adjusted p-value<0.05
summary(LFC, alpha=0.05)
#The total number of DEGs with an adjusted p-value<0.05 AND absolute fold-change > 2
sum(!is.na(padj) & padj < 0.05 & abs(log2FoldChange) >2) # Same thing as above just done a bit differently.

#Decreased expression:
sum(!is.na(padj) & padj < 0.05 & log2FoldChange <0) #any fold-change
sum(!is.na(padj) & padj < 0.05 & log2FoldChange <(-2)) #fold-change greater than 2

#Increased expression:
sum(!is.na(padj) & padj < 0.05 & log2FoldChange >0) #any fold-change
sum(!is.na(padj) & padj < 0.05 & log2FoldChange >2) #fold-change greater than 2

```
  
**2. Which are the top differentially expressed genes?**
```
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
```
<img width="574" height="196" alt="image" src="https://github.com/user-attachments/assets/61b9a6ff-7b8d-4a00-982e-d9791b845278" />

**3.  Plotting the expression of the top genes.**
```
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
```
<img width="2879" height="1799" alt="image" src="https://github.com/user-attachments/assets/a2f63f1f-8fe3-4607-90af-3626fedd01a3" />
