# Differential_expression_analysis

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
**2. Read in the transcript to gene ID file **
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
Now, we can perform Differential expression using DESeq2. It basically uses the counts informations and a data-frame called colData should be generated. 
