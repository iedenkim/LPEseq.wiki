# Analysing non-replicated RNA-seq data with LPEseq package
Jungsoo Gim (iedenkim@gmail.com)

Last update: Aug.23.2015
## Introduction
The *LPEseq* is an R package for performing differential expression (DE) test with RNA sequencing data. Briefly, *LPEseq* extends local pooled error method, which was developed for microarray data analysis, to sequencing data even with non-replicated sample in each condition. A number of methods are available for both count-based and FPKM-based RNA-Seq data. Among these methods, few (for example, *EdgeR* and *DESeq*) can deal with no replicate data, but not accurately. *LPEseq* was designed for the RNA-Seq data with a small number of replicates, especially with non-replicate in each class. Also *LPEseq* can be equally applied both count-base and FPKM-based (non-count values) input data. This brief vignette is written for the users who want to use the *LPEseq* for their DE analysis. An extended documentation about the method can be found in our original manuscript 
## Installation
The source code and the package of *LPEseq* are freely available from github website(It is submitted to CRAN). You can use it by loading source code,

    `> source("LPEseq.R")`
    or
    `> install.packages("local_folder/LPEseq_version.tar.gz", repos=NULL, type="source")`

## What’s in *LPEseq*
The *LPEseq* package comes with a number of functions to perform a differential expression test with or without replicates. The main functions are `LPEseq.normalise()` and `LPEseq.test()`, which are designed for running a normalization across the samples and a whole differential expression test, respectively. All the functions that start with the same as the package are newly developed in our method while others are from original LPE package. The most of the functions are described in the manual available in our web-site.

## Quick Example
### Input Data: generation
The *LPEseq* package starts its analysis with read counts. Therefore you have to equip yourself with RNA-Seq read count data sets on your hand first. The package expects count data in the form of a matrix (or a vector) of integer values. But it is not limited to non-count data, for example, FPKM values generated using Cufflinks. If you are not familiar with generating count table, please visit web-sites to learn how to obtain such a data. Good references are GenomicRanges in Bioconductor, htseq-count script written in Python framework, the well-known software and etc. In this tutorial, you do not need count dataset right away. Using `generateData()`, you can generate simulated dataset and learn how to use LPEseq library without real dataset.
Now you are ready to generate the simulation dataset by typing,

    > set.seed(5)
    > simData <- generateData(n.rep=3, n.deg=1000)

Let us take a look at the data generated using `generateData()` function.

    > head(simData)
    condition1.1 condition1.2 condition1.3 condition2.1 condition2.2 condition2.3 DEG
    gene_1         1299          541         1109            0            0            0   1
    gene_2            0            0            0            0            0            0   0
    gene_3            0            0            0            0            0            0   0
    gene_4           26           39           41           27           36           31   0
    gene_5            0            0            0            0            0            0   0
    gene_6            0            0            0            0            0            0   0

The output of generated data consists of 20000 genes with 6 samples (three replicate per each condition) and differential expression index in the last column (denoted by DEG). DEGs are indexed with 1 otherwise 0.
If you have your own data, you can directly read the data with read.table().Once you loaded your own data, the following analysis procedure is the same. 

    > yourData <- read.table("your_data.txt", header = , sep = , …)

To visualize mean and variance of the data, *LPEseq* provides AVplot() function.

    > par(mfrow=c(1,2))
    > AVplot(simData[,1:3])
    > AVplot(simData[,1:3], logged=F)

