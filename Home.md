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

