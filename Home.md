# scRef

A reference-based toolkit for single-cell analysis

# dbRef

A web resource of references. <a href='https://github.com/jumphone/scRef/tree/master/Reference'>Visit dbRef</a>

# Table of content

* [Citation](https://github.com/jumphone/scRef/wiki/Intro#citation)
* [Download](https://github.com/jumphone/scRef/wiki/Intro#citation#download)
* [Requirement](https://github.com/jumphone/scRef/wiki/Intro#citationrequirement)
* [Input format](https://github.com/jumphone/scRef/wiki/Intro#citation#input-format)
* [Usage](#Usage)
    * [1. Single-round classification](#1-single-round-classification)
    * [2. scRef-two-round classification (RBC)](#2-SCREF-two-round-classification-RBC)
    * [3. Compare the results of clustering method and scRef](#3-Compare-the-results-of-clustering-method-and-scRef)
    * [4. scRef & Seurat](#4-scRef--Seurat)
    * [5. scRef-tSNE plot alignment (TPA)](#5-scRef-tSNE-plot-alignment-TPA)
    * [6. scRef-trajectory detection (TDE)](#6-scRef-trajectory-detection-TDE)
* [License](#License)


# Citation

Feng Zhang, Yaguang Dou, Rohit R Rao, Q. Richard Lu, Weidong Tian; SCREF: a reference-based solution for single-cell analysis, Coming Soon

# Download

### Whole repository:

Download: https://github.com/jumphone/scRef/archive/master.zip

### Only "scRef.R":

curl https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R > scRef.R


# Requirement

R: 3.5.0

Denpendent R packages: pcaPP, MASS, ggplot2, igraph, pastecs

# Input format

Single-cell and reference expression matrix must be tab-delimited with header and row names.

For reference expression matrix, we recommend using TPM, FPKM, RPKM, RPK, or UMI matrix. 

For single-cell expression matrix, we recommend using UMI matrix.