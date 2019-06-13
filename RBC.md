# Reference Based Classification (RBC)

<img src="https://github.com/jumphone/scRef/raw/master/source/Input_format.png" width="500">

Single-cell and reference expression matrix must have header (cell) and row names (gene).

For reference expression matrix, we recommend using TPM, FPKM, RPKM, RPK, UMI (which can be used to compare the expression levels of different genes) matrix. 

For single-cell expression matrix, we recommend using UMI (or TPM, FPKM, RPKM, RPK) matrix.

Please install "pcaPP" package to run fast-kendall:

    install.packages"pcaPP"
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')

# Usage:
* [1. Single-round classification](https://github.com/jumphone/scRef/wiki/RBC#reference-based-classification-rbc)
* [2. Two-round classification (recommended)](https://github.com/jumphone/scRef/wiki/RBC#2-two-round-classification-recommended)
* [3. scRef & Seurat](https://github.com/jumphone/scRef/wiki/RBC#3-scref--seurat)
* [4. scRef & unsupervised clustering](https://github.com/jumphone/scRef/wiki/RBC#4-scref--unsupervised-clustering)

# 1. Single-round classification

### Code:

    #install.packages('pcaPP')    
    #source('scRef.R')
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    
    # Load data
    exp_sc_mat=read.table('Zeisel_exp_sc_mat.txt',header=T,row.names=1,sep='\t')
    exp_ref_mat=read.table('Reference_expression.txt',header=T,row.names=1,sep='\t')
    
    # Kendall
    out=.get_cor(exp_sc_mat, exp_ref_mat, method='kendall',CPU=4, print_step=10)
    tag=.get_tag_max(out)
    write.table(tag,file='Kendall.txt',quote=F,row.names=F,col.names=T,sep='\t')
    
    # Spearman
    out=.get_cor(exp_sc_mat, exp_ref_mat, method='spearman',CPU=4, print_step=10)
    tag=.get_tag_max(out)
    write.table(tag,file='Spearman.txt',quote=F,row.names=F,col.names=T,sep='\t')

    # Multinomial
    out=.get_log_p_sc_given_ref(exp_sc_mat, exp_ref_mat, CPU=4, print_step=10)
    tag=.get_tag_max(out)
    write.table(tag,file='Multinomial.txt',quote=F,row.names=F,col.names=T,sep='\t')

    # Pearson
    out=.get_cor(exp_sc_mat, exp_ref_mat, method='pearson',CPU=4, print_step=10)
    tag=.get_tag_max(out)
    write.table(tag,file='Pearson.txt',quote=F,row.names=F,col.names=T,sep='\t')

# 2. Two-round classification (recommended)

   Users can directly use "SCREF" funtion to do two-round annotation.
   
### Code:

    #install.packages('pcaPP') 
    #source('scRef.R')
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    
    # Load data
    exp_sc_mat=read.table('Zeisel_exp_sc_mat.txt',header=T,row.names=1,sep='\t')
    exp_ref_mat=read.table('Reference_expression.txt',header=T,row.names=1,sep='\t')
   
    # SCREF annotation
    tag=SCREF(exp_sc_mat, exp_ref_mat, CPU=4, print_step=10)$tag2
    
    # Output results
    write.table(tag,file='Semi.txt',quote=F,row.names=F,col.names=T,sep='\t')
    
### OR:
    
    #source('scRef.R')
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    
    # Load data
    exp_sc_mat=read.table('Zeisel_exp_sc_mat.txt',header=T,row.names=1,sep='\t')
    exp_ref_mat=read.table('Reference_expression.txt',header=T,row.names=1,sep='\t')
   
    # First-round annotation - Kendall
    out=.get_cor(exp_sc_mat, exp_ref_mat, method='kendall',CPU=4, print_step=10)
    out[which(is.na(out))] = -1
    tag=.get_tag_max(out)  
    
    # Build local reference
    LocalRef=.generate_ref(exp_sc_mat, tag, min_cell=10)  
    
    # Second-round annotation - Multinomial
    out=.get_log_p_sc_given_ref(exp_sc_mat, LocalRef, CPU=4, print_step=10)
    tag=.get_tag_max(out)
    
    # Output results
    write.table(tag,file='Semi.txt',quote=F,row.names=F,col.names=T,sep='\t')

# 3. scRef & Seurat

### Original labels for human Peripheral Blood Mononuclear Cells (PBMC) 

Source: https://satijalab.org/seurat/pbmc3k_tutorial.html


<img src="https://github.com/jumphone/scRef/blob/master/source/Usage4_Original.png?raw=true" width="520">


### scRef labels (Reference: HumanTissue_Bulk_GtexV7, [Download](https://github.com/jumphone/scRef/tree/master/Reference)) 


<img src="https://github.com/jumphone/scRef/blob/master/source/Usage4_scRef.png?raw=true" width="570">


### scRef labels (Reference: HumanBrainDev_Bulk_AllenBrain, [Download](https://github.com/jumphone/scRef/tree/master/Reference)) 

Please note that this brain reference may not be suitable for PBMC. 

Smaller number indicates earlier development stage.

<img src="https://github.com/jumphone/scRef/blob/master/source/Usage4_scRef_dev.png?raw=true" width="450">

### Code:

    library(Seurat)
    load('pbmc.RData')
    #source('scRef.R')
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    
    # To get Seurat object "pbmc", please follow the instruction of Seurat:
    # https://satijalab.org/seurat/pbmc3k_tutorial.html 
        
    COL=c()
    i=1
    while(i <=length(pbmc@ident)){
        this_col=which(colnames(pbmc@raw.data)==names(pbmc@ident)[i])
        COL=c(COL,this_col)
	    i=i+1
        }      
    exp_sc_mat=as.matrix(pbmc@raw.data)[,COL]
    
    #############GTEX############
    exp_ref_mat=read.table('GTEx_v7_median_tpm_human.txt',header=T,row.names=1,sep='\t',check.name=F)    
    tag=SCREF(exp_sc_mat, exp_ref_mat)$tag2
    pbmc@meta.data$scref=tag[,2]
    TSNEPlot(object = pbmc, do.label=T, label.size=2.2, group.by ='scref')
    
    ##############DEV#################
    exp_ref_mat=read.table('exp_ref_mat_human_brain_dev',header=T,row.names=1,sep='\t',check.name=F)
    tag=SCREF(exp_sc_mat, exp_ref_mat)$tag2
    pbmc@meta.data$scref=tag[,2]
    COLOR=heat.colors(n=length(table(pbmc@meta.data$scref))+2)
    TSNEPlot(object = pbmc, colors.use=COLOR, group.by ='scref')
    
    ##################################      

# 4. scRef & unsupervised clustering 

### Step 1.

Use “Seurat” package in R to do the tSNE:

    pbmc = RunTSNE(object = pbmc, dims.use = 1:150, do.fast = TRUE, dim.embed = 2)
    pbmc_3 = RunTSNE(object = pbmc, dims.use = 1:150, do.fast = TRUE, dim.embed = 3)

### Step 2.

Use the tSNE vectors to do hierarchical (or kmeans clustering by using “kmeans” in R) clustering. Users can choose a proper “k” according to the tSNE plot: 

    TSNE_VEC=pbmc_3@dr$tsne@cell.embeddings
    D=dist(TSNE_VEC)
    H=hclust(D)
    C=cutree(H, k=8) 
    pbmc@meta.data$C=C
    TSNEPlot(object = pbmc, do.label=T, group.by ='C')

### Step 3.

Compare the clusters given by hierarchical clustering and the annotation given by scRef. Users can choose a threshold for the “max_over” to get final result (we suggest using a value around 0.8). Users should be careful about the annotation result when there are multiple hits, because the multiple hits might be caused by unknown cell types. 

    #source(“scRef.R”)
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    TAG1=cbind(rownames(TSNE_VEC),C)
    TAG2=read.table('Zeisel_semi.txt', header=T, sep='\t')
    OUT= .compare_two_tag(TAG1, TAG2)
    write.table(OUT, 'COMPARE.txt', sep='\t', quote=F, col.names=T, row.names=F)
 
### Format of “OUT” (output of “.compare_two_tag”):

    Column 1: Max(Column3, Column5)
    Column 2: a cluster label of TAG1
    Column 3: number of overlapped cells divided by number of cells with TAG1’s label 
    Column 4: a cluster label of TAG2
    Column 5: number of overlapped cells divided by number of cells with TAG2’s label 
 
# * Additional Utilities

You can use scRef to check the number of expressed genes of each column (reference), and you can remove some columns with less expressed genes than a given cutoff:
    
    #source('scRef.R')
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    NUMBER=.check_pos(exp_ref_mat)
    CUTOFF=15000
    exp_ref_mat=exp_ref_mat[,which(NUMBER < CUTOFF)] 

You can trim the number of expressed genes (keep top genes) of all columns to a specific number:

    #source('scRef.R')
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    exp_ref_mat=.trim_pos(exp_ref_mat, 12000) 


