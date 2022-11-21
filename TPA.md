# TSNE Plot Alignment (TPA)

Visualize scRNA-seq data of different batches in a single dimension reduction (e.g. tSNE) plot .

Users can use this function to align cells to any given dimension reduction plot (e.g. tSNE plot, PCA plot, and UMAP plot, etc.)

Cell types of the input data should be covered by the reference data (the original data of the dimension reduction plot).

## Workflow Process Map: 

<img src="https://github.com/jumphone/scRef/blob/master/source/Usage5.png?raw=true" width="420">

## Result:

<img src="https://github.com/jumphone/scRef/blob/master/source/Usage5_TsneProjection.png?raw=true" width="420">


## Code:

    #library(Seurat)
    #load('pbmc.RData') 
    # To get pbmc data, see https://satijalab.org/seurat/pbmc3k_tutorial.html
    #source('scRef.R')
    #source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    #or
    #source('https://gitee.com/jumphone/scRef/raw/master/scRef.R')
    
    
    
    /home/toolkit/tools/R4.2.0/bin/R
    library(Seurat)
    source('https://gitee.com/jumphone/scRef/raw/master/scRef.R')
    pbmc=readRDS("/home/student006/GC_ClinicalTrial/sctest_gastric/Final/Rename_sce_tSNE.rds")
    pbmc_new=readRDS('/home/student006/GC_ClinicalTrial/sctest_gastric/raw/Represent_0622_result/pbmc_2C.rds')
    IDENT=pbmc$celltype


### Step 1. Get the tSNE plot vector of high-quality single-cell data
    ref_vec=pbmc@reductions$tsne@cell.embeddings

### Step 2. Get the expression matrix of high-quality single-cell data
    exp_ref_mat=pbmc[['RNA']]@counts

### Step 3. Get the cell labels of high-quality single-cell data
    ref_tag=cbind(colnames(pbmc),as.character(IDENT))    
 
### Step 4. Generate the local reference of high-quality single-cell data
    HQRef= .generate_ref(exp_ref_mat, ref_tag, min_cell = 10 )   
   
### Step 5. Get query data
    exp_sc_mat=pbmc_new[['RNA']]@counts
      
### Step 6. Get the cell labels of low-quality single-cell data
    sc_tag=SCREF(exp_sc_mat, HQRef, CPU=30, print_step=100)$tag2
    
    # save predicted celltype of query data
    saveRDS(sc_tag, file='sc_tag.rds')
    
    #pbmc_new$scref=sc_tag[,2]
    #DimPlot(pbmc_new, group.by='scref',label=T,label.size=3)+NoLegend()
 
### Step 7. Conduct tSNE aligment

    out =.vec_projection(exp_sc_mat, sc_tag, exp_ref_mat, ref_tag, ref_vec, 
            method='kendall', nearest_cell=3, alpha=0.5, random_size=30, 
            random_seed=123, CPU=30, print_step=100)
    
    saveRDS(out, file='out_projection.rds') new_vec=out$vec 
    
    new_vec=out$vec
   

### Step 8. Plot the result

    pdf('tmp.pdf',width=7,height=7)
    XLIM=c(min(ref_vec[,1]-1),max(ref_vec[,1]+1))
    YLIM=c(min(ref_vec[,2]-1),max(ref_vec[,2]+1))
    plot(ref_vec,xlim=XLIM,ylim=YLIM,pch=16,col='grey70')
    par(new=T)
    plot(new_vec,xlim=XLIM,ylim=YLIM,pch=16,col='red')
    
    DimPlot(pbmc, group.by='celltype',label=T)+NoLegend()
    dev.off()





  
    /home/toolkit/tools/R4.2.0/bin/R
    library(Seurat)
    source('https://gitee.com/jumphone/scRef/raw/master/scRef.R')
    pbmc=readRDS("/home/student006/GC_ClinicalTrial/sctest_gastric/Final/Rename_sce_tSNE.rds")
    pbmc_new=readRDS('/home/student006/GC_ClinicalTrial/sctest_gastric/raw/Represent_0622_result/pbmc_2C.rds')

    ref_vec=pbmc@reductions$tsne@cell.embeddings

    exp_ref_mat=pbmc[['RNA']]@counts
    exp_sc_mat=pbmc_new[['RNA']]@counts

    ref_tag=cbind(colnames(pbmc),as.character(pbmc$celltype))
    sc_tag=cbind(colnames(pbmc_new),as.character(pbmc_new$celltype))

    out =.vec_projection(exp_sc_mat, sc_tag, exp_ref_mat, ref_tag, ref_vec, 
            method='kendall', nearest_cell=3, alpha=0.5, random_size=30, 
            random_seed=123, CPU=30, print_step=100)
    
    new_vec=out$vec

    pdf('tmp.pdf',width=7,height=7)
    XLIM=c(min(ref_vec[,1]-1),max(ref_vec[,1]+1))
    YLIM=c(min(ref_vec[,2]-1),max(ref_vec[,2]+1))
    plot(ref_vec,xlim=XLIM,ylim=YLIM,pch=16,col='grey70')
    par(new=T)
    plot(new_vec,xlim=XLIM,ylim=YLIM,pch=16,col='red')
    dev.off()

