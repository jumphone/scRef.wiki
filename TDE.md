# Trajectory DEtection (TDE)

Detect trajectory based on the result of scRef.

Note: the input should have at least three cell types

Please install "MASS", "ggplot2", and "igraph":

    install.packages('MASS')
    install.packages('ggplot2')
    install.packages('igraph')

## Demo data (GSE75330_Oligodendrocyte): 

<img src="https://github.com/jumphone/scRef/blob/master/source/Usage6_original.png?raw=true" width="420">

## Our result (GSE75330_Oligodendrocyte): 

<img src="https://github.com/jumphone/scRef/blob/master/source/Usage6.png?raw=true" width="420">

## Minimum Spanning Tree (MST) (GSE75330_Oligodendrocyte): 

Distance Calculation:

<img src="https://github.com/jumphone/scRef/blob/master/source/Usage6_distance.png?raw=true" width="240">

Result:

<img src="https://github.com/jumphone/scRef/blob/master/source/Usage6_MST.png?raw=true" width="420">


## Code:
     
    #install.packages('MASS')
    #install.packages('ggplot2')
    
    library(Seurat)
    #source('scRef.R')
    source('https://raw.githubusercontent.com/jumphone/scRef/master/scRef.R')
    
    pbmc=readRDS('GSE75330.RDS')
    exp_ref_mat=read.table('GSE75330_mouse_combined_reference.txt',header=T,row.names=1,sep='\t')
    
### Step 1. RBC
    out=.get_log_p_sc_given_ref(pbmc@raw.data, exp_ref_mat)
    
### Step 2. Construct trajectory
    result=.trajectory(out, plot_type='polygon', plot_size=1.7, label_dist=1.2, label_size=10, random_ratio=0.03)

    png(filename = "TraOPC.png",width = 1024, height = 1024)
    result$ggplot
    dev.off()
    
### Step 3. Generate Minimum Spanning Tree (MST):
    #install.packages('igraph')
    library(igraph)
    
    MST=.generate_mst(result$mat)
    pdf('MST.pdf')
    plot(MST)
    dev.off()