"""Run using the original atlas environment in its work root. No file is modified."""
import anndata as ad, scanpy as sc, pandas as pd
from pathlib import Path
x=ad.read_h5ad("work/log.h5ad")
assert x.n_obs==1066 and x.obs.donor.nunique()==3
sc.pp.highly_variable_genes(x,n_top_genes=2000,flavor="seurat")
sc.pp.pca(x,n_comps=20,random_state=20261210)
sc.pp.neighbors(x,n_pcs=20,n_neighbors=15,random_state=20261210)
sc.tl.umap(x,random_state=20261210)
t=x.obs[["type","donor"]].copy()
t["UMAP1"]=x.obsm["X_umap"][:,0];t["UMAP2"]=x.obsm["X_umap"][:,1]
t.index.name="cell";print(t.reset_index().to_csv(sep="\t",index=False),end="")
