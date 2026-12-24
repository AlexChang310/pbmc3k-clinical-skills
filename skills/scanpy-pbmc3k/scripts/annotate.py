import sys,hashlib,os
from pathlib import Path
os.environ.setdefault("MPLBACKEND","Agg")
import numpy as np,pandas as pd,scanpy as sc, matplotlib.pyplot as plt
out=Path(sys.argv[1])
a=sc.read_h5ad(out/'base.h5ad')
assert a.shape==(2638,13714) and np.isfinite(a.obsm["X_umap"]).all()
ref=pd.read_csv(sys.argv[2],dtype=str).set_index('sha256')
rows=[]
for i in a.obs.leiden.cat.categories:
    bar=sorted(a.obs_names[a.obs.leiden==i])
    key=hashlib.sha256(('\n'.join(bar)+'\n').encode()).hexdigest()
    rows.append((key,i,len(bar),ref.candidate.get(key,None)))
d=pd.DataFrame(rows,columns=ref.reset_index().columns)
if d.candidate.isna().any():
    d.to_csv(out/'review.csv',index=False)
    sys.exit('Partition changed. Inspect marker evidence, complete review.csv, use it as second argument.')
a.obs['candidate']=a.obs.leiden.astype(str).map(dict(zip(d.cluster,d.candidate))).astype('category')
assert not a.obs.candidate.isna().any()
sc.set_figure_params(dpi=100,facecolor='white',vector_friendly=False)
genes='IL7R CD79A MS4A1 CD8A CD8B LYZ CD14 LGALS3 S100A8 GNLY NKG7 KLRB1 FCGR3A MS4A7 FCER1A CST3 PPBP'.split()
def save(name):
    for ext in ['pdf','png']:plt.gcf().savefig(out/(name+'.'+ext),dpi=300,bbox_inches='tight')
    plt.close('all')
sc.pl.umap(a,color='candidate',legend_loc='on data',legend_fontsize=9,title='',frameon=False,show=False)
save('16_annotated')
sc.pl.dotplot(a,genes,groupby='candidate',show=False);save('17_dotplot')
sc.pl.stacked_violin(a,genes,groupby='candidate',show=False);save('18_stacked')
a.obs[['leiden','candidate']].assign(UMAP1=a.obsm['X_umap'][:,0],UMAP2=a.obsm['X_umap'][:,1]).to_csv(out/'annotated.csv')
a.write_h5ad(out/'final.h5ad',compression='gzip')
