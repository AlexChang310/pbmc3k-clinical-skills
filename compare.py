"""Compare two public tutorial runs. Usage: python compare.py seurat_run scanpy_run new_directory"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score
s,p,d=map(Path,sys.argv[1:])
a,b=(pd.read_csv(k/'annotated.csv',index_col=0) for k in (s,p))
assert a.index.is_unique and b.index.is_unique and len(a)==2638 and set(a.index)==set(b.index)
b=b.loc[a.index]
q,r=(pd.read_csv(k/'qc.csv',index_col=0) for k in (s,p))
r=r.loc[q.index]
assert len(r)==2700 and np.allclose(q.percent_mt if 'percent_mt' in q else q['percent.mt'],r.pct_counts_mt,atol=1e-5)
assert np.array_equal(q.nFeature_RNA,r.n_genes_by_counts) and np.array_equal(q.nCount_RNA,r.total_counts)
passqc=(q.nFeature_RNA>200)&(q.nFeature_RNA<2500)&(q['percent.mt']<5)
assert set(q.index[passqc])==set(a.index)
print('QC fails by high genes, low genes, MT:',(q.nFeature_RNA>=2500).sum(),(q.nFeature_RNA<=200).sum(),(q['percent.mt']>=5).sum())
print('medians before / after',q.median(numeric_only=True),q[passqc].median(numeric_only=True))
t,u=(pd.read_csv(k/'thresholds.csv') for k in (s,p))
pd.testing.assert_frame_equal(t,u)
print('Shared HVGs by displayed symbol',len(set((s/'hvg.txt').read_text().splitlines())&set(pd.read_csv(p/'features.csv',index_col=0).query('highly_variable').index)))
ari=adjusted_rand_score(a.cluster,b.leiden)
print('ARI',ari)
if set(a.candidate)>={'Naive CD4 T','Memory CD4 T'} and a.candidate.nunique()==a.cluster.nunique():
    print('ARI after combining two CD4 labels for comparison only',adjusted_rand_score(a.candidate.replace({'Naive CD4 T':'CD4 T','Memory CD4 T':'CD4 T'}),b.leiden))
d.mkdir(exist_ok=False,parents=True)
t.to_csv(d/'thresholds.csv',index=False)
cross=pd.crosstab(a.cluster,b.leiden)
cross.columns=['Scanpy '+str(k) for k in cross.columns]
cross.to_csv(d/'cross.csv',index_label='Seurat')
for table,label,col in [(a,'Seurat','cluster'),(b,'Scanpy','leiden')]:
    table.groupby([col,'candidate']).size().to_csv(d/(label+'.csv'),header=['cells'])
print(cross)
