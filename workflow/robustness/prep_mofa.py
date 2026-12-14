"""Robustness (code v7): rebuild approximate MOFA2 input views for the 5-seed reconstruction of the frozen thesis fit.

This is a SENSITIVITY CHECK, not the thesis fit. The thesis factors come from Tziaxri/msc_thesis@a2ca82ca
(legacy/upstream_msc_thesis_a2ca82ca/pipeline/node03a_mofa_fit.py), whose inputs (Node-1 export) are not public.
Known deviations from node03a: RNA top-4,000 by variance (node03a: by MAD among symbol-annotated genes); each
feature z-scored and scale_views=False (node03a: feature-centred, scale_views=True); 324 miRNAs by variance
(node03a: all 324 precursors passing its expression filter). CpGs: the same 3,371 gene/enhancer-annotated,
autosomal, unmasked probes. Concordance with the thesis factors: results/robustness_cached/mofa_baseline_match.csv.
Usage: python prep_mofa.py <benchmark_dir> <HM450.hg38.mask.tsv.gz> <cpg_anno450k.tsv> <eligible.txt> <out_dir>
"""
import pandas as pd, numpy as np, sys, os
LUNG, MASK, ANNO, ELIG, OUT = sys.argv[1:6]; os.makedirs(OUT, exist_ok=True)
elig=pd.read_csv(ELIG,header=None)[0].tolist()
pat=lambda c:'-'.join(c.split('.')[:3])
def tumours(d):
    d=d[[c for c in d.columns if c.split('.')[3]=='01']].copy(); d.columns=[pat(c) for c in d.columns]
    return d.loc[:,[p for p in d.columns if p in set(elig)]]
rd=lambda f: pd.read_csv(os.path.join(LUNG,f),sep=r'\s+',index_col=0,engine='c')
rna=tumours(rd('exp')); meth=tumours(rd('methy')); mir=tumours(rd('mirna'))
# RNA
r=rna[~rna.index.str.startswith('?|')]
r=r[(r>=1).mean(axis=1)>=0.2]
lr=np.log2(r+1); lr.index=[i.split('|')[0] for i in lr.index]
lr=lr[~lr.index.duplicated()]
rv=lr.loc[lr.var(axis=1).sort_values(ascending=False).index[:4000]]
# methylation: autosomal, gene- or enhancer-annotated (IlluminaHumanMethylation450kanno.ilmn12.hg19, exported by r01_cpg_anno450k.R),
# minus Zhou et al. hg38 M_general masked probes -> 3,371 CpGs (thesis count); beta -> M-value
a=pd.read_csv(ANNO,sep='\t').set_index('cpg')
mask=pd.read_csv(MASK,sep='\t',usecols=['Probe_ID','M_general']).set_index('Probe_ID').M_general
aut=a[~a.chr.isin(['chrX','chrY'])]
ge=aut[(aut.gene.fillna('')!='')|(aut.enh.fillna('')!='')].index
keep=[c for c in ge if c in meth.index and not bool(mask.get(c,False))]
print('methylation CpGs',len(keep))
b=meth.loc[keep].clip(1e-6,1-1e-6); mv=np.log2(b/(1-b))
# miRNA
m=mir[(mir>=1).mean(axis=1)>=0.2]; print('miRNA RPM>=1 in 20%',len(m))
lm=np.log2(m+1)
def nzv(x,freq=95/5,uniq=10):
    vc=x.round(6).value_counts()
    fr=vc.iloc[0]/vc.iloc[1] if len(vc)>1 else np.inf
    return (fr>freq) and (100*len(vc)/len(x)<uniq)
nz=lm.apply(lambda row: nzv(row.dropna()),axis=1)
lm2=lm[~nz]; print('after caret nzv',len(lm2))
lm2=lm2.loc[lm2.var(axis=1).sort_values(ascending=False).index[:324]]  # thesis count 324; original NZV rule not recoverable
for n,d in [('rna',rv),('meth',mv),('mir',lm2)]:
    d.to_parquet(os.path.join(OUT,f'view_{n}_raw.parquet')); print(n,d.shape)

# z-score each feature, align samples to the 494 eligible tumours, and write the npz consumed by fit_mofa.py
z=lambda d: d.sub(d.mean(axis=1),axis=0).div(d.std(axis=1),axis=0)
V={'RNA':z(rv).T.reindex(elig),'Methylation':z(mv).T.reindex(elig),'miRNA':z(lm2).T.reindex(elig)}
np.savez_compressed(os.path.join(OUT,'views_base3.npz'),views=np.array(list(V)),samples=np.array(elig),
    **{f'X_{k}':v.values.astype(float) for k,v in V.items()},**{f'F_{k}':np.array(v.columns,dtype=str) for k,v in V.items()})
