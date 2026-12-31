import sys; from pathlib import Path; import numpy as np, pandas as pd
R=Path('/data4/01.projects/USER002/01.xiongxin'); H=R/'pancancer_composition_heatmap_20261231'; OUT=Path(sys.argv[1]); OUT.mkdir(parents=True,exist_ok=True)
B=R/'Pan-cancer/python/PanCancer/Project_v5/runs/20261223_ici_atlas_v2_p0_p2_recheck_v1'; EPS=1e-3
u=pd.read_csv(H/'out/ici/sample_eligibility_private.tsv',sep='\t',index_col=0)
u['capture_scope']=pd.read_csv(B/'p0_1_clinical_v2/unit_clinical_master_v2_private.tsv.gz',sep='\t',index_col=0).capture_scope
u=u[u.gate_tumour.astype(bool)&(u.phase_harmonised.eq('pre')|u.ici_exposed_at_sample.eq('untreated'))&u.source.ne('GSE294273')].copy()
h=pd.read_csv(H/'gse123813_histology_private.tsv',sep='\t',header=None)[[0,1]]; HN=dict(GSE123813_bcc='BCC',GSE123813_scc='CSCC')
m=u.source.eq('GSE123813'); q=u[m].join(h.set_index(1)[0].map(HN).rename('histo'),how='left'); assert q.histo.notna().all()   # a patient with both histologies becomes one row per histology
print('patients with both BCC and CSCC libraries:',int(q.groupby('patient').histo.nunique().gt(1).sum()))
q.cancer=q.histo; q.patient=q.patient+'|'+q.histo; q.index=q.index+'|'+q.histo; u=pd.concat([u[~m],q.drop(columns='histo')]); assert u.index.is_unique
x=pd.read_csv(B/'ici_atlas_v2_L4_v1/cell_ici_atlas_v2_L4_v1_private.tsv.gz',sep='\t',usecols=['cell_id','unit_id','group','l4_main_analysis','identity_node'],dtype=str,keep_default_na=False)
k=x.unit_id.str.startswith('GSE123813|'); x.loc[k,'unit_id']+='|'+x.cell_id[k].str.split('::').str[1].map(HN); x=x[x.l4_main_analysis.eq('1')&x.unit_id.isin(u.index)&~x.group.isin(['Epithelial','Mast'])]
nk=x.identity_node.str.startswith('TNK_NK_'); x['parent']=np.where(nk,'NK',x.group.replace('TNK','T'))
den=pd.crosstab(x.unit_id,x.parent).reindex(u.index,fill_value=0); num=pd.crosstab(x.unit_id,x.identity_node).drop(columns='').reindex(u.index,fill_value=0)
own=x[x.identity_node.ne('')].drop_duplicates('identity_node').set_index('identity_node').parent.reindex(num.columns)
cs=u.capture_scope; t_only=cs.isin(['T_sorted','mixed_sorts_T_enriched','T_cells_only_with_TCR']); cd8=cs.eq('CD8_sorted'); cd45=cs.isin(['CD45_enriched','CD45_enriched_immune'])
assert t_only.sum() and cd8.sum()==1 and cd45.sum()
d=den.where(den>=20).astype(float); d.loc[t_only|cd8,'NK']=np.nan; d.loc[cd8,'T']=np.nan; d.loc[cd45,['Stromal','Endothelial']]=np.nan
F=num/d[own].values; P=F.groupby(u.patient).mean(); ca=u.drop_duplicates('patient').set_index('patient').cancer; assert u.groupby('patient').cancer.nunique().max()==1
def agg(P): g=P.groupby(ca.reindex(P.index)); n=g.count(); return g.mean().where(n>=3).T,n.T
M,n=agg(P); cols=M.columns[M.notna().any()]; M,n=M[cols],n[cols]; E=lambda M,e=EPS:np.log2(M.add(e).div(M.mean(axis=1)+e,axis=0))
def w(T,f): T=T.copy(); T.insert(0,'lineage',own); T.index.name='state'; T.to_csv(OUT/f,sep='\t',na_rep='NA')
w(M,'proportion.tsv'); w(E(M),'enrichment.tsv'); w(n,'patient_n.tsv'); P.assign(cancer=ca).to_csv(OUT/'patient_proportion_private.tsv',sep='\t',na_rep='NA')
ok=u[F.notna().any(axis=1)&u.cancer.isin(cols)]; g=ok.groupby('cancer')
cc=pd.DataFrame(dict(patients=g.patient.nunique(),datasets=g.source.nunique(),enriched_patients=ok[ok.exclusion.eq('lineage_enriched_capture')].groupby('cancer').patient.nunique(),sources=g.source.agg(lambda s:','.join(sorted(set(s)))))).fillna(0); cc['enriched_patients']=cc.enriched_patients.astype(int); cc.to_csv(OUT/'cancer_counts.tsv',sep='\t')
u.groupby(['cancer','source','capture_scope']).agg(patients=('patient','nunique')).assign(usable=ok.groupby(['cancer','source','capture_scope']).patient.nunique()).fillna(0).to_csv(OUT/'capture_summary.tsv',sep='\t')
s=[]
for e in [1e-4,5e-4,5e-3,1e-2]:
    a,b=E(M).stack(),E(M,e).stack(); k=a.abs()>=.5; s.append((f'eps_{e:g}',np.corrcoef(a,b)[0,1],(np.sign(a[k])==np.sign(b[k])).mean()))
pd.DataFrame(s,columns=['sensitivity','pearson','sign_agreement_abs_ge_0p5']).to_csv(OUT/'sensitivity_summary.tsv',sep='\t',index=False)
src=u.drop_duplicates('patient').set_index('patient').source; Z=P.groupby([ca.reindex(P.index).rename('cancer'),src.reindex(P.index).rename('source')]); D=Z.mean().where(Z.count()>=3).T; D.to_csv(OUT/'dataset_proportion.tsv',sep='\t',na_rep='NA')
print(cc.to_string()); print(n.groupby(own).max().to_string()); print(pd.DataFrame(s).round(3).to_string()); print(D[['BRCA','HNSC']].round(3).to_string())
