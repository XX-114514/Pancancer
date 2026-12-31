"""patient-level composition -> cancer matrices. usage: compute.py atlas|ici OUT"""
import sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
R = Path('/data4/01.projects/USER002/01.xiongxin'); c, OUT = sys.argv[1], Path(sys.argv[2])/sys.argv[1]; OUT.mkdir(parents=True, exist_ok=True)
ICI = R/'Pan-cancer/python/PanCancer/Project_v5/runs/20261223_ici_atlas_v2_p0_p2_recheck_v1/ici_atlas_v2_L4_v1'
EPS, EPSS, MINP, MINT = 1e-3, [1e-4, 5e-4, 5e-3, 1e-2], 3, 100
V = ['identity', 'state', 'cluster']
if c == 'atlas':
    x = pd.read_pickle(R/'atlas31_v14_downstream_20261222/master_v14_private.pkl')
    x = x[x.admit][['unit', 'group', 'cluster_key']+[v+'_node' for v in V]].astype(str)
    u = pd.read_csv(R/'atlas31_v14_downstream_20261222/units_private.tsv', sep='\t', index_col=0)
    u['cancer'] = u.oncotree.replace(dict(CERVIX='CESC', STOMACH='GC', OVARY='OV'))
    u['treated'] = u.treatment.eq('on_or_after_treatment')
    pre = u.assign(p=u.treatment.eq('untreated_or_pretreatment')).groupby('patient').p.transform('any')
    prim = u.site.eq('primary_organ_site')
    def why(site_ok):
        # the treatment priority is applied among samples that already pass the site rule
        p = u[site_ok & u.treatment.eq('untreated_or_pretreatment')].patient.unique()
        return pd.Series(np.select([~site_ok, u.treated & u.patient.isin(p)], ['site_'+u.site, 'treated_sample_of_patient_with_baseline'], ''), u.index)
    u['exclusion'] = why(prim)
    allsite = why(pd.Series(True, u.index))
    sets = dict(primary=(u.exclusion.eq(''), 20), min50=(u.exclusion.eq(''), 50), no_treated=(prim & ~u.treated, 20), all_sites=(allsite.eq(''), 20))
else:
    k = ['unit_id', 'group', 'cluster_key', 'l4_main_analysis']+[v+'_node' for v in V]
    x = pd.read_csv(ICI/'cell_ici_atlas_v2_L4_v1_private.tsv.gz', sep='\t', usecols=k, dtype=str, keep_default_na=False)
    assert len(x) == 4757021
    x = x[x.l4_main_analysis.eq('1')].rename(columns=dict(unit_id='unit')); assert len(x) == 4299652
    x = x[x.group.ne('Epithelial')]
    u = pd.read_csv(ICI/'unit_admission_v1_private.tsv.gz', sep='\t', index_col=0).rename(columns=dict(patient_key='patient'))
    CA = dict(GSE169246='BRCA', GSE176021='NSCLC', GSE200996='HNSC', GSE206325='HCC', GSE235863='HCC', GSE236581='COADREAD', GSE241934='NSCLC', GSE246613='BRCA',
              GSE256326='MRC', GSE266919='BRCA', GSE286827='HNSC', GSE294109='CCRCC', GSE305078='BRCA', GSE123813='BCC/CSCC', GSE294273='metastases', GSE315928='GC')
    u['cancer'] = u.source.map(CA); assert u.cancer.notna().all()
    base = u.phase_harmonised.eq('pre') | u.ici_exposed_at_sample.eq('untreated')
    tum = u.gate_tumour.astype(bool); bb = u.gate_composition_backbone.astype(bool)
    u['exclusion'] = np.select([~tum, ~bb, ~base], ['tissue_'+u.tissue_class, 'lineage_enriched_capture', 'not_pretreatment_'+u.phase_harmonised], '')
    ok = tum & base & ~u.cancer.isin(['metastases'])
    sets = dict(primary=(u.exclusion.eq(''), 20), min50=(u.exclusion.eq(''), 50), with_enriched_cohorts=(ok, 20))
x = x[x.unit.isin(u.index)]
own = {v: x[x[v+'_node'].ne('')].drop_duplicates(v+'_node').set_index(v+'_node').group for v in V}
for v in V: assert own[v].index.is_unique
den = pd.crosstab(x.unit, x.group).reindex(u.index, fill_value=0); tot = den.sum(axis=1)
num = {v: pd.crosstab(x.unit, x[v+'_node']).drop(columns='', errors='ignore').reindex(u.index, fill_value=0) for v in V}

def agg(P, cols):
    """P: patient x feature with NaN = not measured -> cancer mean, n"""
    g = P.groupby(ca.reindex(P.index)); m, n = g.mean(), g.count()
    return m.where(n >= MINP).reindex(cols).T, n.reindex(cols).T

def enr(M, e, ref=None):
    ref = M.mean(axis=1) if ref is None else ref
    return np.log2(M.add(e).div(ref+e, axis=0))

ca = u.drop_duplicates('patient').set_index('patient').cancer
assert u.groupby('patient').cancer.nunique().max() == 1
res, rep = {}, dict(cohort=c, epsilon=EPS)
for s, (keep, mn) in sets.items():
    U = u[keep]; F = {}
    F['major'] = den.loc[U.index].div(tot.loc[U.index].where(tot.loc[U.index] >= MINT), axis=0)
    for v in V:
        d = den.loc[U.index]; d = d.where(d >= mn)
        F[v] = num[v].loc[U.index].div(d[own[v][num[v].columns]].values)
        assert np.nanmax(F[v].T.groupby(own[v]).sum(min_count=1).values) <= 1+1e-9
    P = {k: f.groupby(U.patient).mean() for k, f in F.items()}
    nt = P['major'].notna().any(axis=1).groupby(ca).sum()
    if s == 'with_enriched_cohorts': nt = P['identity'].notna().any(axis=1).groupby(ca).sum()
    cols = sorted(nt.index[nt >= MINP])
    res[s] = {k: agg(p, cols) for k, p in P.items()}; res[s]['P'] = P; res[s]['cols'] = cols
    rep[s] = dict(samples=int(keep.sum()), patients=int(U.patient.nunique()), cancers={k: int(nt[k]) for k in cols}, below_min={k: int(n) for k, n in nt.items() if n < MINP})
D = res['primary']; cols = D['cols']; w = lambda d, n: d.to_csv(OUT/n, sep='\t', na_rep='NA')
sing = own['identity'].value_counts(); sing = set(sing.index[sing == 1])
for k in ['major']+V:
    M, n = D[k]; grp = pd.Series(M.index, M.index) if k == 'major' else own[k].reindex(M.index)
    for nm, T in dict(proportion=M, enrichment=enr(M, EPS), patient_n=n).items():
        T = T.copy(); T.insert(0, 'lineage', grp); T.index.name = 'state'; w(T, f'{k}_{nm}.tsv')
    r = pd.DataFrame(dict(lineage=grp, reference=M.mean(axis=1), cancers_measured=M.notna().sum(axis=1), true_zero_cancers=(M == 0).sum(axis=1),
                          patient_weighted_reference=D['P'][k][ca.reindex(D['P'][k].index).isin(cols)].mean()))
    r['drawn'] = True if k == 'major' else (k == 'identity') & ~grp.isin(sing)
    w(r, f'{k}_reference.tsv'); w(D['P'][k].assign(cancer=ca).set_index('cancer', append=True), f'{k}_patient_proportion_private.tsv')
# sensitivity: agreement with the drawn enrichment, drawn rows only
def both(q, f): return pd.concat([f(q['major']), f(q['identity']).loc[lambda d: ~d.index.map(own['identity']).isin(sing)]])
base_ = both(D, lambda q: enr(q[0], EPS)); S = []
def cmp(name, E):
    a, b = base_.align(E, join='inner'); m = a.notna() & b.notna(); a, b = a.values[m.values], b.values[m.values]
    st = np.abs(a) >= .5
    S.append(dict(sensitivity=name, cells_compared=len(a), pearson=np.corrcoef(a, b)[0, 1], spearman=pd.Series(a).corr(pd.Series(b), method='spearman'), median_abs_diff=np.median(abs(a-b)), max_abs_diff=abs(a-b).max(),
                  sign_agreement_where_abs_ge_0p5=(np.sign(a[st]) == np.sign(b[st])).mean(), display_clipped_frac=(abs(b) > 2).mean()))
cmp('primary_eps_0.001', base_)
for e in EPSS:
    E = both(D, lambda q: enr(q[0], e)); cmp(f'eps_{e:g}', E); w(E, f'sensitivity_enrichment_eps_{e:g}.tsv')
def pw(q_): return both(dict(major=(D['major'][0], 'major'), identity=(D['identity'][0], 'identity')), lambda q: enr(q[0], EPS, D['P'][q[1]][ca.reindex(D['P'][q[1]].index).isin(cols)].mean().reindex(q[0].index)))
cmp('patient_weighted_reference', pw(0))
for s in list(sets)[1:]:
    E = both(res[s], lambda q: enr(q[0], EPS)); cmp(s, E); w(both(res[s], lambda q: q[0]), f'sensitivity_proportion_{s}.tsv'); w(E, f'sensitivity_enrichment_{s}.tsv'); w(both(res[s], lambda q: q[1]), f'sensitivity_patient_n_{s}.tsv')
pd.DataFrame(S).to_csv(OUT/'sensitivity_summary.tsv', sep='\t', index=False)
# eligibility
u['TME_cells'] = tot; u['included'] = u.exclusion.eq(''); u['TME_denominator_ok'] = u.included & (tot >= MINT)
for g in den: u['n_'+g] = den[g]
w(u, 'sample_eligibility_private.tsv')
i = u[u.included & u.cancer.isin(cols)]
cc = i[i.TME_denominator_ok].groupby('cancer').agg(patients=('patient', 'nunique'), samples=('patient', 'size'), datasets=('source', 'nunique'), TME_cells=('TME_cells', 'sum'), sources=('source', lambda s: ','.join(sorted(set(s)))))
top = i[i.TME_denominator_ok].groupby(['cancer', 'source']).patient.nunique().groupby('cancer').max(); cc['top_dataset_patient_share'] = top/cc.patients
if c == 'atlas': cc['treated_samples'] = i[i.TME_denominator_ok].groupby('cancer').treated.sum(); cc['treatment_unknown_samples'] = i[i.TME_denominator_ok & i.treatment.eq('unknown')].groupby('cancer').size().reindex(cc.index, fill_value=0)
w(cc, 'cancer_counts.tsv')
w(u.groupby(['cancer', 'source', 'exclusion']).agg(samples=('patient', 'size'), patients=('patient', 'nunique')), 'eligibility_summary.tsv')
cov = pd.DataFrame({v: num[v].loc[u.included].sum().groupby(own[v]).sum()/den.loc[u.included].sum() for v in V}); w(cov, 'node_coverage_by_lineage.tsv')
json.dump(rep, open(OUT/'run_summary.json', 'w'), indent=1)
print(json.dumps(rep, indent=1)); print(cc.drop(columns='sources').to_string()); print(pd.DataFrame(S).round(3).to_string()); print(cov.round(3).to_string())
print('missing', D['identity'][0].isna().groupby(own['identity']).max().astype(int).to_string()); print(D['identity'][0].stack().describe([.5,.9,.95,.99]).round(3).to_dict(), D['major'][0].stack().max())
