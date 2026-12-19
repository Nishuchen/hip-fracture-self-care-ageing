"""Closed-population scenarios conditional on projected Q1 denominators.
Only Python Stage 7 paired state probabilities enter the event model.
R supplies deterministic beta quantiles, never risk estimates.
"""
import importlib, subprocess, json, os
s=importlib.import_module('07_joint')
import pandas as pd
import numpy as np
from pathlib import Path
out=Path("outputs/stage7/tables")
out.mkdir(parents=True,exist_ok=True)
gbd=Path("data/00_external_macro/IHME_GBD_2021_DISABILITY_WEIGHTS_Y2024M05D13.csv")
pop=pd.read_csv('outputs/tables/stage3_8_A1_population_inputs.csv')
assert len(pop)==8 and not pop.duplicated(['year','cohort']).any()
np.testing.assert_allclose(pop.Q1,pop.male*pop.p_m_q1+pop.female*pop.p_f_q1,atol=.01,rtol=0)
# Identical 13-country frame for the projection and for the event model.
countries=set(pd.read_csv(out/'share_countries.csv').country)-{'Total'}
iso={'Estonia':'EST','Czech Republic':'CZE','France':'FRA','Austria':'AUT','Belgium':'BEL',
'Spain':'ESP','Italy':'ITA','Switzerland':'CHE','Netherlands':'NLD','Sweden':'SWE',
'Slovenia':'SVN','Denmark':'DNK','Germany':'DEU'}
assert countries==set(iso)
keys=['ISO3_code','Time','AgeGrpStart','PopMale','PopFemale']
wpp=pd.concat([b.loc[b.Time.isin([2026,2040])&b.ISO3_code.isin(list(iso.values()))&(b.AgeGrpStart>=65)]
    for b in pd.read_csv('data/00_external_macro/WPP2024_PopulationByAge5GroupSex_Medium.csv',
                          usecols=keys,chunksize=100000,low_memory=False)])
assert len(wpp.groupby(['ISO3_code','Time']))==26 and not wpp.duplicated(keys[:3]).any()
tot=wpp.groupby('Time')[['PopMale','PopFemale']].sum()*1000
counts=pd.read_csv(out/'counts.csv').set_index('cohort')
for ix,p in pop.iterrows():
    if p.cohort=='share':pop.loc[ix,['male','female']]=tot.loc[p.year].round().values
    for sex in ['m','f']:
        col='p_'+sex+'_q1'
        pop.loc[ix,col]=counts.loc[p.cohort,col]
pop['Q1']=pop.male*pop.p_m_q1+pop.female*pop.p_f_q1
pop['total']=pop.male+pop.female
s.save_frame(pop[['cohort','year','total','male','female','p_m_q1','p_f_q1','Q1']],out/'denominators.csv')
g=pd.read_csv(gbd)
w,lo,hi=g.loc[g['Health State Name']=='Musculoskeletal problems, lower limbs, severe',['Mean','Lower','Upper']].drop_duplicates().to_numpy().reshape(3)
params=f'w={w};lo={lo};hi={hi};'
calc="""f=function(k)qbeta(c(.025,.975),w*k,(1-w)*k)
k=optimize(function(z)sum((f(z)-c(lo,hi))^2),c(1,1e4))$minimum
stopifnot(max(abs(f(k)-c(lo,hi)))<.005)
cat(sprintf("%.16g",c(k,f(k),qbeta((seq_len(1000)-.5)/1000,w*k,(1-w)*k))),sep=" ")"""
v=np.fromstring(subprocess.check_output([str(s.R),'--vanilla','-e',params+calc.replace('\n',';')],env=os.environ.copy()).decode(),sep=' ')
assert len(v)==1003 and np.isfinite(v).all()
dw=v[3:]
(out/'weight.json').write_text(json.dumps(dict(mean=w,lower=lo,upper=hi,precision=v[0],fitted_limits=v[1:3].tolist(),n_nodes=len(dw)),indent=2))
df=pd.read_csv(s.OUT/'states.csv')
sel=df.loc[(df.contrast=='wealth')&((df.policy.isin(['natural','reference']))|((df.policy=='align')&(df['lambda']==1)))].copy()
assert not sel.duplicated(['cohort','rep','imp','policy']).any()
assert np.allclose(sel[list('AFDN')].sum(axis=1),1.,atol=2e-12,rtol=0)
core=pd.read_csv(s.OUT/'core.csv').query('contrast=="wealth"')
rows=[]
for c,b in sel.groupby('cohort'):
    assert (b.groupby(['rep','policy']).size()==(5 if c in ('share','charls') else 1)).all()
    t=b.groupby(['rep','policy'])[['A','F']].mean().sum(axis=1).unstack().sort_index()
    assert list(t.index)==list(range(501)) and not t.isna().any().any()
    gaps=dict(excess=t.natural-t.reference,averted=t.natural-t['align'],residual=t['align']-t.reference)
    np.testing.assert_allclose(gaps['excess']-gaps['averted'],gaps['residual'],atol=1.e-13,rtol=0)
    d=core[core.cohort==c].set_index('lambda')
    for p in pop[pop.cohort==c].itertuples():
        r=dict(cohort=c,year=p.year,population_base=p.Q1,window_years={'elsa':4,'charls':9}.get(c,8),
               risk_years={'elsa':4,'charls':9}.get(c,8),n_boot=len(t)-1)
        for key,x in gaps.items():
            est=np.r_[x.loc[0],np.quantile(x.loc[1:],[.025,.975])]
            j,metric=dict(excess=(0,'C'),averted=(1,'drop_C'),residual=(1,'C'))[key]
            np.testing.assert_allclose(est*100,d.loc[j,[metric+f for f in ('','_lo','_hi')]].to_numpy(float),atol=1.e-9,rtol=0)
            for suffix,y in zip(('','_lo','_hi'),est):
                r[key+suffix]=p.Q1*y
        r['yld']=r['averted']*w
        r['yld_lo'],r['yld_hi']=np.quantile(np.outer(gaps['averted'].loc[1:]*p.Q1,dw),[.025,.975])
        rows.append(r)
a=pd.DataFrame(rows)
assert len(a)==8 and np.isfinite(a.drop(columns='cohort')).all().all()
s.save_frame(a,out/'population.csv')
print(a[['cohort','year']].join((a.loc[:,'excess':]/1000).round(1)).to_string(index=False))
