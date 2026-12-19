"""Paired contrasts for interval-start estimates; only aggregate probabilities."""
from pathlib import Path
import numpy as np
import pandas as pd
T=Path('outputs/stage7/tables')
S=list('AFDN')
raw=pd.read_csv(T/'states.csv')
keys=['cohort','contrast','rep']
assert len(raw)==501*12*8 and not raw.duplicated(keys+['imp','policy']).any()
assert raw[S+['C0']].min().min()>=0 and raw[S+['C0']].max().max()<=1
np.testing.assert_allclose(raw[S].sum(axis=1),1.,atol=2.e-12,rtol=0)
for c,g in raw.groupby('cohort'):
    assert (g.groupby(keys+['policy']).size()==(5 if c in ('share','charls') else 1)).all()
z=raw.groupby(keys+['policy','lambda'],as_index=False)[S+['C0']].mean()
z[(z.rep==0)&(z.contrast!='intersection')].drop(columns=['rep','C0']).to_csv(T/'state_risks.csv',index=False)
def rows(key):return z.loc[z.policy==key].set_index(keys).sort_index()[S+['C0']]*100
def save(df,name):
    assert not df.isna().any().any()
    df.to_csv(T/(name+'.csv'),index=False)
def tab(df):
    parts=[]
    for (co,ct),g in df.groupby(level=[0,1]):
        g=g.droplevel([0,1]).sort_index()
        assert list(g.index)==list(range(501)) and np.isfinite(g).all().all()
        row=dict(cohort=co,contrast=ct,n_boot=500,**g.loc[0].to_dict())
        for quant,suffix in [(.025,'_lo'),(.975,'_hi')]:
            row.update(g.iloc[1:].quantile(quant).add_suffix(suffix).to_dict())
        parts.append(row)
    return pd.DataFrame(parts)
a,b,r=[rows(k) for k in ('natural','reference','align')]
ct,cr=a.A+a.F,b.A+b.F
h=pd.DataFrame(dict(target=ct,reference=cr,natural=ct-cr,direct=a.C0-b.C0,
                    masked=(a.C0-b.C0)-(ct-cr),death=a.D-b.D,rr=ct/cr,
                    direct_target=a.C0,direct_reference=b.C0))
save(tab(h),'mortality')
a=a.loc[r.index,S]; b=b.loc[r.index,S];r=r[S]
def contrast(t):
    d=(t-b).add_prefix('d')
    d['C']=d.dA+d.dF
    np.testing.assert_allclose(d.C+d.dD+d.dN,0.,atol=2e-10)
    return d
nat,after=contrast(a),contrast(r)
np.testing.assert_allclose(nat.C,h.loc[nat.index].natural,atol=2e-10)
parts=[]
for flag,cur in enumerate([nat,after]):
    d=cur.join((nat-cur).add_prefix('drop_'))
    d['A_minus_F_reduction']=d.drop_dA-d.drop_dF
    parts.append(tab(d).assign(policy='align',**{'lambda':flag}))
core=pd.concat(parts)
save(core,'core')
diff=d.A_minus_F_reduction.unstack([0,1]).sort_index()
assert diff.shape==(501,8)
est,boot=diff.loc[0],diff.loc[1:]
se=boot.std(ddof=1)
crit=((boot-est)/se).abs().max(axis=1).quantile(.95)
paired=pd.DataFrame(dict(excess_drop_pp=est,simultaneous_lo=est-crit*se,
                         simultaneous_hi=est+crit*se,critical_95=crit,n_boot=500))
paired=paired.join(parts[1].set_index(['cohort','contrast'])[
  ['drop_dA','drop_dF','A_minus_F_reduction_lo','A_minus_F_reduction_hi']])
np.testing.assert_allclose(paired.drop_dA-paired.drop_dF,paired.excess_drop_pp)
save(paired.reset_index(),'paired_reductions')
print(paired.round(3).to_string())
print(parts[1][['cohort','contrast','dA','dF','C','dD','dN','dN_lo','dN_hi']].round(3).to_string(index=False))
