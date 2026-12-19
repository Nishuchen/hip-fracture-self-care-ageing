"""Paired analysis of the same fitted trajectories. All risk differences per 1000.
Nonlinear contrasts follow within-replicate pooling. No pooling across cohorts.
"""
from pathlib import Path
import json,importlib,subprocess,os
s=importlib.import_module('07_joint')
np,pd=s.np,s.pd
T=Path('outputs/stage8_lancet/tables')
T7=s.OUT
TM=Path('outputs/stage7_mortality/tables')
YRS=dict(share=8,hrs=8,charls=9,elsa=4)
S=list('AFDN'); E=S+['C']; KEY=['cohort','contrast','rep','policy']
ARM=['natural','align','A','B']
def write(df,name):
    assert not df.isna().any().any() and np.isfinite(df.select_dtypes('number')).all().all(),name
    s.save_frame(df,T/(name+'.csv'))
def pooled(d,cols):
    count=d.groupby(KEY,observed=True).size().reset_index(name='m')
    assert count.m.eq(np.where(count.cohort.isin(['share','charls']),5,1)).all()
    assert not d.duplicated(KEY+['imp']).any() and not d.isna().any().any()
    z=d.groupby(KEY)[cols].mean()*1000.
    np.testing.assert_allclose(z[S].sum(axis=1),1000.,atol=1e-9,rtol=0)
    z['C']=z.A+z.F
    return z.sort_index()
def tab(df,**flags):
    out=[]
    for (co,ct),g in df.groupby(level=['cohort','contrast']):
        a=g.droplevel(['cohort','contrast']).sort_index()
        assert list(a.index)==list(range(501)) and np.isfinite(a.values).all()
        rec=dict(cohort=co,contrast=ct,years=YRS[co],n_boot=500,**flags,**a.iloc[0].to_dict())
        for q,k in [(.025,'_lo'),(.975,'_hi')]:rec.update(a.iloc[1:].quantile(q).add_suffix(k).to_dict())
        out.append(rec)
    return pd.DataFrame(out)

def denominators():
    pop=pd.read_csv(T7/'denominators.csv')
    assert len(pop)==8 and not pop.duplicated(['cohort','year']).any()
    np.testing.assert_allclose(pop.Q1,pop.male*pop.p_m_q1+pop.female*pop.p_f_q1,atol=1e-5,rtol=0)
    assert pop.total.eq(pop.male+pop.female).all()
    base=Path('data/00_external_macro')
    countries={'Estonia':'EST','Czech Republic':'CZE','France':'FRA','Austria':'AUT','Belgium':'BEL','Spain':'ESP','Italy':'ITA','Switzerland':'CHE','Netherlands':'NLD','Sweden':'SWE','Slovenia':'SVN','Denmark':'DNK','Germany':'DEU'}
    assert set(pd.read_csv(T7/'share_countries.csv').country)-{'Total'}==set(countries)
    ids={v:'share' for v in countries.values()}|{'CHN':'charls','USA':'hrs'}
    parts=[]
    for z in pd.read_csv(base/'WPP2024_PopulationByAge5GroupSex_Medium.csv',usecols=['ISO3_code','Variant','Time','AgeGrpStart','PopMale','PopFemale'],chunksize=250000,low_memory=False):
        parts.append(z[(z.Variant=='Medium')&z.ISO3_code.isin(ids)&(z.AgeGrpStart>=65)&z.Time.isin([2026,2040])])
    wpp=pd.concat(parts)
    assert len(wpp.groupby(['ISO3_code','Time']))==30 and not wpp.duplicated(['ISO3_code','Time','AgeGrpStart']).any()
    counts=pd.read_csv(T7/'counts.csv').set_index('cohort')
    ons=pd.read_csv(base/'ONS_England_2024based_npp_longformat.csv',usecols=['projection_name','country','sex','age','year','population'])
    ons=ons[(ons.country=='en')&ons.year.isin([2026,2040])&(ons.age>=65)&ons.projection_name.str.contains('Principal',case=False)&ons.population.notna()]
    assert not ons.duplicated(['age','year','sex']).any()
    for row in pop.itertuples():
        if row.cohort=='elsa':
            vals=ons[ons.year==row.year].groupby('sex').population.sum().loc[['M','F']].values
        else:
            vals=wpp[(wpp.Time==row.year)&(wpp.ISO3_code.map(ids)==row.cohort)][['PopMale','PopFemale']].sum().values*1000
        np.testing.assert_allclose(vals,[row.male,row.female],atol=.51,rtol=0)
        np.testing.assert_allclose([row.p_m_q1,row.p_f_q1],counts.loc[row.cohort,['p_m_q1','p_f_q1']],atol=1.e-13,rtol=0)
    gbd=pd.read_csv(base/'IHME_GBD_2021_DISABILITY_WEIGHTS_Y2024M05D13.csv')
    w,lo,hi=gbd.loc[gbd['Health State Name']=='Musculoskeletal problems, lower limbs, severe',['Mean','Lower','Upper']].drop_duplicates().to_numpy().reshape(3)
    spec=json.loads((T7/'weight.json').read_text())
    np.testing.assert_allclose([w,lo,hi],[spec[k] for k in ['mean','lower','upper']],rtol=0,atol=1.e-12)
    k=spec['precision']
    call=f'cat(sprintf("%.16g",qbeta((seq_len(1000)-.5)/1000,{w*k},{(1-w)*k})),sep=" ")'
    dw=np.fromstring(subprocess.check_output([str(s.R),'--vanilla','-e',call],env=os.environ.copy()).decode(),sep=' ')
    assert len(dw)==1000 and abs(dw.mean()-w)<1.e-4
    write(pop,'denominators')
    (T/'weight.json').write_text(json.dumps(spec,indent=2))
    return pop,w,dw

def compute():
    z=pooled(pd.read_csv(T/'states.csv'),S)
    m=pooled(pd.read_csv(TM/'states.csv'),S+['A0','F0','C0'])
    np.testing.assert_allclose(m.A0+m.F0,m.C0,atol=1.e-9,rtol=0)
    pd.testing.assert_frame_equal(m[E],z.loc[m.index,E],atol=1.e-9,rtol=0)
    ref=z.xs('reference',level='policy');nat=z.xs('natural',level='policy')
    delta=nat-ref
    d0=m.xs('natural',level='policy')-m.xs('reference',level='policy')
    mort=delta.join(d0[['A0','F0','C0']])
    for k in 'AFC':
        mort['inc'+k]=mort[k+'0']-mort[k]
    mort['inc_diff']=mort.incA-mort.incF
    mort['t0A']=m.xs('natural',level='policy').A0
    mort['t0F']=m.xs('natural',level='policy').F0
    mort['r0A']=m.xs('reference',level='policy').A0
    mort['r0F']=m.xs('reference',level='policy').F0
    np.testing.assert_allclose(mort.incA+mort.incF,mort.incC,atol=1.e-8,rtol=0)
    write(tab(mort),'death_decomposition')
    wt=mort.xs('wealth',level='contrast',drop_level=False).copy()
    wt['share_pct']=100*wt.incA/wt.incC
    tt=tab(wt)
    check=pd.read_csv(TM/'wealth_decomposition.csv').set_index('cohort').sort_index()
    for k in ['','_lo','_hi']:
        np.testing.assert_allclose(tt['share_pct'+k],check['adl_share_pct'+k],atol=1.e-9,rtol=0)
    write(tt,'wealth_decomposition')
    main=[]; simultaneous=[];rlist=[];bridge=[];allpol={}
    for p in ['reference']+ARM:
        cur=z.xs(p,level='policy')
        rlist.append(tab(cur,policy=p))
        if p=='reference': continue
        target=nat.loc[cur.index];gap=cur-ref.loc[cur.index]
        drop=target-cur
        np.testing.assert_allclose(gap[S].sum(axis=1),0.,atol=1.e-9,rtol=0)
        d=gap.join(drop.add_prefix('drop_'))
        d['diff']=drop.A-drop.F
        d['gain_N']=-drop.N
        main.append(tab(d,policy=p));allpol[p]=d
        if p=='natural':continue
        matrix=d['diff'].unstack(['cohort','contrast']).sort_index()
        assert matrix.shape==(501,8)
        est=matrix.iloc[0];boot=matrix.iloc[1:];sd=boot.std(ddof=1)
        c=((boot-est)/sd).abs().max(axis=1).quantile(.95)
        df=pd.DataFrame(dict(diff=est,sim_lo=est-c*sd,sim_hi=est+c*sd,sd=sd,critical=c,n_boot=500,policy=p))
        simultaneous.append(df.reset_index())
        if p!='align':
            compare=allpol['align'][E]-gap
            compare['diff']=compare.A-compare.F
            bridge.append(tab(compare,policy=p))
    write(pd.concat(rlist,ignore_index=True),'risks_per1000')
    gaps=pd.concat(main,ignore_index=True)
    sims=pd.concat(simultaneous,ignore_index=True)
    old=pd.read_csv(T7/'paired_reductions.csv').sort_values(['cohort','contrast'])
    for x,y in [('diff','excess_drop_pp'),('sim_lo','simultaneous_lo'),('sim_hi','simultaneous_hi')]:
        np.testing.assert_allclose(sims.loc[sims.policy=='align',x],old[y]*10,rtol=0,atol=1e-9)
    write(gaps,'gaps_per1000')
    write(sims,'simultaneous_per1000')
    write(pd.concat(bridge,ignore_index=True),'change_from_matched')
    table=gaps[gaps.policy!='natural'].merge(sims[['cohort','contrast','policy','sim_lo','sim_hi']],on=['cohort','contrast','policy'],validate='one_to_one')
    print(table[['cohort','contrast','policy','drop_A','drop_F','diff','sim_lo','sim_hi','A','F','F_lo','F_hi','D','N','N_lo','N_hi']].round(3).to_string(index=False))
    print(tab(mort)[['cohort','contrast','C','C0','incC','incC_lo','incC_hi','incA','incF']].round(3).to_string(index=False))
    pop,w,dw=denominators()
    rows=[]
    for p in ['align','A','B']:
        for row in pop.itertuples():
            data=allpol[p].loc[(row.cohort,'wealth')].sort_index()
            base=allpol['natural'].loc[(row.cohort,'wealth')].sort_index()
            rec=dict(cohort=row.cohort,year=row.year,policy=p,years=YRS[row.cohort],q1=row.Q1,n_boot=500)
            for k in 'AFC':
                xs={'excess':base[k],'averted':data['drop_'+k],'residual':data[k]}
                np.testing.assert_allclose(xs['excess']-xs['averted'],xs['residual'],atol=1e-10,rtol=0)
                for nm,x in xs.items():
                    label=nm+'_'+k
                    count=x.values*row.Q1/1000
                    rec[label]=count[0]
                    rec[label+'_lo'],rec[label+'_hi']=np.quantile(count[1:],[.025,.975])
                    if k=='C':
                        rec['yld_'+nm]=count[0]*w
                        rec['yld_'+nm+'_lo'],rec['yld_'+nm+'_hi']=np.quantile(np.outer(count[1:],dw),[.025,.975])
            rows.append(rec)
    popmat=pd.DataFrame(rows)
    hist=pd.read_csv(T7/'population.csv').set_index(['cohort','year']).sort_index()
    rerun=popmat[popmat.policy=='align'].set_index(['cohort','year']).sort_index()
    for col in ['excess','averted','residual','yld']:
        for suffix in ['','_lo','_hi']:
            np.testing.assert_allclose(hist[col+suffix],rerun[('yld_averted' if col=='yld' else col+'_C')+suffix],atol=.00001,rtol=0)
    write(popmat,'population')
    print(popmat[popmat.policy!='align'][['cohort','year','policy','q1','excess_C','averted_C','averted_C_lo','averted_C_hi','residual_C','yld_averted']].round(1).to_string(index=False))
if __name__=='__main__':compute()
