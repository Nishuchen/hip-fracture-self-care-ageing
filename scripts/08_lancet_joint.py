"""Two re-specified interval-start profiles within the unchanged Stage 7 models.
Run from the project root. No individual-level records leave the R/Python pipe or RAM.
"""
import importlib
s=importlib.import_module("07_joint")
np,pd=s.np,s.pd
from pathlib import Path
import hashlib,json,sys,time,platform,argparse,os
from concurrent.futures import ProcessPoolExecutor,as_completed

OUT=Path("outputs/stage8_lancet/tables")
BASE=Path("outputs/checkpoints/stage8_lancet")
POLICY=Path("config/stage8_lancet.md")
N,NB,B=100000,10000,500
COLUMNS=['cohort','imp','rep','contrast','policy','A','F','D','N']
PROFILE=['cohort','imp','contrast','policy','start','fall','mobility','symptoms','activity']
TASKS=[(c,i) for c in s.COHORTS for i in range(1,int(s.META.loc[s.META.cohort==c,'n_imp'].iloc[0])+1)]

def fingerprint():
    sig=s.fingerprint()
    assert sig==json.loads((s.OUT/'run.json').read_text())['key'].split('_')[0]
    return sig+'_'+hashlib.sha256(Path(__file__).read_bytes()+POLICY.read_bytes()).hexdigest()[:16]

def donor(z,w,ref,k):
    """Marginalise over donor mobility. Keep each joint profile intact."""
    good=(z.k==k)&(z.first+z.died==0)&z.strata[ref][z.idx]&(w[z.idx]>0)
    ids=z.idx[good]
    profile=(z.active[good]@(1<<np.arange(z.m))).astype(int)&~2
    counts=np.bincount((z.ab[ids]<<z.m)+profile,weights=w[ids],
                       minlength=4*(1<<z.m)).reshape(4,-1)
    assert counts.sum(axis=1).min()>0 and not counts[:,[i for i in range(1<<z.m) if i&2]].any()
    return counts.cumsum(axis=1)/counts.sum(axis=1)[:,None]

def simulate(z,beta,rep,n,trace=False):
    w=s.weights(z,rep)
    static,coef=s.curves(z,beta)
    rng=np.random.default_rng([s.SEED,s.COHORTS.index(z.co),rep,1])
    idx=np.searchsorted(np.cumsum(w),(np.arange(n)+rng.random())*(w.sum()/n),side='right')
    m,K=z.m,z.K
    assert z.act==['fall_prev','mob_lim','depress_bin']+([] if z.co=='charls' else ['mvpa'])
    powers=1<<np.arange(m)
    flags=((np.arange(1<<m)[:,None]&powers)>0).astype(float)
    prev=flags@coef[:m]; current=flags@coef[m:]
    assert not current[:,m:].any() and not current[:,0].any()
    # Same random numbers for start profiles, mobility and falls as in Stage 7.
    U=rng.random((K,n,m)); V=rng.random((K,n))
    lin=static[:,idx,:]
    seed=(z.active[z.rows[idx]]@powers).astype(int)
    out=[]; diagnostics=[]
    def sim(ct,rows,ref,policy):
        nr=len(rows); surv=np.ones(nr)
        a=np.zeros(nr); f=np.zeros(nr); d=np.zeros(nr)
        bands=z.ab[idx[rows]]
        # lp, if present, is computed at the preceding start. It predicts
        # the conditional distribution of this new profile among survivors.
        for k in range(K):
            if policy=='A':
                cdf=donor(z,w,ref,k)[bands]
                profile=(V[k,rows,None]>=cdf).sum(axis=1)
                assert not (profile&2).any() and profile.max()<1<<m
                fall=profile&1
            elif policy=='B':
                if k==0:
                    fall=(seed[rows]&1)*(V[0,rows]<.75)
                else:
                    fall=(U[k-1,rows,0]<.75*s.sigmoid(lp[:,0])).astype(int)
                profile=fall+(8 if m==4 else 0)
            else: raise ValueError(policy)
            if k==0:
                mob_bit=seed[rows]&2
            else:
                # Stage 7 order: new falls precede new mobility, conditional on
                # the whole preceding start. Neither the donor nor a target sets mobility.
                prob=s.sigmoid(lp[:,1]+current[fall,1])
                mob_bit=2*(U[k-1,rows,1]<prob)
            state=profile|mob_bit
            if trace:
                av=(surv@flags[state]/surv.sum()).tolist()
                diagnostics.append([z.co,z.imp,ct,policy,k,*av]+([''] if m==3 else []))
            lp=lin[k,rows]+prev[state]
            pd_,py,q=s.sigmoid(lp[:,m:]).T
            mass=surv*(1.-pd_)*py
            d+=surv*pd_; a+=mass*(1.-q); f+=mass*q
            surv=surv*(1.-pd_)*(1.-py)
        vec=np.array([a,f,d,surv])
        assert vec.min()>=0 and np.abs(vec.sum(axis=0)-1.).max()<2e-12
        out.append([z.co,z.imp,rep,ct,policy,*vec.mean(axis=1)])
    for ct,target,ref in [('sex','female','male'),('wealth','Q1','Q4')]:
        rows=np.flatnonzero(z.strata[target][idx])
        for arm in ['A','B']: sim(ct,rows,ref,arm)
    return out,diagnostics

def job(co,i,folder,lo,hi):
    part=folder/f'{co}_{i}'
    z=s.panel(co,i)
    b0=s.fit(z,s.weights(z,0))
    original=pd.read_csv(s.OUT/'states.csv',float_precision='round_trip')
    original=original[(original.cohort==co)&(original.imp==i)].set_index(['rep','contrast','policy']).sort_index()
    for rep in range(lo,hi+1):
        fn=part/f'{rep:04d}.csv'
        if fn.exists() and (rep or (part/'calibration.csv').is_file()): continue
        n=NB if rep else N
        beta=s.fit(z,s.weights(z,rep),b0) if rep else b0
        legacy,cal=s.estimate(z,beta,rep,n)
        # Replay matching and natural histories with the fitted coefficients used below.
        check=np.asarray([original.loc[(rep,j[3],j[4]),['A','F','D','N','C0']].to_numpy(float) for j in legacy])
        discrepancy=np.max(abs(check-np.array([j[-5:] for j in legacy])))
        if discrepancy>2.e-12: raise ValueError((co,i,rep,discrepancy))
        new,profiles=simulate(z,beta,rep,n,not rep)
        s.write_csv(fn,new,COLUMNS)
        if not rep:
            s.write_csv(part/'profiles.csv',profiles,PROFILE)
            s.write_csv(part/'calibration.csv',cal,s.CAL)
        if rep==lo or rep%50==0 or rep==hi: print(f'{co} {i} draw {rep} replay max error {discrepancy:.2g}',flush=True)
    return (co,i,hi)

def collect(folder,end):
    parts=[folder/f'{c}_{i}' for c,i in TASKS]
    cal=pd.concat([pd.read_csv(p/'calibration.csv') for p in parts],ignore_index=True)
    prev=pd.read_csv(s.OUT/'calibration.csv')
    pd.testing.assert_frame_equal(cal,prev,atol=2.e-11,rtol=0)
    assert cal.error_pp.abs().max()<2
    s.save_frame(cal,OUT/'calibration.csv')
    profiles=pd.concat([pd.read_csv(p/'profiles.csv') for p in parts],ignore_index=True)
    assert profiles.activity.isna().eq(profiles.cohort.eq('charls')).all()
    s.save_frame(profiles,OUT/'profiles.csv')
    import io
    buf=io.StringIO();buf.write(','.join(COLUMNS)+'\n')
    for p in parts:
        for r in range(end+1):
            lines=(p/f'{r:04d}.csv').read_text().splitlines(keepends=True)
            assert len(lines)==5
            buf.writelines(lines[1:])
    buf.seek(0)
    new=pd.read_csv(buf)
    mort=pd.read_csv('outputs/stage7_mortality/tables/states.csv')
    old=pd.read_csv(s.OUT/'states.csv')
    pd.testing.assert_frame_equal(mort[old.columns],old,atol=2.e-12,rtol=0)
    assert len(old)==(B+1)*8*len(TASKS)
    base=old.loc[old.rep<=end,COLUMNS].copy()
    allr=pd.concat([base,new],ignore_index=True)
    assert len(allr)==(end+1)*12*len(TASKS)
    assert not allr.duplicated(COLUMNS[:5]).any() and not allr.isna().any().any()
    assert np.abs(allr[list('AFDN')].sum(axis=1)-1.).max()<2e-12
    s.save_frame(allr,OUT/('states.csv' if end==B else 'point_states.csv'))
    print('Max calibration',cal.error_pp.abs().max(),'pp. State vectors',len(allr),flush=True)
    z=allr[allr.rep.eq(0)&allr.contrast.ne('intersection')].groupby(['cohort','contrast','policy'])[list('AFDN')].mean()*1000
    print((z-z.xs('reference',level='policy')).round(2).to_string(),flush=True)

def run():
    if not __debug__:raise RuntimeError('Enable assertions')
    p=argparse.ArgumentParser()
    p.add_argument('--workers',type=int,default=14)
    p.add_argument('--chunk',type=int,default=100)
    p.add_argument('--point-only',action='store_true')
    a=p.parse_args()
    t=time.monotonic()
    OUT.mkdir(parents=True,exist_ok=True)
    key=fingerprint()
    folder=BASE/key
    print('Start',key,flush=True)
    def work(tasks):
        if not tasks:return
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            for f in as_completed([pool.submit(job,c,i,folder,l,h) for c,i,l,h in tasks]):f.result()
    work([(c,i,0,0) for c,i in TASKS if not (folder/f'{c}_{i}/calibration.csv').exists()])
    collect(folder,0)
    if a.point_only:return
    blocks=[]
    for lo in range(1,B+1,a.chunk):
        hi=min(lo+a.chunk-1,B)
        for c,i in TASKS:
            if any(not (folder/f'{c}_{i}'/f'{j:04d}.csv').is_file() for j in range(lo,hi+1)):
                blocks.append((c,i,lo,hi))
    work(sorted(blocks,key=lambda t: ['share','hrs','charls','elsa'].index(t[0])))
    collect(folder,B)
    meta=dict(key=key,seed=s.SEED,draws=B,point_n=N,bootstrap_n=NB,seconds=time.monotonic()-t,arguments=vars(a),
              python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
              checked_legacy_vectors=(B+1)*8*len(TASKS),replay_tolerance=2.e-12)
    (OUT/'run.json').write_text(json.dumps(meta,indent=2))
    print('Complete',meta,flush=True)
if __name__=='__main__':run()
