"""Targeted first-event g-computation. Run from ortho-tte-engine.
The R child streams a checked panel directly into RAM. No individual exports.
All strategies and all completed datasets use the same sampled units per draw.
"""
import os
for t in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[t]="1"
import sys, csv, io, time, json, hashlib, subprocess, argparse, platform
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np
import pandas as pd
from types import SimpleNamespace as NS

OUT=Path('outputs/stage7/tables')
BASE=Path('outputs/checkpoints/stage7')
R=os.environ.get('RSCRIPT', 'Rscript')
SEED=20261219
# Same time and group terms as the calibrated Stage 3 models
META=pd.read_csv('outputs/audit_logs/stage2_cdm_audit.csv').merge(pd.read_csv('outputs/tables/stage3_step30_cross_summary.csv'),on='cohort',suffixes=('','_fit'))
COHORTS=('hrs','share','charls','elsa')

LABELS=['A','F','D','N']
def sigmoid(x):
    return 1/(1+np.exp(-np.clip(x,-40,40)))

def logit(X,y,w,start=None,penalty=.01):
    # L2-stabilised maximum likelihood, with unpenalised intercept. Exact
    # case frequencies, not weights for the number of simulated subjects.
    p=X.shape[1]
    pen=np.full(p,penalty);pen[0]=0
    if start is None:
        b=np.zeros(p)
        f=(w@y+.5)/(w.sum()+1)
        b[0]=np.log(f/(1-f))
    else:
        b=start.copy()
    eta=X@b
    for i in range(50):
        mu=sigmoid(eta)
        g=X.T@(w*(y-mu))-pen*b
        if np.abs(g).max()<1e-6:return b
        Z=X*np.sqrt(w*mu*(1-mu))[:,None]
        H=Z.T@Z
        H.flat[::p+1]+=pen
        delta=np.linalg.solve(H,g)
        if not np.all(np.isfinite(delta)):raise RuntimeError("invalid Newton step")
        if g@delta < 1e-7:return b
        shift=X@delta
        # Backtrack on instability (rare levels and separation).
        scale=1.
        if np.max(np.abs(shift))>2.5:
            loss=w@(np.logaddexp(0.,eta)-eta*y)+.5*(pen*b@b)
            while scale>1/2048:
                nxt=b+scale*delta
                e=eta+scale*shift
                if w@(np.logaddexp(0.,e)-e*y)+.5*(pen*nxt@nxt)<=loss+1e-7:break
                scale*=.5
        b+=scale*delta
        eta+=scale*shift
    raise RuntimeError('non-convergence')

def panel(co,imp):
    info=META[META.cohort==co].iloc[0]
    assert info.qc_pass and info.passed
    cmd=[str(R),'--vanilla','scripts/07_input.R',co,str(imp)]
    r=subprocess.run(cmd,capture_output=True,env={**os.environ,'S7_PARENT':'joint'})
    if r.returncode or b"Warning" in r.stderr:raise RuntimeError(r.stderr.decode(errors="replace"))
    tab=pd.read_csv(io.BytesIO(r.stdout))
    act=info.active_nodes.split(';')
    k=tab.k.to_numpy(int)
    rows=np.where(k==0)[0]
    ind=np.cumsum(k==0)-1
    K=k.max()
    assert K==info.max_k
    if co=="share":
        meta=pd.read_csv("outputs/tables/stage3_7_share_country_counts.csv")
        assert len(rows)==meta.loc[~meta.country_code.isin([29,32,33]),"n"].sum()
    else:assert len(rows)==info.n_ids and len(tab)*info.n_imp==info.n_rows
    assert act==["fall_prev","mob_lim","depress_bin"]+([] if co=="charls" else ["mvpa"])
    active=tab[act].to_numpy(float)
    assert np.isin(active,[0,1]).all()
    b=tab.iloc[rows]
    sx=b.sx.to_numpy(int); wq=b.wq.to_numpy(int); ab=b.ab.to_numpy(int)
    cl=b.cluster.to_numpy(int)
    assert np.all((sx>=1)&(sx<=2)) and np.all((wq>=1)&(wq<=4))
    X=b.filter(regex='^X').to_numpy(float)
    # Last allowed refinement after Q1 depression in SHARE, wave index 3,
    # crossed 2 pp under the round-2 spline model. Same for every imputation.
    rlevel=3 if co=='share' else int(info.model_round_final)
    # A full group x wave factor spans the stage-3 three-way interaction.
    # Store design values for prediction without constructing large simulated panels.
    group=(sx-1)*4+wq-1
    G=np.eye(8)[group,1:]
    add=np.c_[sx-1,np.eye(4)[wq-1,1:]]
    static=np.c_[np.ones(len(b)),X,G if rlevel>=1 else add]
    qstatic=np.c_[np.ones(len(b)),X,add]
    dynamic=np.eye(K)[np.maximum(0,k-1),1:]
    interaction=np.eye(8)[group[ind]] if rlevel>=3 else np.ones((len(ind),1))
    time_terms=(dynamic[:,:,None]*interaction[:,None,:]).reshape(len(k),-1)
    mask=k>0
    lag=active[np.flatnonzero(mask)-1]
    assert np.all(k[np.flatnonzero(mask)-1]==k[mask]-1) and np.all(ind[np.flatnonzero(mask)-1]==ind[mask])
    first=tab.y_comp.to_numpy(float)
    died=tab.d_death.to_numpy(float)
    fx=tab.y_hipfx.to_numpy(float)
    assert np.all(fx<=first) and np.all(first+died<=1)
    Xtrain=np.ascontiguousarray(np.c_[static[ind[mask]],time_terms[mask],lag,active[mask]])
    Qtrain=np.ascontiguousarray(np.c_[qstatic[ind[first==1]],dynamic[first==1],lag[first[mask]==1]])
    # Optional prior-state design cross-check, no id export.
    return NS(co=co,imp=imp,act=act,m=len(act),K=K,sx=sx,wq=wq,ab=ab,cl=cl,
              group=group,static=static,qstatic=qstatic,rlevel=rlevel,idx=ind,k=k,active=active,rows=rows,
              first=first,fx=fx,died=died,ipcw=tab.ipcw.to_numpy(float),
              X=Xtrain,Q=Qtrain,follow=ind[mask],ac=active[mask],y=first[mask],d=died[mask],
              strata={'overall':np.ones(len(b),bool),'female':sx==2,'male':sx==1,'Q1':wq==1,'Q4':wq==4})

def weights(z,rep):
    if rep==0:return np.ones(len(z.rows))
    rng=np.random.default_rng([SEED,COHORTS.index(z.co),rep,0])
    n=z.cl.max()+1
    return np.bincount(rng.integers(0,n,n),minlength=n)[z.cl].astype(float)

def fit(z,w,init=None):
    """Waves are ends of observation intervals. X ends with [start, end].
    End-of-interval measures are responses only, never event predictors."""
    p=z.X.shape[1]; m=z.m
    bs=np.zeros((p,m+2))
    ww=w[z.follow]
    for j in range(m+2):
        # transition exclusively in people with no event at the end of the interval
        if j<m:
            use=(z.d+z.y==0)&(ww>0)
            num=p-m+j
            yy=z.ac[:,j]
        else:
            use=(ww>0)&((j==m)|(z.d==0))
            num=p-m
            yy=z.d if j==m else z.y
        bs[:num,j]=logit(np.ascontiguousarray(z.X[use,:num]),yy[use],ww[use],
                         None if init is None else init[0][:num,j])
    assert not bs[-m:,m:].any()
    q=logit(z.Q,z.fx[z.first==1],ww[z.y==1],None if init is None else init[1],penalty=1.)
    return bs,q

def curves(z,beta):
    bs,q=beta
    u=z.static.shape[1]; v=z.qstatic.shape[1]
    lin=np.c_[z.static@bs[:u],z.qstatic@q[:v]]
    static=[lin.copy() for _ in range(z.K)]
    for k in range(1,z.K):
        col=u+((k-1)*8+z.group if z.rlevel>=3 else k-1)
        static[k][:,:-1]+=bs[col]
        static[k][:,-1]+=q[v+k-1]
    return np.array(static),np.c_[bs[-2*z.m:],np.r_[q[-z.m:],np.zeros(z.m)]]


def ref_cdf(z,w,ref,k):
    # Empirical joint probabilities of profiles at an event-free interview.
    # At baseline the fall indicator is matched as well as being preserved.
    sel=(z.k==k)&(z.first+z.died==0)&ref[z.idx]&(w[z.idx]>0)
    ac=z.active[sel].astype(int)
    prof=ac@(1<<np.arange(z.m))
    band=z.ab[z.idx[sel]]
    key=ac[:,1]*2+(ac[:,0] if not k else 0)
    probs=np.bincount((band*4+key)*(2**z.m)+prof,weights=w[z.idx[sel]],
                       minlength=16*2**z.m).reshape(4,4,-1)
    # Empty cells only: relax mobility, then age. Entry falls remain fixed.
    for b in range(4):
        for t in ([0,1,2,3] if not k else [0,2]):
            if probs[b,t].sum():continue
            same=(ac[:,0]==(t%2)) if not k else np.ones(len(ac),bool)
            keep=same&(band==b)
            if not keep.any():keep=same
            if not keep.any():keep=np.ones(len(ac),bool)
            probs[b,t]=np.bincount(prof[keep],weights=w[z.idx[sel]][keep],minlength=2**z.m)
    cdf=probs.cumsum(axis=-1)
    return cdf/np.maximum(cdf[:,:,-1:],1.)

def observed(z):
    values={}
    for nm,flag in z.strata.items():
        survive=1.; ad=fr=dd=0.
        for k in range(z.K+1):
            ib=flag[z.idx]&(z.k==k)
            w=z.ipcw[ib];w=w/w.sum()
            h=w @ z.died[ib]; a=w@(z.first[ib]-z.fx[ib]); f=w @ z.fx[ib]
            ad+=survive*a;fr+=survive*f;dd+=survive*h
            survive*=1-h-a-f
            wn=w*(1-z.first[ib]-z.died[ib]); wn/=wn.sum()
            values[nm,k]=np.r_[wn @ z.active[ib],h,ad,fr,ad+fr,dd,survive]
    return values

def estimate(z,beta,rep,n):
    w=weights(z,rep)
    static,coef=curves(z,beta)
    rng=np.random.default_rng([SEED,COHORTS.index(z.co),rep,1])
    idx=np.searchsorted(np.cumsum(w),(np.arange(n)+rng.random())*(w.sum()/n),side='right')
    assert idx.max()<len(w)
    m=z.m; K=z.K
    powers=(1<<np.arange(m))
    flags=((np.arange(2**m)[:,None]&powers)>0).astype(float)
    prev_fx=flags@coef[:m]; cur_fx=flags@coef[m:]
    assert not cur_fx[:,m:].any()
    U=rng.random((K,n,m)); V=rng.random((K,n))
    eb=np.log(U)-np.log1p(-U)
    lin=static[:,idx,:]
    cal=[];out=[]
    masks={k:v[idx] for k,v in z.strata.items()}
    masks['FQ1']=masks['female']&masks['Q1']
    masks['MQ4']=masks['male']&masks['Q4']
    stats=observed(z) if rep==0 else {}
    seed_state=(z.active[z.rows[idx]]@powers).astype(int)
    def sim(row,ref=None):
        nr=len(row)
        a=np.zeros(nr);f=np.zeros(nr);death=np.zeros(nr);alive=np.ones(nr)
        no_death=np.ones(nr)
        state=seed_state[row]
        def calibrate(k,h,prior):
            if rep or ref is not None:return
            for name in z.strata:
                flag=masks[name]
                mu=alive[flag]@flags[state[flag]]/alive[flag].sum()
                pred=np.r_[mu,prior[flag]@h[flag]/prior[flag].sum(),a[flag].mean(),f[flag].mean(),
                           (a[flag]+f[flag]).mean(),death[flag].mean(),alive[flag].mean()]
                for key,x,y in zip(z.act+['d_death','A','F','C','D','N'],stats[name,k],pred):
                    cal.append([z.co,z.imp,name,k,key,x,y,100*(y-x)])
        calibrate(0,np.zeros(nr),alive)
        for k in range(K):
            if ref is not None:
                key=(state&2)+((state&1) if not k else 0)
                cdf=ref_cdf(z,w,z.strata[ref],k)[z.ab[idx[row]],key]
                draw=(V[k,row,None]>=cdf).sum(axis=1)
                change=(2**m-1) & ~(2 if k else 3)
                state=(state&~change)|(draw&change)
                if not k:assert np.array_equal(state&1,seed_state[row]&1)
            # Start state determines the next interval; no measure from its end enters.
            lp=lin[k,row]+prev_fx[state]
            pd_,py,q=sigmoid(lp[:,m:]).T
            prior=alive
            inc=prior*(1.-pd_)*py
            death+=prior*pd_
            a+=inc*(1.-q);f+=inc*q
            alive=prior*(1.-pd_)*(1.-py)
            no_death=no_death*(1.-py)
            # Integrated g-formula: updated profiles carry only event-free mass.
            if k<K-1 or (not rep and ref is None):
                state=np.zeros(nr,int)
                for j in range(m):
                    state+=(eb[k,row,j]<lp[:,j]+cur_fx[state,j])*powers[j]
                calibrate(k+1,pd_,prior)
        result=np.array([a,f,death,alive,1-no_death])
        if result.min()<-1e-10 or not np.allclose(result[:4].sum(axis=0),1.,atol=1e-12,rtol=0):
            raise ValueError('probability simplex violation')
        return result
    natural=sim(np.arange(n))
    for ct,targ,ref in [('sex','female','male'),('wealth','Q1','Q4'),('intersection','FQ1','MQ4')]:
        for key,mask in [('natural',targ),('reference',ref)]:
            out.append([z.co,z.imp,rep,ct,key,0.,*natural[:,masks[mask]].mean(axis=1)])
        if ct!='intersection':
            vals=sim(np.flatnonzero(masks[targ]),ref).mean(axis=1)
            out.append([z.co,z.imp,rep,ct,'align',1.,*vals])
    return out,cal

def write_csv(p,rows,header):
    p.parent.mkdir(exist_ok=True,parents=True)
    tmp=p.with_suffix(".part"+str(os.getpid()))
    with tmp.open('w',encoding='utf-8',newline='') as fh:
        writer=csv.writer(fh);writer.writerow(header);writer.writerows(rows)
    tmp.replace(p)

FIELDS=['cohort','imp','rep','contrast','policy','lambda',*LABELS,'C0']
CAL=['cohort','imp','group','wave','variable','ipcw','predicted','error_pp']
def fingerprint():
    files=[Path(__file__),Path('scripts/07_input.R'),Path('scripts/07_share.R'),Path('config/stage7.md'),Path('R/stage5_adl.R'),Path('R/engine_stage2.R'),
           Path('R/qc_assertions.R'),Path('config/protocol_route2.yaml'),Path('outputs/tables/stage3_step30_cross_summary.csv')]
    files+=list(Path('data/02_cdm_person_period').glob('*_pp.rds'))
    return hashlib.sha256(b''.join(f.read_bytes() for f in sorted(files))).hexdigest()[:16]

def save_frame(df,path):
    tmp=path.with_suffix('.tmp')
    df.to_csv(tmp,index=False)
    tmp.replace(path)

def job(co,imp,key,n,nb,start,end):
    t=time.monotonic()
    root=BASE/key
    z=panel(co,imp)
    beta=fit(z,weights(z,0))
    prefix=co+'_'+str(imp)
    folder=root/prefix
    t0=time.monotonic()
    for rep in range(start,end+1):
        path=folder/f'{rep:04d}.csv'
        if path.exists() and (rep>0 or (folder/'cal.csv').exists()):continue
        tb=time.monotonic()
        b=fit(z,weights(z,rep),beta) if rep else beta
        tf=time.monotonic()
        out,cal=estimate(z,b,rep,nb if rep else n)
        write_csv(path,out,FIELDS)
        if not rep:
            def rate(sx):return float((z.wq[z.sx==sx]==1).mean())
            write_csv(folder/'n.csv',[[co,imp,len(z.rows),int(z.y.sum()),int(z.y.sum()-z.fx.sum()),int(z.fx.sum()),int(z.d.sum()),rate(1),rate(2)]],['cohort','imp','n','events','A','F','D','p_m_q1','p_f_q1'])
            write_csv(folder/'cal.csv',cal,CAL)
        if rep in [0,start,end] or rep%25==0:
            print(f'{prefix} draw {rep} setup={t0-t:.2f}s refit={tf-tb:.2f}s MC={time.monotonic()-tf:.2f}s',flush=True)
    return prefix

def gather(root,jobs,B):
    grids=[];parts=[]
    for co,i in jobs:
        directory=root/(co+'_'+str(i))
        grids.append(pd.read_csv(directory/'cal.csv'))
        for j in range(B+1):
            with (directory/f'{j:04d}.csv').open() as f:
                lines=f.readlines()
                if len(lines)!=9:raise ValueError('incomplete resample')
                parts.extend(lines[1:])
    frame=pd.read_csv(io.StringIO(','.join(FIELDS)+'\n'+''.join(parts)))
    assert not frame.isnull().any().any()
    assert not frame.duplicated(FIELDS[:6]).any()
    assert (frame[LABELS].sum(axis=1)-1).abs().max()<1e-12
    return pd.concat(grids,ignore_index=True),frame

def run():
    p=argparse.ArgumentParser()
    p.add_argument('--draws',type=int,default=0)
    p.add_argument('--workers',type=int,default=12)
    p.add_argument('--n',type=int,default=100000)
    p.add_argument('--nb',type=int,default=10000)
    p.add_argument('--chunk',type=int,default=50)
    p.add_argument('--collect',action='store_true')
    a=p.parse_args()
    jobs=[(co,i) for co in COHORTS for i in range(1,int(META[META.cohort==co].iloc[0].n_imp)+1)]
    key=fingerprint()+'_'+str(a.n)+'_'+str(a.nb)
    root=BASE/key
    OUT.mkdir(exist_ok=True,parents=True)
    print("Run",key,flush=True)
    def process(tasks):
        with ProcessPoolExecutor(max_workers=a.workers) as pool:
            futures=[pool.submit(job,c,i,key,a.n,a.nb,s,e) for c,i,s,e in tasks]
            for f in as_completed(futures):f.result()
    if not a.collect:
        pending=[(c,i,0,0) for c,i in jobs if not (root/f'{c}_{i}'/'cal.csv').exists()]
        if pending:process(pending)
    cal,pt=gather(root,jobs,0)
    save_frame(cal,OUT/'calibration.csv')
    save_frame(pt,OUT/'point_states.csv')
    nc=pd.concat([pd.read_csv(root/f'{c}_{i}'/'n.csv') for c,i in jobs])
    assert nc.groupby('cohort')[['n','events','A','F','D']].nunique().max().max()==1
    counts=nc.drop(columns='imp').groupby('cohort',as_index=False).mean()
    for col in ['n','events','A','F','D']:counts[col]=counts[col].astype(int)
    save_frame(counts,OUT/'counts.csv')
    print(cal.assign(abs_pp=cal.error_pp.abs()).groupby(['cohort','variable']).abs_pp.max().unstack().round(3).to_string(),flush=True)
    if (cal.error_pp.abs()>=2).any():raise SystemExit('Calibration failed; inspect discrepancies before resampling')
    if a.draws and not a.collect:
        tasks=[]
        for s in range(1,a.draws+1,a.chunk):
            end=min(a.draws,s+a.chunk-1)
            for co,i in jobs:
                if any(not (root/f'{co}_{i}'/f'{r:04d}.csv').exists() for r in range(s,end+1)):
                    tasks.append((co,i,s,end))
        if tasks:process(tasks)
    _,df=gather(root,jobs,a.draws)
    save_frame(df,OUT/'states.csv')
    meta=dict(key=key,seed=SEED,arguments=vars(a),python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,
              cohorts=COHORTS,rows=len(df),max_calibration_pp=cal.error_pp.abs().max())
    (OUT/'run.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')
    print('Complete:',len(df),'state vectors',flush=True)

if __name__=='__main__':run()
