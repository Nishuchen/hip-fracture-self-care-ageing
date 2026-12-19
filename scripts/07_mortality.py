"""Stage 7 post hoc extension. Keep the original model and release untouched.

Reuse the Stage 7 reader, fits, draws, natural-course calibration and checkpoint
driver. Only the integration routine is extended to track the two terms of C0.
Run from ortho-tte-engine. Replicate outputs contain aggregate risks only.
"""
import importlib
import json
import hashlib
from pathlib import Path

s = importlib.import_module("07_joint")
np, weights, curves, sigmoid = s.np, s.weights, s.curves, s.sigmoid
SEED, COHORTS, observed, ref_cdf = s.SEED, s.COHORTS, s.observed, s.ref_cdf
parent = json.loads((s.OUT/"run.json").read_text(encoding="utf8"))
base_fingerprint = s.fingerprint

def fingerprint():
    key = base_fingerprint()
    if key != parent["key"].split("_")[0] or SEED != parent["seed"]:
        raise RuntimeError("Stage 7 inputs or random seed changed")
    return key + "_" + hashlib.sha256(Path(__file__).read_bytes()).hexdigest()[:12]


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
        a0=np.zeros(nr); f0=np.zeros(nr)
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
            # Same path and survivor probabilities as Stage 7. Allocate
            # the event mass BEFORE decrementing the zero-death risk set.
            mass0=no_death*py
            a0+=mass0*(1.-q)
            f0+=mass0*q
            no_death=no_death*(1.-py)
            # Integrated g-formula: updated profiles carry only event-free mass.
            if k<K-1 or (not rep and ref is None):
                state=np.zeros(nr,int)
                for j in range(m):
                    state+=(eb[k,row,j]<lp[:,j]+cur_fx[state,j])*powers[j]
                calibrate(k+1,pd_,prior)
        if (np.max(np.abs(a0+f0+no_death-1))>2e-12 or
                np.any(a0+2e-12<a) or np.any(f0+2e-12<f)):
            raise ValueError("Invalid no-death component probabilities")
        result=np.array([a,f,death,alive,1-no_death,a0,f0])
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


# Configure the original driver in both main and spawned worker processes.
# Original checkpoints and tables remain isolated.
s.OUT = Path("outputs/stage7_mortality/tables")
s.BASE = Path("outputs/checkpoints/stage7_mortality")
s.FIELDS = [*s.FIELDS, "A0", "F0"]
s.fingerprint = fingerprint
s.estimate = estimate

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    s.run()
