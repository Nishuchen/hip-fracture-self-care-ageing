"""Aggregate the post hoc ADL threshold comparison. No participant records loaded."""
from pathlib import Path
import os, hashlib, json
from datetime import datetime,timezone
import pandas as pd
import numpy as np
os.chdir(Path(__file__).resolve().parents[1])
O=Path("outputs/stage7_thresholds")
T=O/"tables"
L=Path("outputs/audit_logs")
CO=["share","hrs","charls","elsa"]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
logs={}
def read(key):
    res=[]
    for c in CO:
        a=json.loads((L/f"stage7_thresholds_{c}_{key}_table.json").read_text(encoding="utf8"))
        p=T/f"{c}_{key}.csv"
        assert a["sha256"]==sha(p)
        d=pd.read_csv(p)
        assert len(d)==a["rows"] and d.cohort.eq(c).all()
        res.append(d)
        logs[c]=a
    return pd.concat(res,ignore_index=True)
ct=read("counts").set_index(["cohort","threshold"])
q=read("quartiles")
g=read("gaps")
w=read("wealth").set_index(["cohort","threshold","measure"])
v=read("visits").set_index(["cohort","stratum","threshold"])
old=pd.read_csv("outputs/stage7_followup/cohort_results.csv").set_index("cohort")
def quant(gp):
    counts=gp.groupby("months").n.sum().sort_index().cumsum()
    def f(x):
        t=(counts.iloc[-1]-1)*x
        a,b=np.floor(t),np.ceil(t)
        lo,hi=[counts.index[counts.searchsorted(j+1)] for j in (a,b)]
        return lo+(hi-lo)*(t-a)
    return [f(x) for x in (.25,.5,.75)]
for c in CO:
    a=ct.loc[c]
    assert a.fx.eq(old.loc[c,"first_fractures"]).all() and a.n.eq(old.loc[c,"baseline"]).all()
    assert a.loc[3,"hit"]==old.loc[c,"prior"] and a.loc[3,"base_hit"]==0
    assert a.loc[3,"tie"]==old.loc[c,"same"] and a.loc[3,"hit_dated"]==old.loc[c,"dated_prior"]
    assert a.flag.is_monotonic_decreasing and a.hit.is_monotonic_decreasing
    for i,r in a.iterrows():
        assert r.hit+r.died+r.missed+r.end==r.flag
        assert r.hit==r.base_hit+r.later_first and r.hit<=r.partial_hit
        gp=g[(g.cohort==c)&(g.threshold==i)]
        assert r.paired==gp.n.sum() and r.paired<=r.hit
        if r.paired>=3:np.testing.assert_allclose(quant(gp),r[["q25","med","q75"]])
        sub=q[(q.cohort==c)&(q.threshold==i)]
        for _,qq in sub.groupby("completion"):
            for k in ("n","flag","hit","fx","post_hit","tie","hit_interval"):
                assert qq[k].sum()==r[k]
        for name,k,m in [("coverage","hit","fx"),("burden","flag","n"),("later_report","hit","flag"),("post_coverage","post_hit","fx")]:
            means=(100*sub[k]/sub[m]).groupby(sub.quartile).mean()
            ww=w.loc[(c,i,name)]
            np.testing.assert_allclose([means[1],means[4],means[1]-means[4]],ww[["Q1_pct","Q4_pct","diff_pp"]])
        va=v.loc[(c,"all",i)]
        assert va.hit<=r.hit and va.fx<=r.fx
        fs,fn=v.loc[(c,"fall_known",0)],v.loc[(c,"no_fall",i)]
        assert fn.fx==fs.unflag_fx and fn.n==fs.unflag and fn.flag_known+fn.unflag_known==fs.unflag_known
assert (v.flag_known+v.flag_missed+v.flag_death+v.flag_unknown==v.flag).all()
assert (v.unflag_known+v.unflag_missed+v.unflag_death+v.unflag_unknown==v.unflag).all()
assert (v.hit+v.unflag_fx==v.fx).all()
metrics=["n","fx","base_flag","base_hit","flag","hit","tie","later_first","post_fx","post_hit","died","missed","end","paired","partial_hit","first_then_next"]
total=ct[metrics].groupby(level=1).sum()
for i in (1,2,3):total.loc[i,["q25","med","q75"]]=quant(g[g.threshold==i])
def add_cols(d):
    d=d.copy()
    d["coverage_pct"]=100*d.hit/d.fx
    d["marked_pct"]=100*d.flag/d.n
    d["reports_per_100_flagged"]=100*d.hit/d.flag
    return d
ct=add_cols(ct)
total=add_cols(total)
v=add_cols(v)
v["flagged_report_pct_among_answers"]=100*v.hit/v.flag_known
v["unflagged_report_pct_among_answers"]=100*v.unflag_fx/v.unflag_known
v["death_after_flag_pct"]=100*v.flag_death/v.flag
v["missed_after_flag_pct"]=100*v.flag_missed/v.flag
ct.to_csv(O/"cohort_results.csv")
total.to_csv(O/"aggregate_counts.csv")
w.to_csv(O/"wealth_comparisons.csv")
v.to_csv(O/"visit_results.csv")
cv=read("value").set_index(["cohort","model"])
for c in CO:
    f=v.loc[(c,"fall_known",1)]
    x=cv.loc[(c,"core")]
    assert x.reports==f.fx and x.one_alone==f.hit and x.capacity==f.flag
    for key in ("core","add_one","add_two"):
        t=cv.loc[(c,key)]
        assert abs(100*t.captured/t.reports-t.coverage)<1e-8
        assert abs(t.coverage-x.coverage-t.change_pp)<1e-8
cv.to_csv(O/"clinical_value.csv")
q.to_csv(O/"quartile_counts.csv",index=False)
