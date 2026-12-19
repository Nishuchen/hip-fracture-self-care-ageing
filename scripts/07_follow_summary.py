"""Summarise aggregate follow-up tables."""
from pathlib import Path
import os, hashlib, json
import numpy as np
import pandas as pd

os.chdir(Path(__file__).resolve().parents[1])
O = Path("outputs/stage7_followup")
T = O/"tables"
L = Path("outputs/audit_logs")
CO = ("share","hrs","charls","elsa")
years = dict(zip(CO,[8,8,9,4]))
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(k):
    parts = []
    for co in CO:
        p = T/f"{co}_{k}.csv"
        log=json.loads((L/f"stage7_follow_{co}_{k}_table.json").read_text(encoding="utf8"))
        assert log["sha256"]==sha(p)
        a=pd.read_csv(p)
        assert a.cohort.eq(co).all() and len(a)==log["rows"]
        parts.append(a)
    return pd.concat(parts,ignore_index=True)
ct=load("counts").set_index("cohort")
q=load("quartiles")
w=load("wealth").set_index(["cohort","measure"])
wave=load("waves")
gaps=load("gaps")
orig=pd.read_csv("outputs/stage7/tables/events.csv").set_index("cohort")
for co,r in ct.iterrows():
    t=wave[wave.cohort==co]
    assert r.baseline==orig.loc[co,"n"] and r.old_first==orig.loc[co,"fracture_first"]
    assert r.prior==r.added==r.aligned_hip_negative==t.prior.sum()==r.adlf_fracture
    assert r.first_fractures==t.fractures.sum()==r.old_first+r.prior==r.prior+r.same+r.other
    assert r.prior_assessment==t.assessed.sum()==r.first_fractures-r.first_followup
    assert r.same==t.same.sum()==orig.loc[co,"concurrent_observed"]
    assert r.adl_first_original==orig.loc[co,"adl_first"]==r.adl_direct_first+r.base_filled_no_direct
    assert r.adlf_scheduled==r.adlf_next_death+r.adlf_next_miss+r.adlf_later_interview
    assert r.adl_direct_first==r.adlf_scheduled+r.adlf_last
    assert r.adlf_scheduled==r.prior+r.adlf_death+r.adlf_first_miss+r.adlf_finish
    assert r.prior==r.report_valid==gaps[gaps.cohort==co].n.sum()
    assert r.prior==r.negative_valid and r.repeat_negative==r.wave2+r.wave3
    assert r.interval_negative_12m<=r.negative_12m<=r.repeat_negative
    for _,z in q[q.cohort==co].groupby("completion"):
        assert z.prior.sum()==r.prior and z.first_fractures.sum()==r.first_fractures
        assert z.baseline.sum()==r.baseline and z.same.sum()==r.same
    for name,col in [("prior_among_fractures","prior_pct"),("prior_among_assessed","prior_assessed_pct"),
                     ("fracture_after_ADL","prior_in_early_adl_pct"),("fracture_among_baseline","any_f_pct"),
                     ("fracture_first_among_baseline","first_f_pct"),
                     ("ADL_without_report_among_baseline","adl_without_f_per1000")]:
        x = q[q.cohort==co].groupby("quartile")[col].mean()
        diff = (x[1]-x[4])/(10 if col.endswith("1000") else 1)
        assert abs(w.loc[(co,name),"diff_pp"]-diff)<1e-8
# One distribution assembled from aggregate counts per elapsed month, no record linkage.
def timing(g):
    hist=g.groupby("months").n.sum().sort_index().cumsum()
    n=hist.iloc[-1]
    def pct(p):
        j=p*(n-1)
        a,b=np.floor(j),np.ceil(j)
        lo,hi=[hist.index[hist.searchsorted(k+1)] for k in (a,b)]
        return lo+(j-a)*(hi-lo)
    return [pct(p) for p in (.25,.5,.75)]
tot=ct.sum()
assert tot.baseline==orig.loc[list(CO),"n"].sum()
assert tot.prior==tot.added and tot.prior==tot.first_fractures-tot.old_first
for co in CO[:3]:
    np.testing.assert_allclose(timing(gaps[gaps.cohort==co]),ct.loc[co,["report_p25","report_median","report_p75"]])
sh=ct.loc["share"]
assert sh.interval_prior>=sh.dated_prior==sh.prior_injury_n>=sh.injury_12m
ct.to_csv(O/"cohort_results.csv")
w.to_csv(O/"wealth_comparisons.csv")
pd.DataFrame([timing(gaps)], columns=["report_p25","report_median","report_p75"]).to_csv(
    O/"pooled_timing.csv", index=False)
