"""Pair natural and death-eliminated risks within Stage 7 draws. No individual data."""
from pathlib import Path
import os
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
O = Path("outputs/stage7_mortality")
T = O / "tables"
B = Path("outputs/stage7/tables")
L = Path("outputs/audit_logs")
COHORTS = ("share", "hrs", "charls", "elsa")
YEARS = dict(share=8, hrs=8, charls=9, elsa=4)
LABELS = dict(F="Fracture first", A="Severe ADL limitation first", C="Either first report")


def write_table(df, name):
    assert not df.isna().any().any()
    df.to_csv(T / (name + ".csv"), index=False)


def summary(d):
    assert list(d.index) == list(range(501)) and np.isfinite(d.values).all()
    out = d.loc[0].to_dict()
    for p, suffix in ((.025, "_lo"), (.975, "_hi")):
        out.update(d.loc[1:].quantile(p).add_suffix(suffix).to_dict())
    return out


def results():
    run = json.loads((T / "run.json").read_text(encoding="utf8"))
    parent = json.loads((B / "run.json").read_text(encoding="utf8"))
    assert run["max_calibration_pp"] < 2 and run["seed"] == parent["seed"]
    for key in ["n", "nb", "draws"]:
        assert run["arguments"][key] == parent["arguments"][key]
    for path in ["counts.csv", "calibration.csv"]:
        pd.testing.assert_frame_equal(pd.read_csv(T/path), pd.read_csv(B/path), check_exact=True)
    old = pd.read_csv(B/"states.csv")
    d = pd.read_csv(T/"states.csv")
    pd.testing.assert_frame_equal(d[old.columns], old, check_exact=True)
    assert d.shape[0] == 501*12*8
    assert not d.duplicated(["cohort","rep","imp","contrast","policy"]).any()
    resid = abs(d.A0 + d.F0 - d.C0).max()
    assert resid < 2e-12
    use = d[(d.contrast=="wealth") & d.policy.isin(["natural", "reference"])]
    groups = use.groupby(["cohort","policy","rep"])
    n_imp = groups.size()
    for co in COHORTS:
        assert (n_imp.loc[co] == (5 if co in ("share","charls") else 1)).all()
    pooled = groups[["F","A","F0","A0","C0"]].mean().sort_index()*100
    pooled["C"] = pooled.F + pooled.A
    rows, contribution = [], []
    for co in COHORTS:
        q1, q4 = (pooled.loc[(co,p)] for p in ("natural","reference"))
        gap = q1 - q4
        delta = {}
        for y in LABELS:
            y0 = y+"0"
            delta[y] = gap[y0] - gap[y]
            m = pd.DataFrame(dict(q1_pct=q1[y], q4_pct=q4[y], gap_pp=gap[y],
                                  q1_no_death_pct=q1[y0], q4_no_death_pct=q4[y0], gap_no_death_pp=gap[y0],
                                  q1_change_pp=q1[y0]-q1[y], q4_change_pp=q4[y0]-q4[y], change_pp=delta[y]))
            np.testing.assert_allclose(m.change_pp, m.q1_change_pp - m.q4_change_pp, atol=1e-11, rtol=0)
            rows.append(dict(cohort=co,years=YEARS[co],n_boot=len(m)-1,endpoint=y,**summary(m)))
        np.testing.assert_allclose(delta["A"]+delta["F"], delta["C"], atol=2e-10, rtol=0)
        # Percentage shares are descriptive and divide only the *change* in the
        # composite wealth gap. Do not divide by the small natural fracture gap.
        if not (delta["C"] > 0).all():
            raise ValueError("Composite change not uniformly positive; omit share interval")
        comp = pd.DataFrame(dict(adl_minus_fracture_change_pp=delta["A"]-delta["F"],
                                 adl_share_pct=100*delta["A"]/delta["C"],
                                 fracture_share_pct=100*delta["F"]/delta["C"]))
        contribution.append(dict(cohort=co,years=YEARS[co],n_boot=len(comp)-1,**summary(comp)))
    main, cont = pd.DataFrame(rows), pd.DataFrame(contribution)
    write_table(main, "wealth_components")
    write_table(cont, "wealth_decomposition")
    print(main[["cohort","endpoint","gap_pp","gap_no_death_pp","gap_no_death_pp_lo","gap_no_death_pp_hi",
                "change_pp","change_pp_lo","change_pp_hi"]].round(4).to_string(index=False))
    print(cont.round(4).to_string(index=False))
    return run, main, cont, resid


if __name__ == "__main__":
    results()
