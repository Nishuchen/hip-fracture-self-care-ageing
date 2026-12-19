"""Tabulate calculated supplementary results directly from aggregate files.

The optional --history flag also reads the earlier separate-model tables.
Use the accompanying R and Python drivers for the follow-up and threshold analyses.
"""
import argparse
from lancet8 import *
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--history',action='store_true')
options = parser.parse_args()

def block(*sections):
    return '\n\n'.join(s.strip() for s in sections if s.strip())
pg=[]
def push(*sections):pg.append(block(*sections))
def paired(row,keys,d=1,f=1):
    return [ci(row,k,d=d,f=f) for k in keys]
def cas(row,keys):return [fmt(row[k]) for k in keys]
NAME={'F':'Fracture','A':'Self-care','C':'Combined','D':'Death','N':'Event-free'}
state=['F','A','D','N']
groups=dict(sex='Women − men',wealth='Q1 − Q4',intersection='Q1 women − Q4 men')
def short(ct):return {'sex':'Sex','wealth':'Wealth','intersection':'Joint'}[ct]
def sname(c):return CNAME[c]
def years(c):return f'{CNAME[c]} ({YR[c]} y)'
def titles(keys):return [NAME[k] for k in keys]
def both(c,ct,k):return (c,ct,k)
def psim(c,ct,p):
    return ci(SIM.loc[c,ct,p],'diff',sim=True)
def convert_numbers(t):
    # Use middle dots only in numeric table cells. Retain DOI, version and source strings verbatim.
    return '\n'.join(re.sub(r'(?<=\d)\.(?=\d)','·',l) if l.startswith('|') else l for l in t.replace('\u2009',',').splitlines())
follow=pd.read_csv(T7/'follow_up.csv')
attr=[]
for c in CO:
    for gr in ['Overall','Q1','Q4','Women','Men']:
        z=follow[(follow.cohort==c)&(follow.group==gr)].sort_values('interval')
        assert len(z) in (2,4)
        cells=[f'{num(round(r.lost))}/{num(round(r.at_risk))} ({fmt(r.pct)}%)' for r in z.itertuples()]
        attr.append([sname(c),gr,*cells,*(4-len(cells))*['—']])
push('### Table S4B. Loss to follow-up by interval and comparison group',
     mdtable(['Cohort','Group','Interval 1','Interval 2','Interval 3','Interval 4'],attr))
for k,ct in enumerate(CT):
    target,ref=PAIR[ct]
    push('### Table S5'+('ABC'[k])+'. Natural-course risks per 1000 participants',f'#### {NAMES[ct]}',
         mdtable(['Cohort','Group',*titles(state)],[[years(c),label,*paired(RISK.loc[c,ct,p],state)] for c in CO for label,p in [(target,'natural'),(ref,'reference')]]),
         '#### Combined non-fatal risk and the difference between groups',
         mdtable(['Cohort',target,ref,'Difference'],[[CNAME[c],ci(RISK.loc[c,ct,'natural'],'C'),ci(RISK.loc[c,ct,'reference'],'C'),ci(G.loc[c,ct,'natural'],'C')] for c in CO]))
push('### Table S6. Natural-course differences per 1000 participants',*[block('#### '+NAMES[ct],mdtable(['Cohort',*titles(state)],[[CNAME[c],*paired(G.loc[c,ct,'natural'],state)] for c in CO])) for ct in CT])
push('### Table S7. Projected populations aged 65 years or older',
     mdtable(['Setting','Year','Men','Women','Total','Men in Q1, %','Women in Q1, %','Q1 total'],[[CNAME[c],y,*[num(r[k]) for k in ('male','female','total')],fmt(100*r.p_m_q1,2),fmt(100*r.p_f_q1,2),num(round(r.Q1))] for c in CO for y in (2026,2040) for r in [DENO.loc[c,y]]]))
src=pd.read_csv(T7/'share_fracture_sources.csv')
srccols=['n','interval_and_broad','interval_only','broad_only','broad_with_denial','broad_without_interval_reply','broad_with_dispute']
sources=[[int(r.wave),*[int(r[k]) for k in srccols]] for _,r in src.iterrows()]+[['Total',*[int(src[k].sum()) for k in srccols]]]
push('### Table S8. Fracture sources at the first positive visit',
     mdtable(['Wave','All first fractures','Both items','Interval only','Broad only','Negative interval reply','No interval reply','Disputed history'],sources))
for j,ct in enumerate(CT):
    z=MORT
    part=block('#### Contribution to the additional combined wealth gap',mdtable(['Cohort','Self-care minus fracture increment','Self-care share, %'],[[CNAME[c],*paired(SHARE.loc[c],['inc_diff','share_pct'])] for c in CO]), 'The share divides the self-care increment by the combined increment within each draw. A share can exceed 100% when the fracture increment is negative.') if ct=='wealth' else ''
    push('## Appendix 3. Competing death and the two non-fatal outcomes' if not j else '',
         '### Table S9'+('ABC'[j])+'. '+NAMES[ct],
         '#### Risks if death were removed, per 1000',
         mdtable(['Cohort',PAIR[ct][0]+' fracture',PAIR[ct][1]+' fracture',PAIR[ct][0]+' self-care',PAIR[ct][1]+' self-care'],[[CNAME[c],*paired(z.loc[c,ct],['t0F','r0F','t0A','r0A'])] for c in CO]),
         '#### Differences between groups, per 1000',
         mdtable(['Cohort','Outcome','Natural course','Without death','Increment'],[[CNAME[c],NAME[k],*paired(z.loc[c,ct],[k,k+'0','inc'+k])] for c in CO for k in ('F','A','C')]),part)
def pairs8():
    for ct in CT[:2]:
        for c in CO:yield c,ct
def headline(c,ct):return [CNAME[c],short(ct)]
def fstate(p):
    def ci_state(r,k):
        precision=2 if min(abs(r[k+q]) for q in ('','_lo','_hi'))<.05 else 1
        return ci(r,k,d=precision)
    return mdtable(['Cohort','Contrast',*titles(state)],[[*headline(c,ct),*[ci_state(G.loc[c,ct,p],k) for k in state]] for c,ct in pairs8()])
def fdrop(p):
    return mdtable(['Cohort','Contrast','Fracture reduction','Self-care reduction','Combined reduction','Difference in reductions'],[[*headline(c,ct),*paired(G.loc[c,ct,p],['drop_F','drop_A','drop_C']),psim(c,ct,p)] for c,ct in pairs8()])
push('### Table S13. Redistribution conditional on current mobility',
     '#### Remaining gaps per 1000',fstate('align'),
     '#### Reductions per 1000',fdrop('align'))
for i,cs in enumerate((CO[:2],CO[2:])):
    parts=[]
    for c in cs:
        rows=[[name,*[baseval(c,key,group) for group in ('Q1','Q4','Female','Male')]] for key,name in BASE_NAMES.items() if not (c=='charls' and key=='MVPA, %')]
        parts.extend(['#### '+CNAME[c],mdtable(['Entry characteristic','Q1','Q4','Women','Men'],rows)])
    push('### Table S14'+('AB'[i])+'. Baseline characteristics by wealth and sex',*parts)
# Report actual denominators even where the modelling file retains unknown categories.
dk=['Rural residence, %','Low education, %','BMI >=30 kg/m2, %']
def known(c,group,k):
    n=BASE.loc[c,group,k].n_nonmissing
    return num(round(n)) if n>0 else '—'
push('### Table S14C. Baseline denominators for participant characteristics',
     mdtable(['Cohort','Group','Participants','Residence','Education','Body-mass index'],
     [[CNAME[c],{'Female':'Women','Male':'Men'}.get(g,g),*[known(c,g,k) for k in ['N',*dk]]] for c in CO for g in ('Overall','Q1','Q4','Female','Male')]))
for i,k in enumerate(('C','A','F','yld')):
    label={'C':'Either non-fatal event','A':'Severe self-care difficulty first','F':'Fracture first','yld':'First-year proxy YLD'}[k]
    fields=[action+'_'+k if k!='yld' else 'yld_'+action for action in ('excess','averted','residual')]
    parts=[]
    for p in ('A','B'):
        rows=[[years(c),y,*paired(POP.loc[c,y,p],fields,f=0.001)] for c in CO for y in (2026,2040)]
        parts.extend(['#### '+p+'. '+PROFILE[p],mdtable(['Cohort','Year','Excess','Reduction','Remaining excess'],rows)])
    push('### Table S15'+('ABCD'[i])+'. '+label+' in thousands',*parts)
for p in ('A','B'):
    push('### Table S16'+p+'. '+PROFILE[p]+' per 1000 participants',
         '#### Remaining outcome differences',fstate(p),
         '#### Changes in first non-fatal outcomes',fdrop(p))
    push('### Table S16'+p+'. '+PROFILE[p]+' per 1000 participants',
         '#### Absolute risks in the target group',
         mdtable(['Cohort','Target',*titles(state)],[[CNAME[c],PAIR[ct][0],*paired(RISK.loc[c,ct,p],state)] for c,ct in pairs8()]),
         '#### Change in death and event-free survival',
         mdtable(['Cohort','Target','Reduction in death first','Gain in event-free survival','Combined risk after strategy'],[[CNAME[c],PAIR[ct][0],*paired(G.loc[c,ct,p],['drop_D','gain_N']),ci(RISK.loc[c,ct,p],'C')] for c,ct in pairs8()]))
profiles=pd.read_csv(T/'profiles.csv').groupby(['cohort','contrast','policy','start'])[['fall','mobility','symptoms','activity']].mean()
parts=[]
for ct in CT[:2]:
    rows=[]
    for c in CO:
        for p in ('A','B'):
            profile=profiles.loc[c,ct,p]
            for k in [profile.index.min(),profile.index.max()]:
                r=profile.loc[k]
                rows.append([CNAME[c],p,int(k)+1,*[fmt(r[v]*100) if pd.notna(r[v]) else '—' for v in ('fall','symptoms','activity','mobility')]])
    parts.extend(['#### '+PAIR[ct][0],mdtable(['Cohort','Strategy','Interval','Falls, %','High symptoms, %','Regular activity, %','Mobility limitation, %'],rows)])
push('### Table S16C. Simulated profiles at the first and final interval starts',*parts)
if options.history:
    def legacy(t):return pd.read_csv(Path('outputs/tables')/(t+'.csv'))
    def rd(x):return fmt(100*x,2)
    lname={'Q1_vs_Q4':'Wealth','Female_vs_Male':'Sex','FemaleQ1_vs_MaleQ4':'Joint','MaleQ1_vs_MaleQ4':'Men, Q1 vs Q4','EduLow_vs_EduHigh':'Education'}
    outcome={'y_comp':'Combined','y_hipfx':'Fracture'}
    def cohortname(c):return 'SHARE, 4 years' if c.lower().startswith('share_') else ('ELSA, 4 years' if c.lower().startswith('elsa_') else c.upper())
    tri=legacy('stage3_5_triangulation_mi')
    push('### Table S19B. Composite gaps across completed datasets, in percentage points',
         mdtable(['Cohort','Contrast','Sets','NICE','ICE','Lowest ICE','Highest ICE'],[[cohortname(r.cohort),lname[r.contrast],r.n_imp,*[rd(x) for x in (r.nice_gap_natural,r.gap_natural,r.gap_natural_min,r.gap_natural_max)]] for r in tri.itertuples()]))
    tri_imp=legacy('stage3_5_triangulation_mi_by_imp')
    ci_old=legacy('stage3_layerA_ci')
    ci_old=ci_old[(ci_old.n_imp>1)&(ci_old.outcome=='y_comp')&(ci_old.metric=='rd_total')&ci_old.contrast.isin(['Q1_vs_Q4','Female_vs_Male','FemaleQ1_vs_MaleQ4'])]
    assert len(ci_old)==6 and len(tri_imp)==26
    def limits(r,suffix):
        return rd(getattr(r,'lo_'+suffix))+' to '+rd(getattr(r,'hi_'+suffix))
    push('### Table S19C. Natural-course differences by completion and algorithm',
         mdtable(['Cohort','Contrast','Dataset','NICE, pp','ICE, pp','ICE minus NICE, pp'],[[cohortname(r.cohort),lname[r.contrast],int(r.imp_id),rd(r.nice_gap_natural),rd(r.gap_natural),rd(r.gap_natural-r.nice_gap_natural)] for r in tri_imp.itertuples()]),
         '### Table S19D. Uncertainty in earlier composite differences',
         mdtable(['Cohort','Contrast','Estimate, pp','Percentile interval, pp','Rubin interval, pp'],[[cohortname(r.cohort),lname[r.contrast],rd(r.point),limits(r,'percentile'),limits(r,'rubin')] for r in ci_old.itertuples()]))
    def show_early(frame):
        return mdtable(['Cohort','Outcome','Contrast','Total, pp','Without competing events, pp','Total risk ratio'],
           [[cohortname(r.cohort),outcome[r.outcome],lname[r.contrast],rd(r.rd_total),rd(r.rd_direct),fmt(r.rr_total,2)] for r in frame.itertuples()])
    push('### Table S20A. Matched four-year follow-up in ELSA and SHARE',show_early(legacy('stage3_sens_four_year_alignment')),
         '### Table S20B. Low versus higher education in CHARLS',show_early(legacy('stage3_sens_charls_edu')),
         '### Table S20C. Baseline measurement choices in HRS',
         mdtable(['Outcome','Contrast','Wave 9 backfill','Wave 10 only','Exclude 16 flagged records'],[[outcome[y],lname[ct],*[rd(r.loc[k].rd_total) for k in ('W9_backfill_main','W10_only','exclude_anomalies')]] for (y,ct),v in legacy('stage3_sens_hrs_baseline').groupby(['outcome','contrast'],sort=False) for r in [v.set_index('variant')]]))
    order=legacy('stage3_sens_order_rearrangement')
    parts=[]
    for y in ('y_comp','y_hipfx'):
        parts+=['#### '+outcome[y]+' outcome',mdtable(['Cohort','Contrast','Total','Reversed total','Direct','Reversed direct'],[[cohortname(r.cohort),lname[r.contrast],*[rd(v) for v in (r.main_rd_total,r.alt_rd_total,r.main_rd_direct,r.alt_rd_direct)]] for r in order.loc[order.outcome==y].itertuples()])]
    push('### Table S20D. Reversing the order of time-varying predictors',*parts)
    cancer=legacy('stage3_5_nco_rebuilt')
    push('### Table S23B. Incident cancer across additional comparison groups',
         mdtable(['Cohort','Contrast','At risk','Events','Total, pp','Total risk ratio','Direct, pp'],[[cohortname(r.cohort),lname[r.contrast],num(r.n_base),num(r.n_event),rd(r.rd_total),fmt(r.rr_total,2),rd(r.rd_direct)] for r in cancer.itertuples()]))
write(T/'supplementary_estimates.md','\n\n'.join(convert_numbers(p) for p in pg))
