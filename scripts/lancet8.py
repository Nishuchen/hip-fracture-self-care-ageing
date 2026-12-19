"""Shared Stage 8.0 aggregate data and publication formatting."""
from pathlib import Path
import numpy as np,pandas as pd,json,re
OUT=Path('outputs/stage8_lancet')
T=OUT/'tables';M=OUT/'manuscript';FIG=OUT/'figures';TMP=Path('tmp/stage8_lancet')
T7=Path('outputs/stage7/tables')
for p in (T,M,FIG,TMP):p.mkdir(parents=True,exist_ok=True)
CO=['share','hrs','charls','elsa']
CT=['wealth','sex','intersection']
CNAME=dict(share='SHARE',hrs='HRS',charls='CHARLS',elsa='ELSA')
LAND=dict(share='Europe (13 countries)',hrs='USA',charls='China',elsa='England')
YR=dict(share=8,hrs=8,charls=9,elsa=4)
NAMES=dict(wealth='Lowest versus highest wealth quarter',sex='Women versus men',intersection='Women in Q1 versus men in Q4')
PAIR=dict(wealth=('Q1','Q4'),sex=('Women','Men'),intersection=('Women in Q1','Men in Q4'))
SHORT=dict(wealth='Q1 − Q4',sex='Women − men',intersection='Q1 women − Q4 men')
PROFILE=dict(align='Mobility matched',natural='Natural course',A='Age alignment',B='Clinical targets',reference='Reference')
IDX=['cohort','contrast','policy']
def load(name,keys):
    t=pd.read_csv(T/(name+'.csv'),float_precision='round_trip').set_index(keys).sort_index()
    assert t.index.is_unique
    return t
G=load('gaps_per1000',IDX);SIM=load('simultaneous_per1000',IDX)
RISK=load('risks_per1000',IDX);MORT=load('death_decomposition',IDX[:2])
SHARE=load('wealth_decomposition',['cohort']);POP=load('population',['cohort','year','policy'])
EVENT=pd.read_csv(T7/'events.csv').set_index('cohort')
BASE=pd.read_csv(T7/'baseline_long.csv').set_index(['cohort','group','characteristic'])
DENO=load('denominators',['cohort','year'])
def write(path,t):path.write_text(t.strip()+'\n',encoding='utf8')
def read(path):return Path(path).read_text(encoding='utf-8-sig').strip()
def fmt(x,d=1,plus=False,sep='·',comma=False):
    x=float(x)
    if abs(x)<.5*10**(-d):x=0.
    f=('+' if plus and x>0 else '')+format(x,(',' if comma else '')+'.'+str(d)+'f')
    return f.replace('-', '−').replace('.',sep)
def num(x):return f'{int(x):,}'
def ci(row,k,d=1,f=1,sim=False,br='()',sep='·'):
    lo,hi=(('sim_lo','sim_hi') if sim else (k+'_lo',k+'_hi'))
    a,b,c=[fmt(row[v]*f,d,sep=sep) for v in (k,lo,hi)]
    return f'{a} {br[0]}{b} to {c}{br[1]}'
def mdtable(h,rows):
    assert all(len(row)==len(h) for row in rows)
    return '\n'.join('| '+' | '.join(map(str,row))+' |' for row in [h,['---']*len(h),*rows])
def baseval(c,key,group='Overall',d=1):
    if c=='charls' and key=='MVPA, %': return '—'
    row=BASE.loc[c,group,key]
    if key=='N':return str(row.formatted)
    if pd.isna(row.value):return '—'
    val=fmt(row.value,d)
    if pd.notna(row.sd):val+=' ('+fmt(row.sd,d)+')'
    return val
BASE_NAMES={'N':'Participants','Age, years, mean (SD)':'Age, years, mean (SD)','Female, %':'Women, %','Rural residence, %':'Rural residence, %',
'Low education, %':'Low education, %','BMI >=30 kg/m2, %':'Body-mass index ≥30 kg/m², %','Grip strength, z-score, mean (SD)':'Grip strength, z score, mean (SD)','Comorbidity count, mean (SD)':'Comorbidity count, mean (SD)','Prior fall, %':'Recent fall, %','Mobility limitation, %':'Mobility limitation, %','Depressive symptoms, %':'High depressive symptoms, %','MVPA, %':'Regular MVPA, %','Joint pain, %':'Pain indicator, %'}
BANDS=['N','Age, years, mean (SD)','Female, %','Low education, %','Prior fall, %','Mobility limitation, %','Depressive symptoms, %','MVPA, %']
def get_media():
    return ['Figure'+str(i) for i in range(1,5)]
