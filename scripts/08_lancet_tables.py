from lancet8 import *
tbls=[]
def table(title,width,panels,notes):
    assert sum(width)==100
    tbls.append(dict(title=title,width=width,panels=panels,notes=notes))
def panel(label,header,rows):
    assert all(len(a)==len(header) for a in rows)
    return dict(label=label,header=header,rows=rows)
hdr1=['Characteristic']+[CNAME[c] for c in CO]
rows1=[['Setting','13 European countries','USA','China','England'],['Waves','4–8','10–14','1–5','4–6'],['Follow-up, years',*[str(YR[c]) for c in CO]]]
for key,label in BASE_NAMES.items():
    rows1.append([label,*[baseval(c,key,d=2 if 'Grip' in key or 'Comorb' in key else 1) for c in CO]])
    if key=='N':
        rows1.extend([[name,*[baseval(c,'N',group) for c in CO]] for group,name in [('Female','Women'),('Q1','Lowest wealth quarter (Q1)'),('Q4','Highest wealth quarter (Q4)')]])
e1=[[label,*[num(EVENT.loc[c,key]) for c in CO]] for key,label in [('fracture_first','Fracture first'),('adl_first','Severe self-care difficulty first'),('deaths','Death first'),('no_return','No first follow-up record')]]
table('Table 1. Baseline characteristics and first events in 41,464 older adults',[36,19,15,15,15],
      [panel('Participants at entry',hdr1,rows1),panel('Follow-up', ['Number of participants']+hdr1[1:],e1)],
      ['Values are counts unless specified. Baseline summaries use five completed datasets in SHARE and CHARLS and one in HRS and ELSA. Quarter sizes are rounded after averaging. Education, residence, and body-mass index exclude unknown responses (appendix table S14C). A dash indicates a measure unavailable or excluded from this analysis. MVPA denotes moderate-to-vigorous physical activity. Mobility measures and fall recall periods varied by cohort (appendix, section 1).',
       'Fracture includes femoral fracture in SHARE. Self-care difficulty required difficulty with bed transfers, toileting and bathing together. Death took priority over either outcome, and fracture took priority over concurrent self-care difficulty. The last row counts people without an interview or recorded death at the first follow-up. Counts precede modelling.'])
h2=['Cohort','Fracture','Self-care','Death','Event-free','Either event','Either event, no death','Change in gap (95% CI)']
p2=[]
for ct in CT:
    rows=[]
    for c in CO:
        g=G.loc[c,ct,'natural'];m=MORT.loc[c,ct]
        rows.append([CNAME[c],*[fmt(g[k]) for k in 'FADNC'],fmt(m.C0),ci(m,'incC')])
    p2.append(panel(NAMES[ct],h2,rows))
inc=[]
for c in CO:
    m=SHARE.loc[c]
    inc.append([CNAME[c],fmt(m.incF),fmt(m.incA),fmt(m.incC),fmt(m.share_pct)+'%',fmt(m.F0),fmt(m.A0),ci(m,'inc_diff')])
p2.append(panel('Components of the increase in the wealth gap',['Cohort','Added fracture','Added self-care','Added total','Self-care share','Fracture, no death','Self-care, no death','Added self-care minus fracture (95% CI)'],inc))
table('Table 2. Differences per 1000 in first events and survival with and without competing death',[12,10,11,10,11,11,12,23],p2,
      ['The first five estimates in each of the first three panels describe the natural course. Each gap subtracts the second group from the first. Event-free means alive without either non-fatal event. Either event combines fracture and severe self-care difficulty. The four mutually exclusive differences sum to zero before rounding.',
       'No death sets the probability of death before either event to zero and retains conditional risks among survivors. The change is the new gap minus the natural gap. The self-care share divides its increment by the combined increment. CIs are pointwise paired bootstrap intervals. Follow-up was 8 years in SHARE and HRS, 9 in CHARLS and 4 in ELSA.'])
p3=[];p4=[]
for ct in CT[:2]:
    r3=[];r4=[]
    for c in CO:
        for a in ['A','B']:
            g=G.loc[c,ct,a];sim=SIM.loc[c,ct,a]
            r3.append([CNAME[c],a,fmt(g.drop_A),fmt(g.A),fmt(g.drop_F),fmt(g.F),ci(sim,'diff',sim=True)])
            r4.append([CNAME[c],a,fmt(g.F),fmt(g.A),fmt(g.D),fmt(g.C),ci(g,'N')])
    p3.append(panel(NAMES[ct],['Cohort','Strategy','Self-care reduction','Self-care residual','Fracture reduction','Fracture residual','Difference in reductions (simultaneous 95% CI)'],r3))
    p4.append(panel(NAMES[ct]+' per 1000',['Cohort','Strategy','Fracture','Self-care','Death','Either event','Event-free survival (95% CI)'],r4))
table('Table 3. Changes in severe self-care difficulty and fracture per 1000 under two behavioural strategies',[13,11,13,12,13,12,26],p3,
      ['A assigns the joint distribution of falls, depressive symptoms and regular activity in men or Q4 within baseline age bands at each interval start. B reduces the probability of a fall by 25%, sets high depressive symptoms to absent and assigns regular activity. CHARLS uses falls and symptoms alone. Mobility evolves under the fitted transition model.',
       'A residual is the risk in women or Q1 under the strategy minus the natural risk in men or Q4. A reduction is the natural gap minus this signed residual. A negative residual means that the risk in the target group fell below the reference risk. The last column subtracts the fracture reduction from the self-care reduction. Simultaneous 95% CIs cover the eight comparisons within each strategy.'])
p4.append(panel('Population scenarios for the lowest wealth quarter, thousands',['Setting','Start year','Excess','Fewer, A','Fewer, B','YLD, A','YLD, B'],
      [[{'share':'Europe¹','hrs':'USA','charls':'China','elsa':'England'}[c],str(yr),*[fmt(POP.loc[c,yr,a][k]/1000,comma=True) for a,k in [('A','excess_C'),('A','averted_C'),('B','averted_C'),('A','yld_averted'),('B','yld_averted')]]] for c in CO for yr in [2026,2040]]))
table('Table 4. Residual gaps per 1000 and population scenarios for 2026 and 2040',[13,11,12,12,12,13,27],p4,
      ['The first two panels show signed risk differences under age alignment (A) and clinical targets (B). Either event sums the two non-fatal outcomes. CIs are pointwise. The final panel applies Q1 minus Q4 differences to projected Q1 populations aged 65 years or older. ¹The 13 SHARE countries. Windows are 8 years in Europe and the USA, 9 in China and 4 in England.',
       'Excess and fewer refer to either first event under the natural course and the reduction under each strategy, respectively. YLD denotes first-year proxy years lived with disability averted, using the documented severe lower-limb musculoskeletal proxy for one year per event. Estimates are cumulative for each starting population. Appendix tables S7 and S15 give uncertainty.'])
write(TMP/'main_tables.json',json.dumps(tbls,ensure_ascii=False,indent=2))
text=['# Main tables']
for t in tbls:
    text.append('## '+t['title'])
    for p in t['panels']:
        text.extend(['### '+p['label'],mdtable(p['header'],p['rows'])])
    text.extend(t['notes'])
write(M/'Paper1_Main_Tables.md','\n\n'.join(text))
print([sum(len(p['rows']) for p in t['panels']) for t in tbls])
