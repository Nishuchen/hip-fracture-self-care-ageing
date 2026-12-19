"""Fixed-size data graphics for the Stage 8 paper, built from aggregate outputs."""
import os,sys
from pathlib import Path
os.environ['MPLCONFIGDIR']=str(Path('tmp/stage8_lancet/mpl').resolve())
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from PIL import Image
from lancet8 import *
# Standalone Matplotlib exports for the public repository.
PLOT_SETTINGS = {
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Liberation Sans', 'DejaVu Sans'],
    'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
    'figure.facecolor': 'white', 'savefig.facecolor': 'white',
}
# Colours have one meaning in every graphic.
INK='#192F41'; MUTE='#506373'; LIGHT='#D7E0E4'; GREY='#637482'; LIGHTGREY='#ACBAC4'
C={'F':'#D35424','A':'#1765A2','D':'#526376','N':'#00857E'}
P={'A':'#086B65','B':'#793B8D','natural':GREY}
TITLE={'F':'Fracture','A':'Self-care','D':'Death','N':'Event-free'}
FOLDER=TMP/'figure_review';FOLDER.mkdir(parents=True,exist_ok=True)
def n(x,sign=False):return fmt(x,1,plus=sign,sep='.')
def t(v):return str(v).replace('-','−')
class Canvas:
    def __init__(self,height):
        self.h=height
        self.fig=plt.figure(figsize=(183/25.4,height/25.4),dpi=170)
        self.ax=self.fig.add_axes([0,0,1,1]);self.ax.set(xlim=(0,183),ylim=(height,0));self.ax.axis('off')
        self.texts=[]
    def txt(self,x,y,val,size=7.4,col=INK,align='left',bold=False,**kw):
        ob=self.ax.text(x,y,str(val),ha=align,va='center',fontsize=size,color=col,
                         weight='bold' if bold else 'normal',zorder=10,**kw)
        self.texts.append(ob);return ob
    def line(self,x,y,u,v,col=LIGHT,lw=.5,z=1,style='-'):
        self.ax.plot([x,u],[y,v],color=col,lw=lw,solid_capstyle='butt',zorder=z,ls=style)
    def rect(self,x,y,w,h,color,edge='none',lw=0,z=2):
        self.ax.add_patch(Rectangle((x,y),w,h,facecolor=color,edgecolor=edge,lw=lw,zorder=z))
    def dot(self,x,y,col,shape='o',size=4.4,open=False,lw=1):
        self.ax.plot(x,y,linestyle='none',marker=shape,ms=size,mfc='white' if open else col,mec=col,mew=lw if open else .3,zorder=6)
    def top(self,y,label,let,x=2.2):
        self.txt(x,y,let,10.1,INK,bold=True)
        self.txt(x+6,y,label,8.7,INK,bold=True)
    def axis(self,fn,yt,yb,ticks,show=True,ytick=None):
        for v in ticks:
            x=fn(v);self.line(x,yt,x,yb,'#93A6B2' if v==0 else '#E3E9EC',.62 if v==0 else .42,1)
            if show:self.txt(x,ytick if ytick else yb+3.1,t(v),7.1,MUTE,'center')
    def label(self,y,c):
        self.txt(2.3,y,CNAME[c],7.4,INK,bold=True);self.txt(21.2,y,str(YR[c])+' y',7.0,MUTE,'right')
    def bars(self,x,y,scale,g,h):
        left=right=x
        for k in 'FADN':
            v=g[k]*scale
            if v>=0:self.rect(right,y-h/2,v,h,C[k]);right+=v
            else:self.rect(left+v,y-h/2,-v,h,C[k]);left+=v
    def save(self,i):
        path=FIG/f'Figure{i}'
        self.fig.canvas.draw();renderer=self.fig.canvas.get_renderer()
        boxes=[a.get_window_extent(renderer) for a in self.texts]
        near=[]
        for u,b in enumerate(boxes):
            for v in range(u):
                if b.overlaps(boxes[v]):near.append((self.texts[u].get_text(),self.texts[v].get_text()))
        frame=self.fig.bbox
        qa={'clipped_text': [ob.get_text() for ob,box in zip(self.texts,boxes)
                             if box.x0<frame.x0 or box.y0<frame.y0 or
                                box.x1>frame.x1 or box.y1>frame.y1],
            'text_below_min_pt': [ob.get_text() for ob in self.texts if ob.get_fontsize()<6]}
        assert not qa['clipped_text'] and not qa['text_below_min_pt'],qa
        qa['pairwise_text_overlaps']=near
        qa['tiff_dpi']=600;qa['pdf_type']='TrueType';qa['svg_type']='live text'
        qa['data']= {1:['gaps_per1000'],2:['death_decomposition','wealth_decomposition'],3:['gaps_per1000','simultaneous_per1000'],4:['gaps_per1000','population']}[i]
        for ext in ['pdf','svg','png']:
            self.fig.savefig(path.with_suffix('.'+ext),dpi=600)
        with Image.open(path.with_suffix('.png')) as im:
            rgb=im.convert('RGB')
            rgb.save(path.with_suffix('.tiff'),dpi=(600,600),compression='tiff_lzw')
        write(FOLDER/f'Figure{i}.json',json.dumps(qa,indent=2,ensure_ascii=False))
        self.fig.savefig(FOLDER/f'Figure{i}.png',dpi=165)
        print(i,'Labels',len(boxes),'Overlaps',near[:10],flush=True)
        plt.close(self.fig)

def scale(a,b,l,r):return lambda x:l+(x-a)*(r-l)/(b-a)
def state_header(z,xx,yy):
    for x,k in zip(xx,'FADN'):
        z.txt(x,yy,TITLE[k],7.3,C[k],'right',True)
        z.line(x-13.7,yy+2.7,x,yy+2.7,C[k],1.05)
def fig1():
    z=Canvas(147)
    x=scale(-200,200,25,111)
    xx=[128.5,145.1,160.7,180.1]
    z.txt(2.3,4,'Cohort',7.6,INK,bold=True)
    z.txt(68,4,'Difference per 1000 participants',7.8,INK,'center',True)
    state_header(z,xx,4)
    for j,ct in enumerate(CT):
        y=12.4+42*j
        z.top(y,NAMES[ct],chr(65+j))
        z.axis(x,y+4,y+35,[-200,-100,0,100,200],True,y+38.3)
        for l,c in enumerate(CO):
            yy=y+8.3+7.65*l
            g=G.loc[c,ct,'natural']
            z.label(yy,c)
            z.bars(x(0),yy,x(1)-x(0),g,4.85)
            for u,k in zip(xx,'FADN'):z.txt(u,yy,n(g[k],True),7.7,C[k],'right',k=='N')
        if j<2:z.line(116,y+37,180.3,y+37,LIGHT,.55)
    z.txt(2.3,143,'Left of zero, fewer people in the first group',7.3,MUTE)
    z.txt(180,143,'Right of zero, more people in the first group',7.3,MUTE,'right')
    z.save(1)

def fig2():
    z=Canvas(159)
    z.dot(4,4.4,GREY,'o',4.4,True);z.txt(7.2,4.4,'Natural course',7.5)
    z.dot(37,4.4,INK,'o',4.4);z.txt(40.2,4.4,'No competing death',7.5)
    z.txt(180,4.4,'Combined risk difference per 1000',7.7,INK,'right',True)
    x=scale(0,130,25,96);u=scale(-20,72,107,149)
    for j,ct in enumerate(CT[:2]):
        y=13+46*j
        z.top(y,NAMES[ct],chr(65+j))
        z.txt(142.5,y,'Change in the gap (95% CI)',7.8,INK,'center',True)
        z.axis(x,y+4.5,y+36,[0,30,60,90,120],True)
        z.axis(u,y+4.5,y+36,[-20,0,20,40,60],True)
        for l,c in enumerate(CO):
            yy=y+8.5+l*7.8
            z.label(yy,c)
            r=MORT.loc[c,ct]
            z.line(x(r.C),yy-1,x(r.C0),yy+1,INK,1.)
            z.dot(x(r.C),yy-1,GREY,'o',4.1,True)
            z.dot(x(r.C0),yy+1,INK,'o',4.2)
            z.txt(x(r.C)-1.7,yy-1,n(r.C),7.1,GREY,'right',bbox=dict(fc='white',ec='none',pad=0.35))
            z.txt(x(r.C0)+1.7,yy+1,n(r.C0),7.1,INK,'left',True)
            z.line(u(r.incC_lo),yy,u(r.incC_hi),yy,INK,.95)
            z.dot(u(r.incC),yy,INK,'s',4.1)
            z.txt(180.2,yy,ci(r,'incC',sep='.'),7.2,INK,'right')
    z.line(2.3,102.9,180.2,102.9,LIGHT,.6)
    z.top(109,'Contribution to the increase in the wealth gap per 1000','C')
    z.txt(179.7,109,'Self-care share',7.7,C['A'],'right',True)
    raxis=scale(0,60,25,119)
    z.axis(raxis,114,145.5,[0,10,20,30,40,50,60])
    for l,c in enumerate(CO):
        yy=118+l*7.9;z.label(yy,c);r=SHARE.loc[c]
        z.rect(raxis(0),yy-2.3,raxis(r.incA)-raxis(0),4.6,C['A'])
        z.rect(raxis(r.incA),yy-2.3,raxis(r.incC)-raxis(r.incA),4.6,C['F'])
        z.txt(134.5,yy,n(r.incA),7.8,C['A'],'right',True)
        z.txt(149,yy,n(r.incF),7.8,C['F'],'right',True)
        z.txt(179.7,yy,n(r.share_pct)+'%',8.8,C['A'],'right',True)
    z.rect(25,153,3.2,2.3,C['A']);z.txt(30,154.2,'Severe self-care difficulty first',7.4)
    z.rect(84,153,3.2,2.3,C['F']);z.txt(89,154.2,'Fracture first',7.4)
    z.txt(134.5,148.9,'Self-care',7.2,C['A'],'right',True)
    z.txt(149.8,148.9,'Fracture',7.2,C['F'],'right',True)
    z.save(2)

def fig3():
    z=Canvas(164)
    z.dot(3.7,4.3,GREY,'o',4.0,True);z.txt(7,4.3,'Natural course',7.6)
    z.dot(41.5,4.3,P['A'],'o',4.6);z.txt(45.1,4.3,'A   Age alignment',7.6,P['A'],bold=True)
    z.dot(83.5,4.3,P['B'],'D',4.4);z.txt(87.1,4.3,'B   Clinical targets',7.6,P['B'],bold=True)
    z.txt(180.2,4.3,'Differences per 1000',7.7,INK,'right',True)
    z.line(2.3,9,180.2,9,LIGHT,.6)
    z.top(14.3,'Signed gaps before and after each strategy','A')
    z.top(14.3,'Self-care reduction minus fracture reduction','B',x=94)
    z.txt(34,20.1,'Self-care difficulty',7.8,C['A'],'center',True)
    z.txt(72.5,20.1,'Fracture',7.8,C['F'],'center',True)
    z.txt(138.5,20.1,'Difference in reductions (simultaneous 95% CI)',7.5,INK,'center')
    xa=scale(-15,90,17.6,52)
    xf=scale(-10,35,58.3,88.6)
    xp=scale(-5,55,96.5,145.7)
    z.line(92,11,92,154.2,LIGHT,.55)
    for j,ct in enumerate(CT[:2]):
        y=27.5+j*66.2
        z.txt(2.3,y,NAMES[ct],8.3,INK,bold=True)
        z.txt(138,y,'Positive values indicate a larger decrease in self-care difficulty',7.15,MUTE,'center')
        z.axis(xa,y+4.5,y+54.8,[0,30,60,90])
        z.axis(xf,y+4.5,y+54.8,[-10,0,10,20,30])
        z.axis(xp,y+4.5,y+54.8,[0,10,20,30,40,50])
        for l,c in enumerate(CO):
            yy=y+10.5+l*12.8
            z.txt(2.3,yy-1.9,CNAME[c],7.3,INK,bold=True)
            z.txt(2.3,yy+2,str(YR[c])+' years',7.0,MUTE)
            pre=G.loc[c,ct,'natural']
            if l:
                z.line(2.3,yy-6.35,89,yy-6.35,'#E8EEF0',.5)
                z.line(95,yy-6.35,180,yy-6.35,'#E8EEF0',.5)
            for p,dy,marker in [('A',-2.4,'o'),('B',2.4,'D')]:
                r=G.loc[c,ct,p];ss=SIM.loc[c,ct,p]
                u=yy+dy
                for k,fn in [('A',xa),('F',xf)]:
                    # A small vertical separation keeps nearly unchanged estimates visible.
                    tiny=abs(fn(pre[k])-fn(r[k]))<1.7
                    h1=u-(.88 if tiny else 0);h2=u+(.88 if tiny else 0)
                    z.line(fn(pre[k]),h1,fn(r[k]),h2,P[p],1)
                    z.dot(fn(pre[k]),h1,GREY,'o',3.7,True,.9)
                    z.dot(fn(r[k]),h2,P[p],marker,4.25 if p=='A' else 3.9)
                z.line(xp(ss.sim_lo),u,xp(ss.sim_hi),u,P[p],1.04)
                z.dot(xp(ss['diff']),u,P[p],marker,4.7 if p=='A' else 4.2)
                z.txt(180.2,u,ci(ss,'diff',sim=True,sep='.'),7.35,P[p],'right',False)
        if not j:z.line(2.3,y+61.9,180.2,y+61.9,LIGHT,.65)
    z.txt(2.3,159.5,'Separate scales for self-care and fracture',7.3,MUTE)
    z.txt(180.2,159.5,'Intervals cover eight comparisons within each strategy',7.3,MUTE,'right')
    z.save(3)

def fig4():
    z=Canvas(185)
    z.top(4.3,'Residual differences per 1000 participants','A')
    z.txt(180,4.4,'A   Age alignment       B   Clinical targets',7.5,INK,'right',True)
    x=scale(-180,180,26,109)
    xx=[128.5,145.1,160.7,180.1]
    state_header(z,xx,11)
    z.txt(2.3,11,'Cohort',7.5,INK,bold=True)
    z.txt(67.5,11,'First group minus reference',7.6,MUTE,'center')
    for j,ct in enumerate(CT[:2]):
        y=18.7+50.9*j
        z.txt(2.3,y,NAMES[ct],8.2,INK,bold=True)
        z.axis(x,y+3.8,y+43.5,[-160,-80,0,80,160],True,y+46.5)
        for l,c in enumerate(CO):
            yy=y+8.8+l*9.9
            z.txt(2.3,yy,CNAME[c],7.5,INK,bold=True)
            for p,dy in [('A',-1.98),('B',1.98)]:
                r=G.loc[c,ct,p]
                z.txt(21.8,yy+dy,p,7.2,INK,'center',True)
                z.bars(x(0),yy+dy,x(1)-x(0),r,2.95)
                for u,k in zip(xx,'FADN'):
                    z.txt(u,yy+dy,n(r[k],True),7.3,C[k],'right',k==('N' if ct=='wealth' else 'F'))
            if l<3:z.line(2.3,yy+4.95,180.2,yy+4.95,'#E4EBEE',.42)
    z.line(2.3,120.5,180.2,120.5,LIGHT,.65)
    z.top(126,'First events in the lowest wealth quarter, thousands','B')
    for xx,label,cc in [(2.6,'Excess under the natural course',LIGHTGREY),(68,'Fewer under A',P['A']),(105,'Fewer under B',P['B'])]:
        z.rect(xx,130.3,3,2.3,cc)
        z.txt(xx+4.6,131.4,label,7.3)
    z.txt(180.1,131.4,'Separate scales',7.2,MUTE,'right')
    for i,(c,cap) in enumerate(zip(CO,[1000,1500,9000,90])):
        anchor=2.1+i*45.0
        l=anchor+9.5;right=anchor+42.1;floor=176.2
        y=scale(0,cap,floor,144)
        lab=['SHARE, 8 y','USA, 8 y','China, 9 y','England, 4 y'][i]
        z.txt(anchor+22.5,138.5,lab,7.9,INK,'center',True)
        for tick in np.linspace(0,cap,4 if i else 3):
            z.line(l-0.4,y(tick),right,y(tick),LIGHT if tick else '#98A8B5',.5)
            z.txt(l-1.2,y(tick),num(tick),7.0,MUTE,'right')
        for j,yr in enumerate([2026,2040]):
            x0=l+7.6+j*16.8
            z.txt(x0,180.5,str(yr),7.2,INK,'center')
            r=POP.loc[c,yr,'A'];b=POP.loc[c,yr,'B']
            for k,(val,color) in enumerate([(r.excess_C,LIGHTGREY),(r.averted_C,P['A']),(b.averted_C,P['B'])]):
                z.rect(x0+4.4*(k-1)-1.85,y(val/1000),3.7,floor-y(val/1000),color)
    z.save(4)

if __name__=='__main__':
    with mpl.rc_context(PLOT_SETTINGS):
        for k in (sys.argv[1:] or ['1','2','3','4']):globals()['fig'+k]()
