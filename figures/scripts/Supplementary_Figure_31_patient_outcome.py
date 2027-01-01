# Supplementary Figure 31: repeat changes in H. pylori and M. tuberculosis against the outcome of patients
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
G=pd.read_csv(INP+'/oipA_by_diagnosis.csv'); G=G[G.counted=='yes']; T=pd.read_csv(INP+'/Rv0678_by_outcome.csv',dtype=str,keep_default_na=False)
def wilson(k,n,z=1.959964): p=k/n; c=(p+z*z/2/n)/(1+z*z/n); h=z*np.sqrt(p*(1-p)/n+z*z/4/n/n)/(1+z*z/n); return 100*p,100*max(0,c-h),100*min(1,c+h)
def mh(y,x,s):   # Mantel-Haenszel odds ratio with the Robins-Breslow-Greenland interval
    R=S=PR=PSQR=QS=0
    for g in np.unique(s):
        k=s==g; a=(y&x)[k].sum(); b=(~y&x)[k].sum(); c=(y&~x)[k].sum(); d=(~y&~x)[k].sum(); n=k.sum(); r,t=a*d/n,b*c/n; p,q=(a+d)/n,(b+c)/n; R+=r; S+=t; PR+=p*r; PSQR+=p*t+q*r; QS+=q*t
    v=PR/2/R/R+PSQR/2/R/S+QS/2/S/S; o=R/S; return o,o*np.exp(-1.96*v**.5),o*np.exp(1.96*v**.5)
B=pd.read_csv(INP+'/sabA_sabB_by_diagnosis.csv'); HH=76; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); ax_=lambda x,y,w,h: fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH]); FIN,ISO,OR,GR=nf.FIN,nf.ISO,nf.MAG,nf.GREY
D=[('no disease','No disease'),('gastritis','Gastritis'),('metaplasia','Metaplasia'),('ulcer','Ulcer'),('cancer','Cancer')]
for (x,g,t,lo,hot) in ((20,'oipA',G,48,('ulcer','cancer')),(62,'sabB',B,0,('cancer',))):
    a=ax_(x,11,24,52); nf.rowbands(a,5)
    for i,(d,n) in enumerate(D):
        q=t[(t.diagnosis==d)&t[g].isin(['on','off'])]; k=(q[g]=='on').sum(); p,l,h=wilson(k,len(q)); m=d in hot; nf.forest(a,[p],[l],[h],[i],OR if m else GR,'o' if m else 's'); a.text(100+(100-lo)*.03,i,f'{k}/{len(q):,}',fontsize=5.6,va='center')
    a.set_yticks(range(5),[n for _,n in D] if g=='oipA' else ['']*5); a.set_ylim(4.6,-.6); a.set_xlim(lo,100); a.set_xticks([60,80,100] if lo else [0,50,100]); a.tick_params(axis='y',length=0); a.set_xlabel('Strains with '+it(g)+' on (%)')
b=ax_(113,11,20,52); nf.rowbands(b,6); C=[(g,c,n) for g in('oipA','sabB') for c,n in ((['ulcer','cancer'],'ulcer or cancer'),(['ulcer'],'ulcer'),(['cancer'],'cancer'))]
for i,(g,c,n) in enumerate(C):
    t=G if g=='oipA' else B; q=t[t.diagnosis.isin(c+['gastritis','no disease'])&t[g].isin(['on','off'])]; y=q.diagnosis.isin(c).values; x=(q[g]=='on').values
    for o,s,col,m in ((-.17,q.bioproject.values,FIN,'o'),(.17,(q.bioproject+q.cagA).values,ISO,'s')):
        r=mh(y,x,s); nf.forest(b,[r[0]],[r[1]],[r[2]],[i+o],col,m,fill=[r[1]>1]); b.text(9.6,i+o,f'{r[0]:.2f}',fontsize=5.6,va='center'); print(g,n,m,[round(v,2) for v in r])
b.set_yticks(range(6),[it(g)+', '+n.replace('ulcer or cancer','ulcer\nor cancer') for g,_,n in C]); b.set_ylim(5.6,-.6); nf.logt(b,'x',[.25,1,4]); b.set_xlim(.2,8.6); one(b); b.tick_params(axis='y',length=0); b.set_xlabel('Odds ratio for on'); b.legend([Line2D([],[],marker=m,color=c,ms=3.2,lw=.8) for m,c in (('o',FIN),('s',ISO))],['same study','same study and '+it('cagA')],loc='lower left',bbox_to_anchor=(-.75,1.0),ncols=2,handlelength=1.3,columnspacing=.9)
c=ax_(158,11,14,52); nf.rowbands(c,3)
for i,(r,col,m) in enumerate((('base gained or lost in a run',OR,'o'),('other mutation',FIN,'D'),('no mutation',GR,'s'))):
    q=T[(T.Rv0678==r)&(T.outcome_group!='unknown')]; k=(q.outcome_group=='unfavorable').sum(); p,l,h=wilson(k,len(q)); nf.forest(c,[p],[l],[h],[i],col,m); c.text(114,i,f'{k}/{len(q)}',fontsize=5.6,va='center')
c.set_yticks(range(3),['Base gained\nor lost\nin a run','Other\nmutation','No\nmutation']); c.set_ylim(2.6,-.6); c.set_xlim(0,110); c.set_xticks([0,50,100]); c.tick_params(axis='y',length=0); c.set_xlabel('Patients who died\nor failed treatment (%)')
for l,x,t in (('a',2,20),('b',56,62),('c',94,113),('d',141,158)): fig.text(x/180,1-3.2/HH,l,fontsize=8,fontweight='bold',va='center'); fig.text(t/180,1-3.2/HH,it('M. tuberculosis' if l=='d' else 'H. pylori'),fontsize=7,va='center')
finish(fig,'Supplementary_Figure_31_patient_outcome')
