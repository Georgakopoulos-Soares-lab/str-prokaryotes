# Supplementary Figure 20: TIGR02436 in the human body
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
# Supplementary Figure 8: the family in human-body genomes and metagenomes, and hairpin scores
import os,sys,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
N=INP+'/ncbi'
HB=N+'/hb'; FH=N+'/fhb'; nf.style(); MM=nf.MM; FAM='#3B2F63'; HUM='#8F86C9'; CT='#8A8A8A'
G=pd.read_pickle(HB+'/G.pkl'); Me=pd.read_pickle(HB+'/Me.pkl'); sm=pd.read_pickle(HB+'/sm.pkl'); S=pd.read_pickle(HB+'/S.pkl'); T=pd.read_pickle(HB+'/T.pkl'); F=pd.read_pickle(FH+'/F.pkl'); C=pd.read_pickle(FH+'/C.pkl')
fig=plt.figure(figsize=(180*MM,178*MM)); H=178
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/H,w/180,h/H])
def wil(k,n): p=k/n; z=1.96; d=1+z*z/n; m=(p+z*z/(2*n))/d; r=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/d; return m-r,m+r
a=ax_(30,10,48,38); rows=[]; SI=[('gut','Gut'),('oral','Mouth'),('skin','Skin'),('vaginal','Vagina')]; y=0; tk=[]
for s,l in SI:
    for ph,c,m in (('Bacteroidota',FAM,'o'),('Bacillota',HUM,'s'),(None,CT,'D')):
        d=G[(G.site==s)&((G.ph==ph) if ph else ~G.ph.isin(['Bacteroidota','Bacillota']))]; k,n=int((d.nf>0).sum()),len(d); lo,hi=wil(k,n); a.plot([100*lo,100*hi],[y,y],color=c,lw=.8); a.plot(100*k/n,y,m,ms=3.2,color=c); a.text(103,y,f'{k}/{n:,}',va='center',fontsize=5.5); rows.append((l,ph or 'Other phyla',k,n,k/n,lo,hi)); y+=1
    tk.append(y-2); y+=.6
a.set_yticks(tk); a.set_yticklabels([l for _,l in SI]); a.set_ylim(y-.4,-.8); a.set_xlim(-2,100); a.set_xticks([0,25,50,75,100]); a.set_xlabel('Species with the gene (%)')
for l,c,m in (('Bacteroidota',FAM,'o'),('Bacillota',HUM,'s'),('Other phyla',CT,'D')): a.plot([],[],m,ms=3.2,color=c,label=l)
a.legend(loc='lower center',bbox_to_anchor=(.5,1.0),ncol=3)
b=ax_(116,10,58,38); ST=[('gut','Gut'),('saliva','Saliva'),('oral','Mouth'),('milk','Breast milk'),('vaginal','Vagina'),('skin','Skin'),('nasopharynx','Nasopharynx'),('lung','Lung')]; rg=np.random.default_rng(1); mr=[]
for i,(s,l) in enumerate(ST):
    d=Me[Me.site==s]; x=d.nf.sum()/d.mk.sum(); bs=[(lambda q:q.nf.sum()/q.mk.sum())(d.iloc[rg.integers(0,len(d),len(d))]) for _ in range(1000)]; lo,hi=np.percentile(bs,[2.5,97.5]); b.plot([lo,hi],[i,i],color=HUM,lw=.9); b.plot(x,i,'o',ms=3.6,color=HUM); mr.append((l,len(d),d.study.nunique(),int(d.nf.sum()),d.mk.sum(),x,lo,hi,(d.nf>0).mean())); b.text(.77,i,f'{int((d.nf>0).sum())} of {len(d)}',va='center',fontsize=5.5,ha='right')
b.text(.77,-.95,'Assemblies with it',fontsize=5.5,ha='right',va='center'); b.set_yticks(range(len(ST))); b.set_yticklabels([l for _,l in ST]); b.set_ylim(len(ST)-.4,-1.4); b.set_xlim(-.015,.78); b.set_xticks([0,.2,.4,.6],['0','0.2','0.4','0.6']); b.set_xlabel('Copies per genome equivalent')
c=ax_(16,68,42,38); B=[(1,4,'1–4'),(5,9,'5–9'),(10,19,'10–19'),(20,39,'20–39'),(40,999,'≥40')]; cr=[]
for i,(l,h,n) in enumerate(B): d=sm[(sm['size']>=l)&(sm['size']<=h)]; k=int((d['sum']>0).sum()); lo,hi=wil(k,len(d)); c.bar(i,100*k/len(d),color=HUM,width=.65); c.plot([i,i],[100*lo,100*hi],color=nf.INK,lw=.8); cr.append((n,k,len(d),k/len(d),lo,hi)); c.text(i,4,f'{len(d):,}',ha='center',color='white',fontsize=5.5)
c.set_xticks(range(5)); c.set_xticklabels([q[2] for q in B]); c.set_xlabel('Genomes recovered per gut sample'); c.set_ylabel('Samples with the gene (%)'); c.set_ylim(0,100)
d_=ax_(76,68,42,38); w=S[(S.clusters>0)&(S.n90>=20)]; hs,ed=np.histogram(100*w.share90,np.arange(0,101,10)); d_.bar(ed[:-1]+5,hs,width=9,color=HUM); d_.set_xlabel('Near-complete genomes\nof a species with the gene (%)'); d_.set_ylabel('Gut species'); d_.set_xticks([0,25,50,75,100])
e=ax_(134,68,42,38); xs=np.arange(5,101); 
for v,cl,ls,l in ((F.irs,FAM,'-','Family, complete genomes'),(T[(T.kind=='fam')&T.full].irs,HUM,'-','Family, human body'),(C.irs,'#5A5A5A','-','Control, complete genomes'),(T[(T.kind=='ctl')&T.full].irs,'#A8A8A8','--','Control, human body')): e.plot(xs,[100*(v>=x).mean() for x in xs],color=cl,ls=ls,label=l)
e.axvline(30,color='#BBBBBB',lw=.6,ls=':'); e.set_xlabel('Pairing score of the two sides'); e.set_ylabel('Copies at or above score (%)'); e.set_ylim(0,101); e.set_xlim(5,100); e.legend(loc='upper right')

# reads against assembly
f=ax_(16,126,42,38); RD=pd.read_pickle(HB+'/readcheck.pkl'); KN=[('arm','Arm after or before the gene','#E35D6A','o'),('filled','Edge of the insertion',FAM,'s'),('empty','Site without it',CT,'D')]
f.plot([10,95],[10,95],color='#BBBBBB',lw=.6,ls=(0,(4,3)),zorder=0)
for k,l,c_,m in KN:
    d=RD[(RD.kind==k)&(RD.reads>0)]; f.scatter(d.d,d.common,s=8+9*np.sqrt(d.reads),marker=m,facecolor='none' if k!='arm' else c_,edgecolor=c_,lw=.8,alpha=.75,label=l)
f.set_xlim(10,95); f.set_ylim(10,95); f.set_xlabel('Distance between flanks\nin the assembly (bp)'); f.set_ylabel('Commonest distance\nin the reads (bp)'); lg=f.legend(loc='upper left',bbox_to_anchor=(1.03,1.0),labelspacing=.7); [h.set_sizes([16]) for h in lg.legend_handles]
f.text(1.06,.52,'13 gut samples, 13 Gb of reads\n25 of 29 tests with a read across\n25 of 25 agree with the assembly\n275 of 275 reads have the same distance',transform=f.transAxes,fontsize=6,va='top',linespacing=1.4)
g=ax_(134,126,42,38); Ph=[('Bacteroidota',80.9),('Verrucomicrobiota',75.0),('Planctomycetota',70.5),('Cyanobacteriota',44.0),('Desulfobacterota',37.9),('Campylobacterota',13.7),('Pseudomonadota',13.3),('Bacillota',7.2)]; hp={'Bacteroidota': 52.18, 'Verrucomicrobiota': 34.85, 'Desulfobacterota': 0.0, 'Campylobacterota': 0.0, 'Pseudomonadota': 1.98, 'Bacillota': 9.25, 'Cyanobacteriota': 25.81}
for i,(l,v) in enumerate(Ph):
    g.plot(v,i,'o',ms=3.2,color=FAM)
    if l in hp: g.plot(hp[l],i,'^',ms=3.4,color=HUM)
g.set_yticks(range(len(Ph))); g.set_yticklabels([p[0] for p in Ph]); g.set_ylim(len(Ph)-.4,-.6); g.set_xlim(-3,100); g.set_xticks([0,50,100]); g.set_xlabel('Species with the gene (%)'); g.xaxis.grid(True,lw=.3,color='#E3E3E3'); g.set_axisbelow(True); g.plot([],[],'o',ms=3.2,color=FAM,label='Complete genomes'); g.plot([],[],'^',ms=3.4,color=HUM,label='Human gut'); g.legend(loc='lower center',bbox_to_anchor=(.35,1.0),ncol=2)
for l,x,y0 in (('a',2,5),('b',94,5),('c',2,63),('d',64,63),('e',121,63),('f',2,121),('g',110,121)): fig.text(x/180,1-y0/H,l,fontsize=8,fontweight='bold',va='center')
SRC8=dict(reads=RD[['species','genome','sample','kind','d','reads','common','agree','exact']],phyla=pd.DataFrame([(l,v,hp.get(l)) for l,v in Ph],columns=['phylum','percent_finished','percent_human_gut']),sites=pd.DataFrame(rows,columns=['site','phylum','with_gene','species','share','low','high']),assemblies=pd.DataFrame(mr,columns=['site','assemblies','studies','gene_copies','genome_equivalents','copies_per_genome','low','high','share_with_gene']),samples=pd.DataFrame(cr,columns=['genomes_recovered','samples_with_gene','samples','share','low','high']),species=w.rename(columns=dict(rep='species_genome',sp='species',n='genomes',share='share_all',share90='share_near_complete',n90='near_complete')),scores=pd.DataFrame({'score':xs,**{l:[(v>=x).mean() for x in xs] for v,l in ((F.irs,'family_finished'),(T[(T.kind=='fam')&T.full].irs,'family_human'),(C.irs,'control_finished'),(T[(T.kind=='ctl')&T.full].irs,'control_human'))}}))
finish(fig,'Supplementary_Figure_20_human_body')
