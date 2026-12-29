# Supplementary Figure 26: drug resistance
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'; DATA=INP+'/amr/figdata.pkl'
# supplementary figure: repeats and drug concentrations in M. tuberculosis (reads figdata.pkl made by analysis/31)
import pickle,numpy as np,pandas as pd,sys
sys.path.insert(0,SRC); import natfig as nf; nf.style(); plt=nf.plt; mpl=nf.mpl
F=pickle.load(open(DATA,'rb')); MM=nf.MM; WW,HH=180,122; fig=plt.figure(figsize=(WW*MM,HH*MM)); FIN,ISO,OR,GR=nf.FIN,nf.ISO,nf.MAG,nf.GREY
ax_=lambda x,y,w,h: fig.add_axes([x/WW,1-(y+h)/HH,w/WW,h/HH])
a=ax_(16,10,38,38); nf.letter(a,'a',dx=-26); R=F['RS']; R=R[R.change=='any']; p=np.sort(np.clip(R.p.values,1e-300,1)); e=-np.log10((np.arange(len(p))+.5)/len(p)); a.plot([0,4.2],[0,4.2],color=GR,lw=.6,ls=(0,(4,3))); a.scatter(e,-np.log10(p),s=4,color=FIN,lw=0); a.set_xlabel('Expected −log$_{10}$ p'); a.set_ylabel('Observed −log$_{10}$ p'); a.set_xlim(0,4.3); a.set_ylim(0,14)
b=ax_(76,10,42,38); nf.letter(b,'b',dx=-28); M=F['MP']; x0=0; tk=[]
for k,(gq,col) in enumerate((('7 copies',OR),('5 copies',OR),('Other frameshift',FIN))):
    q=M[M.group==gq]
    for r in q.itertuples(): b.plot([k-.22,k+.22],[2**r.rel,2**r.own],color=col,lw=.5,alpha=.65 if gq!='Other frameshift' else .35); b.plot([k-.22],[2**r.rel],'o',ms=2.4,mfc='white',mec=col,mew=.6); b.plot([k+.22],[2**r.own],'o',ms=2.4,color=col,mew=0)
    tk.append(f'{gq}\n({len(q)})')
nf.logt(b,'y',[.015,.03,.06,.12,.25,.5,1]); b.set_xticks(range(3)); b.set_xticklabels(tk); b.set_ylabel('Bedaquiline MIC (mg l$^{-1}$)'); b.plot([],[],'o',ms=2.4,mfc='white',mec='#444444',mew=.6,label='closest relatives'); b.plot([],[],'o',ms=2.4,color='#444444',mew=0,label='with the change'); b.legend(loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2)
c=ax_(140,10,36,38); nf.letter(c,'c',dx=-26); H=F['HT']; H=H[H.origins_in_tract>0].set_index('gene').loc[['glpK','Rv0678','pepQ','mmpL5']]
c.plot(1000*H.origins_in_tract/H.tract_bp,range(4),'o',ms=4,color=OR,label='in the tract'); c.plot(1000*H.origins_elsewhere/(H.length-H.tract_bp),range(4),'o',ms=4,mfc='white',mec=FIN,label='rest of the gene')
for i,g in enumerate(H.index): c.plot([1000*H.origins_elsewhere[g]/(H.length[g]-H.tract_bp[g]),1000*H.origins_in_tract[g]/H.tract_bp[g]],[i,i],color='#CFCFCF',lw=.8,zorder=0)
nf.logt(c,'x',[1,10,100,1000,10000],['1','10','100','1,000','10,000']); c.set_xlim(.8,40000); c.set_yticks(range(4)); c.set_yticklabels(['$\\it{%s}$'%g for g in H.index]); c.set_ylim(3.5,-.5); c.set_xlabel('Frameshift origins per kb'); c.legend(loc='lower center',bbox_to_anchor=(.45,1.0),ncol=2,columnspacing=.8)
d=ax_(34,70,92,44); nf.letter(d,'d',dx=-54); L=F['LM']; full=dict(AMI='Amikacin',BDQ='Bedaquiline',CFZ='Clofazimine',DLM='Delamanid',EMB='Ethambutol',ETH='Ethionamide',INH='Isoniazid',KAN='Kanamycin',LEV='Levofloxacin',LZD='Linezolid',MXF='Moxifloxacin',RIF='Rifampicin',RFB='Rifabutin'); ds=sorted(full,key=lambda k:full[k])
for gq,col,mk,off,lab in (('glpK repeat, frame shifted',OR,'o',-.25,'repeat, frame shifted'),('glpK repeat, frame kept',ISO,'s',0,'repeat, frame kept'),('glpK other loss of function',FIN,'^',.25,'other loss of function')):
    t=L[L.group==gq].set_index('drug').loc[ds]; nf.forest(d,t.fold,t.low,t.high,np.arange(len(ds))+off,col,m=mk,fill=(t.p<.05/39).values,ms=2.8,lw=.7); d.plot([],[],mk,color=col,ms=2.8,label=f'{lab} ({int(t.isolates.iloc[0])})')
d.axvline(1,color=GR,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(d,'x',[.5,1,2,4]); d.set_xlim(.45,6); d.set_yticks(range(len(ds))); d.set_yticklabels([full[k] for k in ds]); d.set_ylim(len(ds)-.4,-.6); d.set_xlabel('MIC relative to isolates without a change in $\\it{glpK}$'); d.legend(loc='center left',bbox_to_anchor=(1.01,.5))
finish(fig,'Supplementary_Figure_26_drug_resistance',dpi=500)
