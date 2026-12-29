# Supplementary Figure 13: evolved clones and natural strains
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_13_evolution_details'))
h=LT['h']; r2=LT['r2']; pol=LT['pol']; out_=LT['out']; d4=LT['d4']
h=h if 'tlen' in getattr(h,'columns',[]) else None; print(None if h is None else h.shape)
if h is None: h=LT['D1'][(LT['D1'].src=='LTEE')&(LT['D1'].bgx=='MMR-')]; print('using first steps',len(h))
fig=plt.figure(figsize=(nf.W,150*nf.MM)); g1_=fig.add_gridspec(1,3,left=.075,right=.985,top=.95,bottom=.69,wspace=.45); g2_=fig.add_gridspec(1,2,left=.235,right=.985,top=.57,bottom=.08,wspace=.33,width_ratios=[1,1.05]); ax=[fig.add_subplot(g1_[i]) for i in range(3)]+[fig.add_subplot(g2_[i]) for i in range(2)]
for at,c_,m_,l_ in ((False,nf.GCc,'D','G/C tracts'),(True,nf.ATc,'o','A/T tracts')):
    d=h[(h['at']==at)&h.tlen.between(5,9)]; g_=d.groupby('tlen').delta.agg([lambda x:(x>0).sum(),'size']); g_.columns=['e','n']; ci=np.array([stats.binomtest(int(e),int(n)).proportion_ci(method='wilson') for e,n in g_.values]); f_=g_.e/g_.n; print(l_,g_.T.to_string())
    ax[0].errorbar(g_.index+(-.07 if at else .07),100*f_,yerr=[100*(f_-ci[:,0]),100*(ci[:,1]-f_)],fmt=m_+'-',color=c_,ms=3.2,lw=.8,elinewidth=.7,label=l_)
ax[0].axhline(50,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); ax[0].set_ylim(-2,108); ax[0].set_yticks([0,25,50,75,100]); ax[0].set_xticks(range(5,10)); ax[0].set_xlabel('Ancestral tract length (bp)'); ax[0].set_ylabel('Expansions among\nfirst changes (%)'); ax[0].legend(loc='lower left')
off=d4.groupby('time').cumcount()*1.4-.7; ax[1].plot(d4.time/1e3+off,d4.L,'o',color='#C08A1E',ms=3.2); ax[1].set_ylim(4,13); ax[1].set_yticks(range(4,14,2)); ax[1].set_xlabel('Generations (thousands)'); ax[1].set_ylabel('Poly-C tract in $\\it{yfaL}$ (bp),\npopulation Ara−4'); ax[1].margins(x=.05)
sim_=LT['sim']; xk=np.arange(3); ex_=sim_.mean(0); q_=np.percentile(sim_,[2.5,97.5],axis=0); ax[2].errorbar(xk-.1,ex_,yerr=[ex_-q_[0],q_[1]-ex_],fmt='o',mfc='white',mec=nf.GREY,color=nf.GREY,ms=3.6,elinewidth=.8,label='Expected, 95% range'); ax[2].plot(xk+.1,LT['O_'],'s',color=nf.ACC,ms=3.6,label='Observed'); ax[2].set_xticks(xk,['2 or more','3 or more','All 4']); ax[2].set_ylim(0,215); ax[2].set_xlim(-.5,2.5); ax[2].set_xlabel('Repair-deficient populations hit'); ax[2].set_ylabel('Number of tracts'); ax[2].legend(loc='upper right')
nf.forest(ax[3],r2.RR.clip(lower=.006),r2.lo.clip(lower=.006),r2.hi,np.arange(len(r2)),'#5E5E5E','o',np.zeros(len(r2),bool)); ax[3].axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); nf.logt(ax[3],'x',[.01,.1,.5,1,2,5]); ax[3].set_xlim(.0055,9); ax[3].set_yticks(range(len(r2)),[f'{l_} ({int(n_)})' for l_,n_ in zip(r2.label,r2.genes)]); ax[3].set_ylim(-.7,len(r2)-.3); ax[3].set_xlabel('STR changes relative to opportunity'); ax[3].tick_params(axis='y',length=0)
ST={'Chlamydia trachomatis':('#8F86C9','o'),'Escherichia coli':('#1F8A7D','D'),'Mycoplasma gallisepticum':('#E35D6A','s'),'Mycoplasma genitalium':('#3B2F63','^')}; rng=np.random.default_rng(3); natS=[]
for j,(o_,(c_,m_)) in enumerate(ST.items()):
    dv=out_.set_index('org').loc[o_,'med_div']; X_=[];Y_=[];lo_=[];hi_=[]
    for L_ in (6,7,8,9):
        d=pol[(pol.k==1)&(pol.org==o_)&(pol.len==L_)]; a_=np.array([(sum(c for v2,c in r.dist if v2!=r.len),r.n-1) for r in d.itertuples()]); bs=[(lambda q:q[0]/q[1])(a_[rng.integers(0,len(a_),len(a_))].sum(0)) for _ in range(600)]; X_.append(L_+(j-1.5)*.1); Y_.append(a_[:,0].sum()/a_[:,1].sum()/dv); l,u_=np.percentile(bs,[2.5,97.5]); lo_.append(l/dv); hi_.append(u_/dv); natS.append((o_,L_,len(d),Y_[-1],lo_[-1],hi_[-1]))
    Y_=np.array(Y_); ax[4].errorbar(X_,Y_,yerr=[Y_-lo_,np.array(hi_)-Y_],fmt=m_+'-',color=c_,ms=3.4,lw=.8,elinewidth=.7,mfc=c_ if 'Myco' in o_ else 'white',label=o_[0]+'. '+o_.split()[1])
nf.logt(ax[4],'y',[1,10,100,1000]); ax[4].set_ylim(.2,4000); ax[4].set_xticks([6,7,8,9]); ax[4].set_xlabel('Tract length in reference (bp)'); ax[4].set_ylabel('Length differences per pair\nrelative to point-mutation divergence'); lg=ax[4].legend(loc='upper left',title='Open: mismatch-repair genes present; filled: absent',alignment='left',title_fontsize=6); [t_.set_style('italic') for t_ in lg.get_texts()]
for x_,l,dx in zip(ax,'abcde',(-24,-24,-24,-108,-24)): nf.letter(x_,l,dx=dx)
finish(fig,'Supplementary_Figure_13_evolution_details')
