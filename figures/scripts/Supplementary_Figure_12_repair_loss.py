# Supplementary Figure 12: loss of mismatch repair
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
globals().update(load('Supplementary_Figure_12_repair_loss'))
CB={'MMR+':'#8A8A8A','mutT mutator':'#C08A1E','MMR-':'#E35D6A','MMR restored':'#8F86C9'}; MK={'MMR+':'o','mutT mutator':'^','MMR-':'s','MMR restored':'D'}; NMb={'MMR+':'Repair intact','mutT mutator':r'$\it{mutT}$ mutator, repair intact','MMR-':'Mismatch repair lost','MMR restored':'Repair restored'}
def scat(a,c_,yl,leg=False):
    for bg in ('MMR+','mutT mutator','MMR-','MMR restored'):
        d=LC[LC.bg==bg]; a.plot(d.time/1e3,d[c_],MK[bg],ms=2.6,mfc=CB[bg] if bg!='MMR+' else 'white',mec=CB[bg],mew=.5,ls='none',label=NMb[bg],alpha=.9)
    a.set_xlabel('Generations (thousands)'); a.set_ylabel(yl); a.margins(.04)
fig=plt.figure(figsize=(nf.W,112*nf.MM)); gs_=fig.add_gridspec(2,3,left=.075,right=.985,top=.93,bottom=.095,wspace=.42,hspace=.62); ax=[fig.add_subplot(gs_[i//3,i%3]) for i in range(6)]
scat(ax[0],'snp','Point mutations per genome'); scat(ax[1],'str_n','STR changes per genome'); h_,l_=ax[0].get_legend_handles_labels(); fig.legend(h_,l_,loc='upper center',bbox_to_anchor=(.5,.545),ncols=4,markerscale=1.3)
for i,(bg,l) in enumerate((('MMR+','Repair\nintact'),('mutT mutator','mutT\nmutator'),('MMR-','Repair\nlost'))):
    d=rate[(rate.bg==bg)&(rate.gens>=15000)].sort_values('rate10k'); x=i+np.linspace(-.24,.24,len(d)); ax[2].plot(x,d.rate10k,MK[bg],ms=3.6,mfc=CB[bg] if bg!='MMR+' else 'white',mec=CB[bg],mew=.7); ax[2].plot([i-.34,i+.34],[d.rate10k.median()]*2,color=nf.INK,lw=1)
nf.logt(ax[2],'y',[.1,1,10,100]); ax[2].set_ylim(.06,140); ax[2].set_xticks(range(3),['Repair\nintact','$\\it{mutT}$\nmutator','Repair\nlost']); ax[2].set_xlim(-.55,2.55); ax[2].set_ylabel('STR changes per genome\nper 10,000 generations')
for sgn,c_,m_,l_ in ((1,'#E35D6A','o','Expansion'),(-1,'#3B2F63','s','Contraction')):
    k_=(tab['exp'] if sgn>0 else tab['con']).values.astype(float); nt=tab.tracts.values; y_=1e3*k_/nt/4; lo=np.nan_to_num(1e3*stats.chi2.ppf(.025,2*k_)/2/nt/4); hi=1e3*stats.chi2.ppf(.975,2*k_+2)/2/nt/4; q=k_>0
    ax[3].errorbar(tab.index.values[q]+.08*sgn,y_[q],yerr=[y_[q]-lo[q],hi[q]-y_[q]],fmt=m_,ms=3.2,color=c_,elinewidth=.7,label=l_)
nf.logt(ax[3],'y',[.1,1,10,100,1000]); ax[3].set_xlabel('Ancestral tract length (bp)'); ax[3].set_ylabel('First changes per\n1,000 tracts per population'); ax[3].legend(loc='upper left'); ax[3].set_xticks(range(4,10)); ax[3].set_xlim(3.5,9.5)
gg=lambda s,b_,a_=None:(lambda q:(int(q.x.sum()),len(q)))(D1[(D1.src==s)&(D1.bgx==b_)&((D1['at']==a_) if a_ is not None else True)])
grp=[('Intact, neutral lines',)+gg('MAE','MMR+'),('Intact, populations',)+gg('LTEE','MMR+'),('Lost, G/C tracts',)+gg('LTEE','MMR-',False),('Lost, A/T tracts',)+gg('LTEE','MMR-',True),('Lost, longer units',2,28)]; print(grp)
for i,(n_,e,n) in enumerate(grp): lo,hi=stats.binomtest(e,n).proportion_ci(method='wilson'); nf.forest(ax[4],[100*e/n],[100*lo],[100*hi],[4-i],CB['MMR+'] if i<2 else CB['MMR-'],'o' if i<2 else 's')
ax[4].axvline(50,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); ax[4].set_yticks(range(5),[f'{g_[0]}\n(n = {g_[2]})' for g_ in grp][::-1]); ax[4].set_xlim(-3,103); ax[4].set_xticks([0,25,50,75,100]); ax[4].set_ylim(-.5,4.5); ax[4].set_xlabel('First changes that are expansions (%)'); ax[4].tick_params(axis='y',length=0)
p=ax[4].get_position(); ax[4].set_position([p.x0+.05,p.y0,p.width-.05,p.height])
st=LT['a2_'].copy(); st.index=list(LT['a2_'].clone.str.split('_').str[-1]); early=st[st.time<=10000]; a=ax[5]; a.plot(early.time/1e3,early.str_n,'o',ms=2.8,mfc='white',mec=nf.GREY,mew=.6)
for lab,ids,c_ in (('Lineage 1',['7178A','11830','11832','11036','11335'],'#6A5FB0'),('Lineage 2',['7178B','11831','11833','11035','11333'],'#E35D6A')):
    d=st.loc[ids]; a.plot(d.time/1e3,d.str_n,'-',color=c_,lw=.9); r_=(d.bg=='MMR restored').values; a.plot(d.time[~r_]/1e3,d.str_n[~r_],'s',color=c_,ms=3.2); a.plot(d.time[r_]/1e3,d.str_n[r_],'D',mfc='white',mec=c_,mew=.9,ms=3.6)
    a.text(24 if '1' in lab else 33,(118 if '1' in lab else 78),lab,color=c_,fontsize=6,ha='right' if '1' in lab else 'left')
from matplotlib.lines import Line2D
a.legend([Line2D([],[],marker='s',ls='',color='#555555',ms=3.2),Line2D([],[],marker='D',ls='',mfc='white',mec='#555555',ms=3.4)],[r'four $\it{mutL}$ copies (repair off)','back to three (repair on)'],loc='upper left',bbox_to_anchor=(0,1.1)); a.set_xlim(-2,53); a.set_ylim(-6,178); a.set_xlabel('Generations (thousands)'); a.set_ylabel('STR changes per genome\n(population Ara−2)')
for x_,l in zip(ax,'abcdef'): nf.letter(x_,l,dx=-24 if l!='e' else -52)
finish(fig,'Supplementary_Figure_12_repair_loss')
