# Supplementary Figure 17: gains and losses of repeat units by species, function and unit
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
d_=load('genes_and_repeats'); FN,RT=d_['functions'],d_['rates']; CS=load('changes_by_species')['ratio']; HH=196; fig=plt.figure(figsize=(nf.W,HH*nf.MM))
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
from matplotlib.colors import LinearSegmentedColormap,Normalize
cm=LinearSegmentedColormap.from_list('d',['#B3364A','#EE9CA1','#F4F2F7','#A79FD3','#3B2F63']); nr=Normalize(-2,2)
# a: classes by species
o=FN[(FN.source=='Gene class')&(FN.repeats=='all')&(FN.species_compared>=3)].sort_values('ratio'); SP=['S_aureus','S_pneumoniae','N_meningitidis','N_gonorrhoeae','H_influenzae','K_pneumoniae','A_baumannii','P_aeruginosa']; a=ax_(48,26,46,82)
for i,c in enumerate(o.name):
    for j,s in enumerate(SP):
        v=CS.get((s,c))
        if v is None or v[1]<5: a.text(j,i,'–',ha='center',va='center',fontsize=6,color=nf.GREY); continue
        l=np.log2(max(v[0],.125)); a.add_patch(plt.Rectangle((j-.5,i-.5),1,1,fc=cm(nr(l)),ec='white',lw=.6)); a.text(j,i,f'{v[0]:.1f}',ha='center',va='center',fontsize=5,color='white' if abs(l)>1.35 else nf.INK)
a.set_xlim(-.5,7.5); a.set_ylim(len(o)-.5,-.5); a.xaxis.tick_top(); a.set_xticks(range(8),[it(s.replace('_','. ')) for s in SP],rotation=45,ha='left',rotation_mode='anchor'); a.set_yticks(range(len(o)),o.name.str.replace('Hypothetical or uncharacterized','Unknown function').str.replace('Restriction-mod','Restriction–mod').str.replace('Toxin-anti','Toxin–anti').str.replace('Outer membrane, iron uptake','Outer membrane, iron').str.replace('Pili, adhesins, autotransporters','Pili, adhesins').str.replace('Replication, repair, recombination','Replication, repair').str.replace('Other lipoproteins, membrane','Other membrane proteins').str.replace('Sugar polymers: LPS, capsule','LPS, capsule')); a.tick_params(length=0); [s.set_visible(False) for s in a.spines.values()]
c=fig.add_axes([52/180,1-116/HH,38/180,2/HH]); cb=fig.colorbar(mpl.cm.ScalarMappable(nr,cm),cax=c,orientation='horizontal'); cb.set_ticks([-2,-1,0,1,2],labels=['¼','½','1','2','4']); cb.outline.set_visible(False); c.set_title('Recent changes, observed / expected',fontsize=6,pad=2); c.tick_params(length=1.5)
# b: pathways that pass
v=FN[FN.source.isin(['KEGG pathway','Broad pathway'])&(FN.q<.05)&(FN.genes>=25)].sort_values('ratio').drop_duplicates('ratio'); b=ax_(137,12,40,100); y=np.arange(len(v)); nf.rowbands(b,len(v)); nf.forest(b,v.ratio,v.ratio_low,v.ratio_high,y,nf.FIN,'o',ms=3); [b.plot(.0735,i,'<',ms=2.6,color=nf.FIN,mew=0,clip_on=False) for i,u in zip(y,v.ratio_low) if u<.07]; b.set_ylim(len(v)-.4,-.6); b.set_yticks(y,v.name.str.replace('Phenylalanine, tyrosine and tryptophan biosynthesis','Aromatic amino acid synthesis').str.replace('Valine, leucine and isoleucine','Branched-chain amino acid')); b.tick_params(axis='y',length=0); nf.logt(b,'x',[.1,.3,1,3]); b.set_xlim(.07,8); one(b); b.set_xlabel('Recent changes, observed / expected')
# c: balance of gains and losses by class
w=FN[(FN.source=='Gene class')&(FN.repeats=='all')&(FN.species_compared>=3)&(FN.losses+FN.gains>=60)].sort_values('ratio'); c_=ax_(48,130,40,56); y=np.arange(len(w)); nf.rowbands(c_,len(w)); nf.forest(c_,w.balance,w.balance_low,w.balance_high,y,nf.FIN,'o',fill=(w.q_balance<.05).values,ms=3); c_.set_ylim(len(w)-.4,-.6); lb=dict(zip(o.name,[t.get_text() for t in a.get_yticklabels()])); c_.set_yticks(y,[lb[n] for n in w.name]); c_.tick_params(axis='y',length=0); nf.logt(c_,'x',[.25,.5,1,2,4],['0.25','0.5','1','2','4']); c_.set_xlim(.15,4.5); one(c_); c_.set_xlabel('Gains relative to losses,\nadjusted for repeat type and length')
# d: gains among changes for longer units
d=ax_(120,130,54,56); CO={'2 bp':(nf.FIN,'o'),'3 bp':(nf.MAG,'s'),'4 bp':(nf.ATc,'^'),'5-9 bp':(nf.GCc,'D')}
for j,(k,(cl,m)) in enumerate(CO.items()): q=RT[RT.repeat_type==k]; d.plot(q.units+(j-1.5)*.07,100*q.share_of_gains,color=cl,marker=m,ms=3.6,lw=.9,mew=0,label=k.replace('-','–')); d.vlines(q.units+(j-1.5)*.07,100*q.share_low,100*q.share_high,color=cl,lw=.6)
d.axhline(50,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); d.set_ylim(0,100); d.set_xticks(sorted(set(RT[RT.repeat_type.isin(CO)].units))); d.set_xlabel('Units in the repeat'); d.set_ylabel('Gains among changes (%)'); d.legend(title='Unit length',title_fontsize=6,loc='upper left',ncol=2,alignment='left')
for l,x,y_ in (('a',2,5),('b',98,5),('c',2,126),('d',104,126)): fig.text(x/180,1-y_/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_17_gains_and_losses')
