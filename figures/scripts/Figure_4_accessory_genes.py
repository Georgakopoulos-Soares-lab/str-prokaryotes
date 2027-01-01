# Figure 4: accessory genes
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'
nf.style(); HH=120; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); FIN,NEW,OR,GY='#3B2F63','#8F86C9','#E35D6A','#8A8A8A'
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
A=pickle.load(open(SCR+'/acc_final.pkl','rb')); G=A['genus']; C=A['comp']; S=A['spr'][A['spr'].clus=='50']; RL=[('Array','STR loci (5–9 bp)'),('G/C tract','G/C tracts'),('A/T tract','A/T tracts'),('6 or 9 bp unit','6 or 9 bp units'),('5, 7 or 8 bp unit','5, 7 or 8 bp units'),('2 or 4 bp unit','2 or 4 bp units'),('3 bp unit','3 bp units')]
def one(a): a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.tick_params(axis='y',length=0)
a=ax_(31,11,54,40)
for i,(k,l) in enumerate(RL):
    for c,cc,m,d in (('Accessory',OR,'o',.16),('Unnamed',GY,'D',-.16)): z=G[(G.rep==k)&(G.cls==c)].iloc[0]; nf.forest(a,[z.ratio],[z.lo],[z.hi],[6-i+d],cc,m,ms=3.2 if m=='o' else 2.8,label={'Accessory':'accessory','Unnamed':'no known function'}[c] if i==0 else None)
nf.logt(a,'x',[1,2,4]); a.set_xlim(.72,6.4); a.set_ylim(-.6,6.6); a.set_yticks(range(7),[l for _,l in RL][::-1]); one(a); a.set_xlabel('Repeats per base relative to\nconserved genes, 227 genera'); a.legend(loc='lower center',bbox_to_anchor=(.35,1.0),ncol=2)
# c twelve species
SP=[c for c in S[S.rep=='Array'].sort_values('ratio').case]; ab=lambda c:'$\\it{'+c.replace(' group','').split()[0][0]+'.\\ '+c.replace(' group','').split()[1]+'}$'
c=ax_(31,67,54,41)
for i,s_ in enumerate(SP):
    for k,cc,m in (('Array',FIN,'o'),('G/C tract',OR,'s')):
        z=S[(S.case==s_)&(S.rep==k)].iloc[0]; c.plot([z.ratio],[i+(.16 if k=='Array' else -.16)],m,ms=3.2,color=cc,mew=0,label={'Array':'STR loci','G/C tract':'G/C tracts'}[k] if i==0 else None,zorder=3)
c.set_yticks(range(12),[ab(x) for x in SP]); c.set_ylim(-.7,11.7); nf.logt(c,'x',[1,3,10,30]); c.set_xlim(.6,34); one(c); c.set_xlabel('Repeats per base,\naccessory / core genes'); c.legend(loc='lower center',bbox_to_anchor=(.4,1.0),ncol=2); c.yaxis.grid(True,lw=.3,color='#EAEAEA'); c.set_axisbelow(True)
# d share of loci that vary
V=pd.read_pickle(SCR+'/species_var.pkl'); V['var']=V.alleles>1; t=V.groupby(['case','core50'])['var'].mean().unstack(); d=ax_(116,67,60,41)
for i,s_ in enumerate(SP): d.plot([100*t.loc[s_,True],100*t.loc[s_,False]],[i,i],color='#CFCFCF',lw=.9,zorder=1); d.plot(100*t.loc[s_,True],i,'o',ms=3.2,mfc='white',mec=FIN,mew=.9,label='core' if i==0 else None,zorder=3); d.plot(100*t.loc[s_,False],i,'o',ms=3.2,color=OR,mew=0,label='accessory' if i==0 else None,zorder=3)
d.set_yticks(range(12),[ab(x) for x in SP]); d.tick_params(axis='y',length=0); d.yaxis.grid(True,lw=.3,color='#EAEAEA'); d.set_axisbelow(True); d.set_ylim(-.7,11.7); d.set_xlim(0,45); d.set_xticks([0,10,20,30,40]); d.set_xlabel('Repeat loci that vary\nbetween strains (%)'); d.legend(loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2)
# e share of the accessory genome
e=ax_(116,11,60,40); T8,TV,ash=A['T8'],A['TV'],A['ash']; x=S[S.rep=='Array'].set_index('case'); its=[('Coding sequence',np.average(ash),None),('STR loci in genes',None,x.acc_per_genome.sum()/(x.acc_per_genome.sum()+x.core_per_genome.sum())),('Variable loci',None,TV.acc.sum()/TV['size'].sum()),('Switched genes',None,T8.acc.sum()/T8['size'].sum())]
vals=[100*ash.median(),100*(x.acc_per_genome/(x.acc_per_genome+x.core_per_genome)).median(),100*(TV.acc/TV['size']).median(),100*(T8.acc/T8['size']).median()]; per=[100*ash,100*(x.acc_per_genome/(x.acc_per_genome+x.core_per_genome)),100*TV.acc/TV['size'],100*T8.acc/T8['size']]; rg=np.random.default_rng(1)
for i,(v,p_) in enumerate(zip(vals,per)): e.plot(p_.values,3-i+np.linspace(-.24,.24,len(p_)),'o',ms=2.8,color=GY if i==0 else OR,alpha=.6,mew=0); e.plot([v,v],[3-i-.33,3-i+.33],color=nf.INK,lw=1.4)
e.set_yticks([3,2,1,0],['Coding sequence','STR loci in genes','Variable loci','Switched genes']); e.tick_params(axis='y',length=0); e.set_xlim(-2,102); e.set_xticks([0,50,100]); e.set_ylim(-.6,3.6); e.set_xlabel('Share in accessory genes,\ntwelve species (%)')
for l,x_,y_ in (('a',2,5),('c',2,60),('d',90,60),('b',90,5)): fig.text(x_/180,1-y_/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Figure_4_accessory_genes')
