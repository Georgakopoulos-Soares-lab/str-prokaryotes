# Supplementary Figure 21: accessory genes in detail
import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
N=INP+'/ncbi'; SCR=N+'/scr'; FH=N+'/fhb'; HB=N+'/hb'
nf.style(); HH=212; fig=plt.figure(figsize=(nf.W,HH*nf.MM)); FIN,NEW,OR,GY='#3B2F63','#8F86C9','#E35D6A','#8A8A8A'
def ax_(x,y,w,h): return fig.add_axes([x/180,1-(y+h)/HH,w/180,h/HH])
A=pickle.load(open(SCR+'/acc_final.pkl','rb')); S=A['spr']; ab=lambda c:'$\\it{'+c.replace(' group','').split()[0][0]+'.\\ '+c.replace(' group','').split()[1]+'}$'
SP=[c for c in S[(S.rep=='Array')&(S.clus=='50')].sort_values('ratio').case]
def one(a): a.axvline(1,color=nf.GREY,lw=.6,ls=(0,(4,3)),zorder=0); a.tick_params(axis='y',length=0)
a=ax_(31,11,50,56)
for i,s_ in enumerate(SP):
    for cl_,cc,m,d,l in (('80',NEW,'s',.17,'clusters at 80% identity'),('50',FIN,'o',-.17,'at 50%')): z=S[(S.case==s_)&(S.rep=='Array')&(S.clus==cl_)].iloc[0]; nf.forest(a,[z.ratio],[max(z.lo,.31)],[min(z.hi,180)],[i+d],cc,m,ms=2.8,label=l if i==0 else None)
a.set_yticks(range(12),[ab(x) for x in SP]); a.set_ylim(-.7,11.7); nf.logt(a,'x',[1,10,100]); a.set_xlim(.3,190); one(a); a.set_xlabel('STR loci per base, accessory / core genes'); a.legend(loc='lower center',bbox_to_anchor=(.4,1.0),ncol=2)
import matplotlib as mpl
from matplotlib.colors import LinearSegmentedColormap,Normalize
RL=[('Array','STR loci'),('G/C tract','G/C tract'),('A/T tract','A/T tract'),('6 or 9 bp unit','6, 9 bp'),('5, 7 or 8 bp unit','5, 7, 8 bp'),('2 or 4 bp unit','2, 4 bp'),('3 bp unit','3 bp')]
b=ax_(116,17,56,50); P=S[S.clus=='50'].pivot(index='case',columns='rep',values='ratio').loc[SP[::-1],[k for k,_ in RL]]; Z=np.log2(P.values.astype(float)); cm=LinearSegmentedColormap.from_list('d',['#B3364A','#EE9CA1','#FFFFFF','#B7B0DD','#3B2F63']); b.imshow(np.clip(Z,-4,4),cmap=cm,norm=Normalize(-4,4),aspect='auto')
for i in range(12):
    for j in range(7):
        v=P.values[i,j]; b.text(j,i,'–' if not np.isfinite(v) or v==0 else (f'{v:.0f}' if v>=9.95 else f'{v:.1f}'),ha='center',va='center',fontsize=5.6,color='white' if np.isfinite(Z[i,j]) and abs(Z[i,j])>2.4 else nf.INK)
b.set_xticks(range(7),[l for _,l in RL],rotation=30,ha='left',rotation_mode='anchor'); b.xaxis.tick_top(); b.set_yticks(range(12),[ab(x) for x in SP[::-1]]); b.tick_params(length=0); [x.set_visible(False) for x in b.spines.values()]
c=ax_(46,86,42,54); q=A['byclass']; q=q[q.rep=='Array'].sort_values('ratio')
for i,r in enumerate(q.itertuples()): nf.forest(c,[r.ratio],[r.lo],[min(r.hi,7)],[i],OR,'o',fill=[r.lo>1 or r.hi<1],ms=3)
c.set_yticks(range(len(q)),[x.replace('Replication, repair, recombination','Replication, repair').replace('Pili, adhesins, autotransporters','Pili, adhesins').replace('Sugar polymers: LPS, capsule','LPS, capsule').replace('Other lipoproteins, membrane','Other membrane') for x in q.cls]); nf.logt(c,'x',[.5,1,2,4],['0.5','1','2','4']); c.set_xlim(.3,7); c.set_ylim(-.7,len(q)-.3); one(c); c.set_xlabel('STR loci per base, accessory /\nconserved genes of the same class')
d=ax_(127,86,45,36); v=A['var']; od=['5, 7 or 8 bp unit','A/T tract','6 or 9 bp unit','2 or 4 bp unit','G/C tract','3 bp unit']
nf.forest(d,[A['or_all'][0]],[A['or_all'][1]],[A['or_all'][2]],[6.3],FIN,'D')
for i,k in enumerate(od): r=v[v.rep==k].iloc[0]; nf.forest(d,[r.or_],[r.lo],[r.hi],[5-i],FIN,'o',fill=[r.lo>1 or r.hi<1],ms=3)
d.set_yticks([6.3]+[5-i for i in range(6)],['All repeats']+[k+'s' for k in od]); nf.logt(d,'x',[.5,1,2,4,8],['0.5','1','2','4','8']); d.set_xlim(.35,13); d.set_ylim(-.6,7); one(d); d.set_xlabel('Odds of varying between strains,\naccessory / core genes')
# e checks for composition and function
G=A['genus']; C=A['comp']; RL=[('Array','STR loci (5–9 bp)'),('G/C tract','G/C tracts'),('A/T tract','A/T tracts'),('6 or 9 bp unit','6 or 9 bp units'),('5, 7 or 8 bp unit','5, 7 or 8 bp units'),('2 or 4 bp unit','2 or 4 bp units'),('3 bp unit','3 bp units')]
b=ax_(46,160,80,42); rows=[]
for i,(k,l) in enumerate(RL):
    z=G[(G.rep==k)&(G.cls=='Accessory')].iloc[0]; y=C[(C.rep==k)&(C.cls=='Accessory')&(C.how=='composition')].iloc[0]; w=A['cw'][A['cw'].rep==k].iloc[0]
    for q,cc,m,d,lab in ((z,OR,'o',.24,'per base'),(y,'#C08A1E','s',0,'given base composition'),(w,'#1F8A7D','^',-.24,'within the same gene class')): nf.forest(b,[q.ratio],[q.lo],[q.hi],[6-i+d],cc,m,ms=3,label=lab if i==0 else None)
nf.logt(b,'x',[1,1.5,2]); b.set_xlim(.82,2.25); b.set_ylim(-.6,6.6); b.set_yticks(range(7),[l for _,l in RL][::-1]); one(b); b.set_xlabel('Accessory relative to conserved genes'); b.legend(loc='lower center',bbox_to_anchor=(.38,1.0),ncol=3,columnspacing=.7)
for l,x_,y_ in (('e',2,152),('a',2,4),('b',90,4),('c',2,80),('d',98,80)): fig.text(x_/180,1-y_/HH,l,fontsize=8,fontweight='bold',va='center')
finish(fig,'Supplementary_Figure_21_accessory_genes')
