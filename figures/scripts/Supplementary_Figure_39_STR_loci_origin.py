import os,sys; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
from figkit import *
r,s,e,m=[pd.read_csv(f'{INP}/str_origin_{n}.csv') for n in ('distance','sharing','excess','maps')]; fig=plt.figure(figsize=(nf.W,116*nf.MM))
# a: distance from the gene
a=fig.add_axes([.075,.60,.25,.34]); r=r[r.family=='TIGR02436']; x=np.arange(len(r)); err=lambda p: [r[p+'ratio']-r[p+'low'],r[p+'high']-r[p+'ratio']]
a.axhline(1,color=nf.GREY,lw=.5,ls='--'); a.errorbar(x-.08,r.ratio,err(''),fmt='o-',color=nf.FIN,ms=3.6,lw=.9,label='TIGR02436'); a.errorbar(x+.08,r.control_ratio,err('control_'),fmt='s',mfc='white',color=nf.GREY,ms=3.2,lw=.8,label='Control genes, same genomes')
nf.logt(a,'y',[1,2,5,10,30]); k=lambda v:f'{v/1000:g}'; a.set_xticks(x,[f'{k(p)}-{k(q)}' for p,q in zip(r.from_bp,r.to_bp)],rotation=35,ha='right'); a.set_xlabel('Distance from the gene (kb)'); a.set_ylabel('STR loci, observed / expected'); a.legend(loc='upper right'); nf.letter(a,'a',-22)
# b: loci with the same unit
b=fig.add_axes([.41,.60,.25,.34])
for i,(c,col,l) in enumerate((('with_TIGR02436',nf.FIN,'Genomes with TIGR02436'),('same_genera_without',nf.ISO,'Same genera, without it'),('expected_with_TIGR02436','white','Expected by chance, with TIGR02436'))):
    p=np.arange(len(s))+(i-1)*.27; b.bar(p,s[c],.25,color=col,ec=nf.GREY if i==2 else col,lw=.6,label=l); [b.text(u,v+1.2,f'{v:.0f}' if v>=1 else '<1',ha='center',fontsize=6) for u,v in zip(p,s[c])]
b.set_xticks(range(len(s)),[f'{t} or more' for t in s.iloc[:,0]]); b.set_xlabel('Loci in the genome with the same unit'); b.set_ylabel('STR loci (%)'); b.set_ylim(0,112); b.set_yticks([0,20,40,60,80]); b.legend(loc='upper right'); nf.letter(b,'b',-22)
# c: against genomes of the same genera
d=fig.add_axes([.80,.60,.18,.34]); L=['All STR loci','7 bp unit','8 bp unit','5 bp unit','6 bp unit','9 bp unit','Between genes','Inside genes']; e=e.set_index('STR_loci').loc[L]; y=np.array([0,1.5,2.5,3.5,4.5,5.5,7,8])
d.axvline(1,color=nf.GREY,lw=.5,ls='--'); nf.forest(d,e.ratio,e.low,e.high,y,nf.FIN,fill=e.low>1); d.set_yticks(y,L); d.invert_yaxis(); nf.logt(d,'x',[1,2,5]); d.set_xlabel('STR loci, with TIGR02436 /\nsame genera without it'); nf.letter(d,'c',-44)
# d: three chromosomes
f=fig.add_axes([.29,.09,.69,.37]); y=0; yt=[]; yl=[]
for (_,o),g in m.groupby(['assembly','organism'],sort=False):
    g1,g2=o.split(); f.text(-.385,y+2,it(g1)+' sp.' if g2=='sp.' else it(g1)+'\n'+it(g2),ha='left',va='center',transform=f.get_yaxis_transform(),fontsize=6.5)
    for n,q in g.groupby('row',sort=False):
        f.hlines(y,0,q.chromosome_bp.iloc[0]/1e6,color=nf.LG,lw=.4,zorder=0); f.vlines(q.position_bp/1e6,y-.36,y+.36,color=nf.MAG if n=='TIGR02436' else nf.GREY if n.startswith('Other') else nf.FIN,lw=.6); yt.append(y); yl.append(f'{n} ({len(q)})'); y+=1
    y+=.8
f.set_yticks(yt,yl); f.invert_yaxis(); f.set_xlabel('Position on the chromosome (Mb)'); f.tick_params(axis='y',length=0); f.spines['left'].set_visible(False); f.set_xlim(0,None); nf.letter(f,'d',-134,2)
finish(fig,'Supplementary_Figure_39_STR_loci_origin')
