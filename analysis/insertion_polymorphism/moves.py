# Near-identical elements at different places: compares all TIGR02436 windows of a species with each other (BLASTN) and keeps pairs
# at different loci whose similarity covers the gene and stops at the edges of the element, so that the flanks are unrelated
import sys,os,pickle,glob,subprocess,collections
from multiprocessing import Pool
W=sys.argv[1]; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from merge import loci,RT
def anchors(c):
    gu=c['gu'] if c['gu'] is not None else 300; gd=c['gd'] if c['gd'] is not None else 300
    return max(0,c['gs']-min(max(gu,0),400)),min(len(c['win']),c['ge']+min(max(gd,0),400))
def one(f):
    d=pickle.load(open(f,'rb'))
    if not d['sites']: return []
    L=loci(d); where={}
    for k,l in enumerate(L):
        for i in l['sites']:
            s=d['sites'][i]; where[(s['rep'],s['copy']['lt'])]=k
            for a,g in s['geno'].items():
                if g.get('lt'): where[(a,g['lt'])]=k
    # one copy per distinct window sequence and locus
    U={}; 
    for a,v in d['copies'].items():
        for c in v:
            k=where.get((a,c['lt']))
            if k is None or L[k]['rt'] or RT.search(c['nu']+' '+c['nd']): continue
            al,ar=anchors(c); U.setdefault((k,c['win'][al:ar]),[]).append((a,c))
    if len({k for k,_ in U})<2: return []
    K=list(U); t=f'{W}/tmp/mv{os.getpid()}'; open(t,'w').write(''.join(f'>{i}\n{U[k][0][1]["win"]}\n' for i,k in enumerate(K)))
    o=subprocess.run(f"blastn -task blastn -word_size 15 -evalue 1e-20 -perc_identity 90 -dust no -strand plus -query {t} -subject {t} -max_target_seqs 5000 -outfmt '6 qseqid sseqid pident qstart qend sstart send length'",shell=True,capture_output=True,text=True).stdout; os.remove(t); out=[]
    for l in o.split('\n'):
        if not l: continue
        q,s,pi,qs,qe,ss,se,n=l.split('\t'); q,s=int(q),int(s); qs,qe,ss,se=int(qs)-1,int(qe),int(ss)-1,int(se)
        if q>=s or K[q][0]==K[s][0]: continue
        a,x=U[K[q]][0]; b,y=U[K[s]][0]; al,ar=anchors(x); bl,br=anchors(y)
        if qs>x['gs']+15 or qe<x['ge']-15 or ss>y['gs']+15 or se<y['ge']-15: continue
        out.append(dict(sp=d['sp'],P=K[q][0],Q=K[s][0],pid=float(pi),n=int(n),qs=qs,qe=qe,ss=ss,se=se,x=x,y=y,fl=(al-qs,qe-ar,bl-ss,se-br),A=sorted({g for g,_ in U[K[q]]}),B=sorted({g for g,_ in U[K[s]]})))
    return out
if __name__=='__main__':
    with Pool(2) as p: r=[x for y in p.imap_unordered(one,sorted(glob.glob(W+'/catalogue/*.pk'))) for x in y]
    pickle.dump(r,open(W+'/moves.pk','wb')); print(len(r))
