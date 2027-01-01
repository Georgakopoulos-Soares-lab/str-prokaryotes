import mappy,pickle,os,pandas as pd; from concurrent.futures import ProcessPoolExecutor
from sw import S,rc,G
k=[x for x in G if G[x]['name'] in('cagA',)] ; print(k,[G[x] for x in k]); 
def seq(g): s=S[g['s']:g['e']]; return s if g['st']=='+' else rc(s)
q={'cagA':seq(G['HP0547'])[:2200],'cagE':seq(G['HP0544']),'vacA':seq(G['HP0887'])[:700],'babA':seq(G['HP1243'])[:1200]}
open('q.fa','w').write(''.join(f'>{a}\n{b}\n' for a,b in q.items()))
def one(a):
    al=mappy.Aligner(f'g/{a}.fna',preset='asm20',best_n=3); o={}
    for n,s in q.items():
        h=[(h.q_en-h.q_st)/len(s) for h in al.map(s)]; o[n]=max(h,default=0)
    return a,o
if __name__=='__main__':
    D=pd.read_pickle('D.pkl')
    with ProcessPoolExecutor(3) as e: r=dict(e.map(one,D.index,chunksize=20))
    D=D.join(pd.DataFrame(r).T); D.to_pickle('D2.pkl'); print(D[list(q)].describe().round(2)); print((D.cagA>.5).mean())
