import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import os,gzip,sys,time,urllib.request
from multiprocessing import Pool
D=STR_WORK+'/mobility/pdb/ch/'; os.makedirs(D,exist_ok=True); BP='https://pdbsnapshots.s3.us-west-2.amazonaws.com/20260101/pub/pdb/data/structures/divided/mmCIF/'
def one(k):
    pdb,ch=k.split('_',1); f=D+k+'.pdb'
    if os.path.exists(f): return 1
    try:
        for a in range(3):
            try: t=gzip.decompress(urllib.request.urlopen(f'{BP}{pdb[1:3]}/{pdb}.cif.gz',timeout=60).read()).decode('utf8','replace'); break
            except Exception as e: err=e; time.sleep(1)
        else: return repr(err)[:60]
        i=t.index('_atom_site.group_PDB'); L=t[i:].split('\n'); cols=[]; j=0
        while L[j].startswith('_atom_site.'): cols.append(L[j].strip()[11:]); j+=1
        ix={c:q for q,c in enumerate(cols)}; ia,ic,ib,ir,ia2,im,iq=ix['label_atom_id'],ix['auth_asym_id'],ix['label_alt_id'],ix['label_comp_id'],ix['label_seq_id'],ix['pdbx_PDB_model_num'],ix['B_iso_or_equiv']; ox=ix['Cartn_x']; out=[]; n=0; m0=None
        for l in L[j:]:
            if l[:1]=='#': break
            if not (l.startswith('ATOM') or l.startswith('HETATM')): continue
            w=l.split()
            if w[ic]!=ch or w[ia] not in('N','CA','C','O','CB') or w[ib] not in('.','A') or w[ia2]=='.': continue
            m0=m0 or w[im]
            if w[im]!=m0: break
            n+=1; r=w[ir][:3]; r='MET' if r=='MSE' else r
            out.append('ATOM  %5d  %-3s %3s A%4d    %8.3f%8.3f%8.3f  1.00%6.2f           %s'%(n%99999,w[ia],r,int(w[ia2])%9999,float(w[ox]),float(w[ox+1]),float(w[ox+2]),min(999,float(w[iq])),w[ia][0]))
        if n<150: return 'short'
        open(f,'w').write('\n'.join(out)+'\nEND\n'); return 1
    except Exception as e: return repr(e)[:60]
if __name__=='__main__':
    K=open(STR_WORK+'/mobility/pdb/pick.txt').read().split('\n'); t0=time.time(); import collections; c=collections.Counter()
    with Pool(24) as p:
        for i,r in enumerate(p.imap_unordered(one,K,chunksize=8)):
            c[str(r)]+=1
            if i%5000==0: print(i,round(time.time()-t0),c.most_common(3),flush=True)
    print(c.most_common(8),round(time.time()-t0))
