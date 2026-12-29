
import os,re,gzip,time,pickle,random,urllib.request
FL=700
def dl(u):
    for a in range(4):
        try: return gzip.decompress(urllib.request.urlopen(u,timeout=120).read()).decode()
        except Exception as e: time.sleep(2+3*a); er=e
    raise er
def one(x):
    asm,fp,O=x; f=f'{O}/{asm}.pkl'
    if os.path.exists(f): return 1
    try:
        fp=fp.rstrip('/'); b=fp+'/'+fp.rsplit('/',1)[1]; g=dl(b+'_genomic.gff.gz'); s=dl(b+'_genomic.fna.gz')
        S={}
        for r in s.split('>')[1:]:
            h,q=r.split('\n',1); S[h.split(None,1)[0]]=q.replace('\n','').upper()
        cds=[];rr=[]
        for l in g.split('\n'):
            if '\tCDS\t' in l:
                w=l.split('\t'); d=dict(p.split('=',1) for p in w[8].split(';') if '=' in p)
                cds.append((w[0],int(w[3]),int(w[4]),w[6],d.get('product',''),d.get('locus_tag',''),d.get('protein_id',''),'pseudo' in d))
            elif '\trRNA\t' in l:
                w=l.split('\t'); p=re.search(r'product=([^;]*)',w[8]); rr.append((w[0],int(w[3]),int(w[4]),w[6],p.group(1) if p else ''))
        cds.sort(key=lambda c:(c[0],c[1])); out=[]; rnd=random.Random(1)
        fam=[i for i,c in enumerate(cds) if c[4]=='four helix bundle protein']
        ctl=[i for i in range(1,len(cds)-1) if 300<=cds[i][2]-cds[i][1]+1<=420 and cds[i][4]!='four helix bundle protein' and cds[i-1][0]==cds[i][0]==cds[i+1][0] and cds[i-1][3]==cds[i][3]==cds[i+1][3] and 'transpos' not in cds[i][4]]
        ctl=rnd.sample(ctl,min(len(ctl),2*len(fam)))
        for kind,ii in (('fam',fam),('ctl',ctl)):
            for i in ii:
                c=cds[i]; q=S[c[0]]; a=c[1]-1; e=c[2]
                nb=[cds[j] if 0<=j<len(cds) and cds[j][0]==c[0] else None for j in (i-2,i-1,i+1,i+2)]
                inr=[r for r in rr if r[0]==c[0] and r[1]<=c[1] and r[2]>=c[2]]
                near=[r for r in rr if r[0]==c[0] and r[1]-1000<=c[2] and r[2]+1000>=c[1]]
                lo=max(0,a-FL); out.append(dict(kind=kind,cds=c,nb=nb,inr=inr,nearr=near,seq=q[lo:e+FL],off=a-lo,glen=e-a,clen=len(q)))
        pickle.dump(dict(asm=asm,out=out,n23=sum('23S' in r[4] for r in rr)),open(f,'wb')); return 1
    except Exception as e: return repr(e)[:90]
