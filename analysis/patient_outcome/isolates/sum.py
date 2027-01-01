import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import pandas as pd,glob,json,re,collections,sys
sys.path.insert(0,STR_WORK+'/outcome/isolates'); from meta import RX
d=pd.concat([pd.read_pickle(f) for f in glob.glob(STR_WORK+'/outcome/isolates/p_*.pkl')]).drop_duplicates('acc'); d['organism']=d.organism.astype(str)
bad=r'(?i)homo sapiens|virus|mus musculus|metagenome|rattus|viridae|plasmodium|canis|macaca|influenza a|sars|bos taurus|sus scrofa|candida|aspergillus|cryptococcus'
d=d[~d.organism.str.contains(bad)]; d.to_pickle(STR_WORK+'/outcome/isolates/all.pkl'); print(len(d))
r=[]
for o,b,p,j in zip(d.organism,d.biosample,d.bioproject,d.jattr):
    for k,v in json.loads(j).items():
        if re.search(RX,'"'+k+'":'): 
            for x in (v if isinstance(v,list) else [v]): r.append((' '.join(o.split()[:2]),b,p,k,str(x).lower()[:80]))
r=pd.DataFrame(r,columns='o b p k v'.split()); mi=r.v.str.contains(r'^(?:missing|not|n/?a|na|none|unknown|unk|-|null|nan|restricted|undetermined|)$|^missing|^not (?:applic|coll|prov|avail|det|rec)|unknown'); r=r[~mi]; r.to_pickle(STR_WORK+'/outcome/isolates/rows.pkl')
g=r.groupby(['o','k']).agg(n=('b','nunique'),proj=('p','nunique'),vals=('v',lambda x:'; '.join(f'{a}:{c}' for a,c in x.value_counts().head(7).items())[:230])).sort_values('n',ascending=False); print(g[g.n>=25].to_string(max_colwidth=230))
