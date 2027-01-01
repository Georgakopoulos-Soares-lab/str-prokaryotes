import json,subprocess,sys,collections
t,out=sys.argv[1:3]; tok='';R=[]
while 1:
    u=f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/{t}/dataset_report?page_size=1000&filters.exclude_paired_reports=true"+(f"&page_token={tok}" if tok else '')
    for _ in range(4):
        p=subprocess.run(['curl','-s','-m','110',u],capture_output=True).stdout
        try: j=json.loads(p);break
        except Exception: j={}
    if not j: print('stop',len(R)); break
    for r in j.get('reports',[]):
        b=r['assembly_info'].get('biosample',{}); a={x['name']:x.get('value','') for x in b.get('attributes',[])}
        R.append(dict(acc=r['accession'],bs=b.get('accession'),proj=r['assembly_info'].get('bioproject_accession'),n50=r.get('assembly_stats',{}).get('contig_n50'),n=r.get('assembly_stats',{}).get('number_of_contigs'),strain=r['organism'].get('infraspecific_names',{}).get('strain',''),title=b.get('description',{}).get('title',''),attr=json.dumps(a)))
    tok=j.get('next_page_token')
    if not tok: break
import pandas as pd; d=pd.DataFrame(R); d.to_csv(out,index=False); print(out,len(d))
