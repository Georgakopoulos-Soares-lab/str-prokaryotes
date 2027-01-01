import subprocess,json,urllib.parse,pickle,collections,re,sys
R=[];t=''
while 1:
    u='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/210/dataset_report?page_size=1000&filters.assembly_source=genbank'+('&page_token='+urllib.parse.quote(t) if t else ''); d=json.loads(subprocess.run(['curl','-s','-m','200','--retry','3',u],capture_output=True,text=True).stdout)
    for r in d.get('reports',[]):
        b=r['assembly_info'].get('biosample',{}); R.append(dict(acc=r['accession'],level=r['assembly_info'].get('assembly_level'),n=r.get('assembly_stats',{}).get('number_of_contigs'),proj=r['assembly_info'].get('bioproject_accession'),bs=b.get('accession'),strain=r.get('organism',{}).get('infraspecific_names',{}).get('strain'),**{'@'+a['name']:a.get('value') for a in b.get('attributes',[])}))
    t=d.get('next_page_token'); print(len(R),d.get('total_count'),flush=True)
    if not t: break
pickle.dump(R,open('R.pkl','wb')); c=collections.defaultdict(collections.Counter)
for r in R:
    for k,v in r.items():
        if k[0]=='@' and re.search('dis|health|outcome|pheno|diag|patho|note|desc|clin',k,re.I): c[k][str(v)[:50]]+=1
for k,v in sorted(c.items(),key=lambda x:-sum(x[1].values())): print(k,sum(v.values()),len(v),v.most_common(40))
