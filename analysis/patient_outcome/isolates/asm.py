import os; STR_WORK=os.environ.get('STR_WORK') or os.path.abspath('work')  # work folder, see docs/WORKING_FILES.md
import pandas as pd,requests,time,pickle
c=pd.read_csv(STR_WORK+'/outcome/isolates/cohort.csv'); c=c[c['first']==True]; b=c.biosample.dropna().unique().tolist(); O=[]
for i in range(0,len(b),100):
    tok=None
    while True:
        for t in range(5):
            r=requests.get('https://api.ncbi.nlm.nih.gov/datasets/v2/genome/biosample/'+','.join(b[i:i+100])+'/dataset_report',params=dict(page_size=1000,**({'page_token':tok} if tok else {})),timeout=60)
            if r.ok: break
            time.sleep(3)
        j=r.json(); O+=[(x['accession'],x['assembly_info'].get('biosample',{}).get('accession'),x['assembly_info'].get('sequencing_tech'),x['assembly_stats'].get('contig_n50')) for x in j.get('reports',[])]; tok=j.get('next_page_token')
        if not tok: break
a=pd.DataFrame(O,columns='asm biosample tech n50'.split()); a.to_csv(STR_WORK+'/outcome/isolates/asm.csv',index=False); print(len(b),len(a)); c['has']=c.biosample.isin(a.biosample); print(c.groupby('sp').has.agg(['sum','size'])); print(c.groupby(['sp','project']).has.agg(['sum','size']).query('size>15'))
