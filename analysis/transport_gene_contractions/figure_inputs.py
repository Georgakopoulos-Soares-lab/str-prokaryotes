# tables for Supplementary Figure 37 and Supplementary Data 26
import shutil,os
from sputum_patients import *
I=os.environ['OUT_INPUTS'].rstrip('/')+'/'
for a,b in (('genes','genes'),('origins','origins'),('repeats_within_patients','within_patients'),('dates','dates')): shutil.copy(f'res/{a}.csv',f'{I}transport_{b}.csv')
F=pd.read_csv('res/repeats_within_patients.csv').drop_duplicates('position').set_index('position'); R.insert(1,'gene',F.gene.reindex(R.position).values)
for n,j in jx.items(): R.loc[j,'gene']=n
R.sort_values('patients_with_loss',ascending=False,kind='stable').to_csv(I+'transport_sputum_repeats.csv',index=False); rows=[]
for n,j in jx.items():
    for i in range(len(M)):
        if d[i,j]>=8: rows.append((M.acc[i],M.biosample[i],M.bioproject[i],M.patient[i],M.sample_name[i],round(M.depth[i],1),n,int(C[i,j,3]),int(C[i,j,2]),int(d[i,j]),C[i,j,2]/d[i,j]))
pd.DataFrame(rows,columns='acc biosample bioproject patient sample_name depth gene usual_reads contracted_reads reads share'.split()).to_csv(I+'transport_sputum_samples.csv',index=False)
