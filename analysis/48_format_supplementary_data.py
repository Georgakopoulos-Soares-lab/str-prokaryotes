"""Gives all Supplementary Data workbooks the same layout and explains every column

A complete program: python 48_format_supplementary_data.py [data folder]
Each workbook starts with the sheet Contents (title, description, sheets, rows) and the sheet Columns (meaning of every column, from src/supplementary_data_columns.tsv). Values are not changed;
only the display is rounded. It can be run again on its own output. Needs xlsxwriter. A few minutes.
"""
import os,sys,re,glob,math,openpyxl,xlsxwriter
A=sys.argv[1] if len(sys.argv)>1 else os.environ.get('STR_DATA') or os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','STR_prokaryotes_data'); D=A+'/3_Supplementary_Data/'; HERE=os.path.dirname(os.path.abspath(__file__))
M=dict(l.rstrip('\n').split('\t') for l in open(HERE+'/../src/supplementary_data_columns.tsv',encoding='utf-8'))
SI=A+'/1_Manuscript/source_text/sidata.md'   # descriptions; without this file, the workbooks keep theirs
DESC=dict(re.findall(r'\*\*Supplementary Data (\d+)\.\*\* (.*)',open(SI,encoding='utf-8').read() if os.path.exists(SI) else ''))
TITLE={'17':'Further pathogens','19':'OmpK35, OmpK36 and resistance in Klebsiella pneumoniae','20':'Repeat lengths read directly from public sequencing reads','21':'Repeats and patient outcome','22':'Movement of TIGR02436, GxxExxY and DUF559 insertions','23':'RNA at TIGR02436 insertions','24':'Presence and absence of TIGR02436 insertions within species','25':'Sensitivity of the comparative models','26':'mexB and pirA in chronic lung infection: broken genes, patients and sputum','27':'Known transposons at TIGR02436 and GxxExxY insertions'}
DRUG=dict(AMI='amikacin',BDQ='bedaquiline',CFZ='clofazimine',DLM='delamanid',EMB='ethambutol',ETH='ethionamide',INH='isoniazid',KAN='kanamycin',LEV='levofloxacin',LZD='linezolid',MXF='moxifloxacin',RIF='rifampicin',RFB='rifabutin')
GC={'gc_tracts':'G/C tracts of at least 8 bp','units4578':'repeats of 4, 5, 7 or 8 bp units'}; ST=dict(obs='Observed number',exp='Expected number',ratio='Observed over expected',z='Effect divided by its standard error',p='P-value',q='False discovery rate',orders_up='Share of orders in which the ratio is above 1',orders_n='Orders tested')
def meaning(c,n,sheet):
    for k in (f'{c}@{n}:{sheet}',f'{c}@{n}',c):
        if k in M: return M[k]
    m=re.fullmatch(r'(obs|exp|ratio|z|p|q|orders_up|orders_n)_(gc_tracts|units4578)',c)
    if m: return ST[m[1]]+', '+GC[m[2]]
    m=re.fullmatch(r'(.*)_(Rare|Intermediate|Conserved|Unnamed)',c)
    if m: return ('Coding bases' if m[1]=='bp' else 'Repeats of type '+m[1])+' in '+{'Rare':'accessory families (few species of the genus)','Intermediate':'families in part of the species of the genus','Conserved':'conserved families','Unnamed':'genes without a family name'}[m[2]]
    m=re.fullmatch(r'(variable|in genes) (.*)',c)
    if m: return ('Variable loci' if m[1]=='variable' else 'Variable loci within genes')+' of type '+m[2]
    m=re.fullmatch(r'([A-Z]{3})_MIC',c)
    if m: return 'MIC of '+DRUG[m[1]]+', mg per litre'
    if c in ('meropenem','imipenem','cefepime','ceftazidime','trimethoprim_sulfamethoxazole','amikacin','gentamicin'): return '1, resistant or non-susceptible; 0, susceptible or intermediate; empty, not recorded'
    print('NO MEANING',n,sheet,c); return ''
def layout(path):
    n=path.split('_Data_')[-1].split('_')[0]; w=openpyxl.load_workbook(path,read_only=True); first=[list(r) for r in w.worksheets[0].iter_rows(values_only=True)]; about={r[0]:r[1] for r in first if r[0] and len(r)>1 and r[1]}; h=first[0][0]; title=re.sub(r'^Supplementary Data \d+\. ','',h).rstrip('.') if h and h.startswith('Supplementary Data') else TITLE[n]
    notes=[r[1] for r in first if r[0] in (None,'Note') and len(r)>1 and r[1]]; T=[]
    for ws in w.worksheets[1:]:
        if ws.title=='Columns': continue
        R=[list(r) for r in ws.iter_rows(values_only=True)]
        while R and not any(v is not None for v in R[0]): R.pop(0)
        while R and not any(v is not None for v in R[-1]): R.pop()
        k=max(j for j,v in enumerate(R[0]) if v is not None)+1; T.append((ws.title,[r[:k] for r in R]))
    w.close(); tmp=path+'.new'; o=xlsxwriter.Workbook(tmp,{'constant_memory':True,'nan_inf_to_errors':False}); o.set_properties({'title':f'Supplementary Data {n}. {title}'}); F=lambda **k:o.add_format({'font_name':'Arial','font_size':9,**k})
    B,H,TT,W=F(),F(bold=True,bg_color='#E7E4F2',bottom=1,text_wrap=False,valign='vcenter'),F(bold=True,font_size=12),F(text_wrap=True,valign='top'); N={k:F(num_format=k) for k in ('0.00E+00','0.0000','0.000','0.00','#,##0')}
    def num(v): a=abs(v); return B if a==0 or v==int(v) and a<1e15 else N['0.00E+00'] if a<1e-3 or a>=1e7 else N['0.0000'] if a<.1 else N['0.000'] if a<10 else N['0.00'] if a<1000 else N['#,##0']
    c=o.add_worksheet('Contents'); c.set_column(0,0,34,B); c.set_column(1,1,110,B); c.set_column(2,2,10,B); c.write_string(0,0,f'Supplementary Data {n}. {title}',TT); c.write_string(1,0,re.sub(r'\*','',DESC.get(n) or str(first[1][0])).split(': ',1)[-1][:1].upper()+re.sub(r'\*','',DESC.get(n) or str(first[1][0])).split(': ',1)[-1][1:],B); [c.write_string(3,j,t,H) for j,t in enumerate(('Sheet','Contents','Rows'))]; i=4
    for t,R in [('Columns',None)]+T:
        c.write_url(i,0,f"internal:'{t}'!A1",F(font_color='#3B2F63',underline=1,valign='top'),t); c.write_string(i,1,about.get(t) or ('Meaning of every column' if t=='Columns' else ''),W)
        if R: c.write_number(i,2,len(R)-1,F(num_format='#,##0',valign='top'))
        else: c.write_blank(i,2,None,B)
        i+=1
    for t in notes: i+=1; c.write_string(i,0,'Note',F(valign='top')); c.write_string(i,1,t,W)
    g=o.add_worksheet('Columns'); [g.write_string(0,j,t,H) for j,t in enumerate(('Sheet','Column','Meaning'))]; g.set_column(0,0,32,B); g.set_column(1,1,40,B); g.set_column(2,2,100,B); g.freeze_panes(1,0); i=1
    for t,R in T:
        for x in R[0]: g.write_string(i,0,t,B); g.write_string(i,1,str(x),B); g.write_string(i,2,meaning(str(x),n,t),W); i+=1
    g.autofilter(0,0,i-1,2)
    for t,R in T:
        s=o.add_worksheet(t); s.freeze_panes(1,1); s.autofilter(0,0,len(R)-1,len(R[0])-1); s.set_row(0,18)
        for j,x in enumerate(R[0]): q=[len(f'{r[j]:.4g}' if isinstance(r[j],float) else str(r[j])) for r in R[1:400] if r[j] is not None]; s.set_column(j,j,min(48,max([len(str(x))+4,8]+q)+1),B)
        for a,r in enumerate(R):
            for j,v in enumerate(r):
                if v is None: continue
                if a==0: s.write_string(0,j,str(v),H)
                elif isinstance(v,bool): s.write_boolean(a,j,v,B)
                elif isinstance(v,(int,float)): s.write_number(a,j,v,num(v)) if math.isfinite(v) else s.write_string(a,j,str(v),B)
                else: s.write_string(a,j,str(v),B)
    o.close(); os.replace(tmp,path); print(os.path.basename(path),len(T),'sheets',flush=True)
if __name__=='__main__':
    for f in sorted(glob.glob(D+'*.xlsx'),key=lambda f:int(f.split('_Data_')[-1].split('_')[0])): layout(f)
