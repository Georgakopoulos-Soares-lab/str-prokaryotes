import subprocess,re,os,concurrent.futures as c
I='Staphylococcus_aureus Pseudomonas_aeruginosa Klebsiella_pneumoniae Acinetobacter_baumannii Escherichia_coli Streptococcus_pneumoniae Haemophilus_influenzae Moraxella_catarrhalis Staphylococcus_epidermidis Corynebacterium_striatum Streptococcus_agalactiae Enterococcus_faecalis Enterococcus_faecium Stenotrophomonas_maltophilia Alcaligenes_faecalis Proteus_mirabilis Serratia_marcescens Streptococcus_pyogenes Streptococcus_mitis Neisseria_meningitidis Finegoldia_magna Anaerococcus_vaginalis Enterobacter_hormaechei Morganella_morganii Staphylococcus_lugdunensis Porphyromonas_somerae Dolosigranulum_pigrum'.split()
G='Bacteroides_uniformis Phocaeicola_vulgatus Phocaeicola_dorei Bacteroides_ovatus Bacteroides_thetaiotaomicron Bacteroides_fragilis Bacteroides_caccae Bacteroides_xylanisolvens Bacteroides_stercoris Parabacteroides_distasonis Parabacteroides_merdae Alistipes_putredinis Alistipes_onderdonkii Segatella_copri Akkermansia_muciniphila Faecalibacterium_prausnitzii Agathobacter_rectalis Roseburia_intestinalis Roseburia_inulinivorans Anaerostipes_hadrus Blautia_wexlerae Blautia_obeum Dorea_longicatena Dorea_formicigenerans Coprococcus_comes Ruminococcus_bromii Mediterraneibacter_gnavus Ruminococcus_torques Fusicatenibacter_saccharivorans Eubacterium_siraeum Bifidobacterium_longum Bifidobacterium_adolescentis Bifidobacterium_pseudocatenulatum Collinsella_aerofaciens Dialister_invisus Veillonella_parvula Streptococcus_salivarius Streptococcus_parasanguinis Clostridium_innocuum Clostridioides_difficile Bilophila_wadsworthia Odoribacter_splanchnicus Barnesiella_intestinihominis Flavonifractor_plautii Enterocloster_bolteae Hungatella_hathewayi Phascolarctobacterium_faecium Desulfovibrio_piger Escherichia_coli Klebsiella_pneumoniae Enterococcus_faecalis Enterococcus_faecium'.split()
B='https://ftp.ncbi.nlm.nih.gov/genomes/refseq/bacteria/'
def g(s):
    if os.path.exists(f'ref/{s}.gff.gz'): return s,'have'
    for d in('reference','representative'):
        h=subprocess.run(['curl','-sf','-m','60',f'{B}{s}/{d}/'],capture_output=True,text=True).stdout; m=re.findall(r'href="(GC[FA]_[^"/]+)/',h)
        if m:
            n=m[0]; p=n.split('_')[1]; u=f'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{p[:3]}/{p[3:6]}/{p[6:9]}/{n}/{n}_genomic'
            ok=all(subprocess.run(['curl','-sf','-m','200','--retry','2','-o',f'ref/{s}.{e}.gz',f'{u}.{e}.gz']).returncode==0 for e in('fna','gff')); return s,n if ok else 'FAIL '+n
    return s,'none'
open('groups.txt','w').write('inf '+' '.join(I)+'\ngut '+' '.join(G)+'\n')
with c.ThreadPoolExecutor(5) as e:
    for r in e.map(g,sorted(set(I+G))): print(*r)
