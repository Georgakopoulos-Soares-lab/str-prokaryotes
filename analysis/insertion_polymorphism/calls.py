# Turns read counts into calls per run and locus, checks them against assemblies of the same sample, and builds strain trees
import os,pickle,glob,subprocess,collections,re
import numpy as np
MINR=3
def site_call(s,x):
    """s: catalogue entry, x: counts of one run. Returns (reads across both edges, reads across the empty site, flanks seen)"""
    gl=s['copy']['ge']-s['copy']['gs']; occ=min(x['occL'],x['occR'])
    alt=max([e[1] for e in x['alt']] or [0])
    known=[g['ins'] for g in s['geno'].values() if g['state']=='empty']
    clip=sum(n for (ins,ds),n in x['empk'] if ds<=60 and (any(abs(ins-k-ds)<=20 or abs(ins-k)<=20 for k in known) or (not known and ins>=gl+30)))
    fl=max(x['flL'],0)+max([e[2] for e in x['alt']] or [0]),max(x['flR'],0)+max([e[3] for e in x['alt']] or [0])
    return occ,max(alt,clip),min(fl)
def locus_call(d,l,sites):
    c=[site_call(d['sites'][i],sites[i]) for i in l['sites']]; o=max(a for a,_,_ in c); e=max(b for _,b,_ in c); f=max(z for _,_,z in c)
    if o>=MINR or e>=MINR:
        t=o/(o+e)
        if t>=.9: return 'occupied',o,e
        if t<=.1: return 'empty',o,e
        if min(o,e)>=MINR: return 'both',o,e
        return ('occupied' if o>e else 'empty'),o,e
    return ('unresolved' if f>=MINR else 'absent'),o,e
def mashd(files,msh):
    r=subprocess.run(['mash','dist',msh]+files,capture_output=True,text=True).stdout; D={}
    for l in r.split('\n'):
        if l: a=l.split('\t'); D[(a[0].split('/')[-1],a[1].split('/')[-1])]=(float(a[2]),a[4])
    return D
