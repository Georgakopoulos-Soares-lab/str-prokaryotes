import gzip,re,os
F=re.compile('CTGA[CT][CG]T?TACGCA'); R=re.compile('TGCGTAA?[CG][AG]TCAG')
def f(p):
    s=gzip.open(p,'rt').read(); h=s.split('\n',1)[0]
    s=re.sub('>[^\n]*\n','N'*50,s).replace('\n','').upper()
    a=[m.start() for m in F.finditer(s)]; b=[m.end() for m in R.finditer(s)]
    pr=[]
    for x in a:
        y=[y for y in b if x+60<y<x+9000]
        if y: pr.append(y[0]-x)
    return os.path.basename(p)[:15],h.split(' ',1)[1][:60],len(a),len(b),len(s),pr
