import math,sys,json
exec(open('/home/bas/tien-experimenten/nacht/x29_cbands/tab15.py').read())
from bands import BANDS,FINE,dshares
C4P_TRUE=0.307494878758893163971500197690
def rdall(f):
    d={};band={};bandex={};ebin={};lbin={}
    for l in open(f):
        a=l.split()
        if not a:continue
        if a[0]=='band':band[int(a[1])]=[float(v) for v in a[2:]]
        elif a[0]=='bandex':bandex[int(a[1])]=[float(v) for v in a[2:]]
        elif a[0]=='bin':ebin[int(a[1])]=[float(v) for v in a[2:]]
        elif a[0]=='linbin':lbin[int(a[1])]=float(a[2])
        elif len(a)==2:
            try:d[a[0]]=float(a[1])
            except:pass
    d['band']=band;d['bandex']=bandex;d['ebin']=ebin;d['lbin']=lbin
    return d
def perbin(x,efile,lfile,hfile,exact=False):
    e=rdall(efile);l=rdall(lfile);h=rdall(hfile)
    D=e['diag'];Dt=diag_th(x);eps=C4P_TRUE/h['C4p']-1
    ds=dshares(x)
    rows=[]
    for b in range(32):
        if exact:
            d4,n3,s2w,s2w2,sw=h['bandex'][b];se=0.0
        else:
            Ns,d4,se,n3,s2w,s2w2,sw=h['band'][b]
        t4=(d4+eps*(d4+s2w2))/Dt
        rows.append(dict(E2=e['ebin'][b][0]/D,d=ds[b],t3=n3/Dt,t4=t4,se=se/Dt,w1=2*s2w/Dt,v=l['lbin'][b]/D))
    return rows,dict(D=D,Dt=Dt,x=x,kappa=e['kappa'],x2D=x*x/D,V=l['sumElin2']/D,w1=2*h['sumS2W']/Dt)
def agg(rows,a,b):
    s={k:sum(r[k] for r in rows[a:b]) for k in ('E2','d','t3','t4','w1','v')}
    s['se']=math.sqrt(sum(r['se']**2 for r in rows[a:b]))
    s['craw']=(s['E2']-s['d']-s['t3']-s['t4'])/s['w1']
    s['cnl']=s['craw']-s['v']/s['w1']
    s['ct4']=s['se']/s['w1']
    return s
