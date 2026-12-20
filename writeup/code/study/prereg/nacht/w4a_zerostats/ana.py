import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
from lib import *
def mergecls(d,N,cs):
    dd={}
    for c in cs:
        for k,v in d.items():
            if len(k)==3 and k[1]==N and k[2]==c:
                kk=(k[0],N,9)
                dd[kk]=[x+y for x,y in zip(dd[kk],v)] if kk in dd else list(v)
    return summ(dd,N,9)
def nnstats(R,N):
    h=R['nn']; tot=sum(h); p=[x/tot for x in h]
    mean=sum((i+0.5)*0.04*x for i,x in enumerate(p)); var=sum(((i+0.5)*0.04)**2*x for i,x in enumerate(p))-mean**2
    small=sum(p[:10]); large=sum(p[50:])
    return var, small, large, tot
def holestats(R,N):
    h=R['ho']; tot=sum(h); p=[x/tot for x in h]
    mean=sum((i+0.5)*0.02*x for i,x in enumerate(p))
    m2=sum(((i+0.5)*0.02)**2*x for i,x in enumerate(p))
    p25=sum(p[:13])
    return mean, math.sqrt(m2-mean**2), p25
def Fpair(K,N,delta):
    s=2*delta*N*(N-1)
    for m in range(1,len(K)+1):
        s+=2*(K[m-1]-N)*math.sin(2*math.pi*m*delta)/(math.pi*m)
    return s/(N*(N-1))
def Fmeas(R,N,b):
    pc=R['pc']; nb=len(pc)
    return (sum(pc[:b])+sum(pc[nb-b:]))/nb
