import sys,math,subprocess,array
from lib import *
from pgl import G,act,fixed_space,span,pre_inf,frac
def solve_affine(n,g,h):
    # f = t^n + x, x deg<n; want act(f)=f+h as degree-n forms with act(f) monic: returns list of f
    cols=[act(1<<i,n,g)^(1<<i) for i in range(n)]
    rhs=h^act(1<<n,n,g)^(1<<n)
    # gaussian elimination over n+1 bit vectors
    piv={}; 
    for i in range(n):
        v=cols[i]; tag=1<<i
        for p in sorted(piv,reverse=True):
            if v>>p&1: v^=piv[p][0]; tag^=piv[p][1]
        if v:
            p=v.bit_length()-1; piv[p]=(v,tag)
    kern=[]
    for i in range(n):
        v=cols[i]; tag=1<<i
        for p in sorted(piv,reverse=True):
            if v>>p&1: v^=piv[p][0]; tag^=piv[p][1]
        if v==0: kern.append(tag)
    v=rhs; tag=0
    for p in sorted(piv,reverse=True):
        if v>>p&1: v^=piv[p][0]; tag^=piv[p][1]
    if v: return []
    # reduce kernel to independent set
    kb={}
    for k in kern:
        for p in sorted(kb,reverse=True):
            if k>>p&1: k^=kb[p]
        if k: kb[k.bit_length()-1]=k
    sols=span(list(kb.values()))
    out=[]
    for s in sols:
        x=tag^s; f=(1<<n)|x
        if act(f,n,g)^f==h: out.append(x)
    return out
if __name__=='__main__':
    for n in map(int,sys.argv[1].split(',')):
        subprocess.run(['./chow',str(n),'bits','bias_tmp.bin'],check=True,capture_output=True)
        bits=open('bias_tmp.bin','rb').read()
        C=load('C',n);S=load('S',n);L=load('L',n)
        cand=set()
        for nm,g in G.items(): cand|=span(fixed_space(n,g))
        cand.discard(0)
        acc={}
        FIX={}
        for nm in ('sigma','rho','tau'):
            FIX[nm]=[x for x in span(fixed_space(n,G[nm]))] if False else None
            g=G[nm]; ks=fixed_space(n,g)
            allfix=[]
            # monic fixed f: f = t^n + x with act(f)=f
            sols=solve_affine(n,g,0)
            FIX[nm]=sols
        for h in cand:
            stab=[nm for nm,g in G.items() if act(h,n,g)==h]
            m=1.0
            for nm in stab:
                p=pre_inf(G[nm]); m+= 1.0 if p is None else frac(h,p)
            B=0; BL=0; ns=0
            for nm in ('sigma','rho','tau'):
                if nm not in stab: continue
                for x in solve_affine(n,G[nm],h):
                    ns+=1; B+=bits[x]&1; BL+=1
                for x in FIX[nm]:
                    y=x^h
                    m1=0 if not bits[x]&1 else (-1 if bits[x]&2 else 1)
                    m2=0 if not bits[y]&1 else (-1 if bits[y]&2 else 1)
                    l1=-1 if bits[x]&4 else 1; l2=-1 if bits[y]&4 else 1
                    B+=m1*m2; BL+=l1*l2
            key='+'.join(stab)
            e=acc.setdefault(key,[0,0.0,0.0,0.0,0.0,0.0,0])
            e[0]+=1; e[1]+=C[h]**2; e[2]+=(C[h]-B)**2; e[3]+=2*S[h]*m
            mL=1+sum(1.0 if pre_inf(G[nm]) is None else 0.5 for nm in stab)
            e[4]+=L[h]**2/(2**(n+1)*mL); e[5]+=(L[h]-BL)**2/(2**(n+1)*mL); e[6]+=ns
        for k,v in sorted(acc.items()):
            print(f'n={n} {k:28s} K={v[0]} raw={v[1]/v[3]:.3f} corrected={v[2]/v[3]:.3f} | L raw={v[4]/v[0]:.3f} L corr={v[5]/v[0]:.3f} | mean#sol={v[6]/v[0]:.1f}')
    import os; os.remove('bias_tmp.bin')
