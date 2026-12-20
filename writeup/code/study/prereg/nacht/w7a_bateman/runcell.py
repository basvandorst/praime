import subprocess,os
from lib import pi2
def cell(co,m):
    out=subprocess.run(['nice','-n','10','./bh',str(m)]+co,capture_output=True,text=True,preexec_fn=lambda: __import__('resource').setrlimit(__import__('resource').RLIMIT_AS,(700000*1024,700000*1024))).stdout
    S=I=E=0;Ns={}
    for l in out.split('\n'):
        p=l.split()
        if not p or p[0]!='C': continue
        _,mm,cl,N,s,ir,e=p; N=int(N); s=int(s);ir=int(ir);e=int(e)
        S+=s;I+=ir;E+=e; Ns[N]=Ns.get(N,0)+s
    return S,I,E,Ns
_lc={}
def locC_co(co,D=14):
    key=' '.join(co)
    if key in _lc: return _lc[key]
    out=subprocess.run(['nice','-n','10','./locf',str(D)]+co,capture_output=True,text=True).stdout.strip().split('\n')
    _lc[key]=float(out[-1].split('C_cum=')[1]); return _lc[key]
def naive(co,m):
    k=len(co)-1
    degs=[ (len(bin(int(c,16)))-2 if int(c,16) else -10**9) for c in co]
    N=max(degs[i]-1+i*m for i in range(k+1) if int(co[i],16))
    return locC_co(co)*2**m*pi2(N)/2**N, N
