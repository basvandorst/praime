import sys,subprocess,os
from collections import Counter
def masks(n):
    ms=[]
    for i in range(n):
        s=1<<i; blk=((1<<s)-1)
        m=0; unit=blk  # lower half of each 2s block
        period=2*s; m=0
        # build mask of bits j with bit i of j == 0
        rep=blk
        L=1<<n
        m=0; cur=period
        m=blk
        while cur<L:
            m|=m<<cur; cur*=2
        ms.append(m)
    return ms
def anf(T,n):
    for i,m in enumerate(masks(n)):
        T^=(T&m)<<(1<<i)
    return T
for n in range(4,int(sys.argv[1])+1):
    subprocess.run(['./chow',str(n),'mu','anf_tmp.bin'],check=True,capture_output=True)
    d=open('anf_tmp.bin','rb').read()
    # need lambda too: derive Omega parity? use mu only: squarefree indicator and sign on squarefree
    sq=0; neg=0
    for i,c in enumerate(d):
        if c!=0: sq|=1<<i
        if c==255: neg|=1<<i
    res={}
    for name,T in (('sqfree',sq),('mu=-1',neg)):
        A=anf(T,n)
        degs=Counter()
        x=A
        while x:
            low=x&-x; j=low.bit_length()-1; degs[bin(j).count('1')]+=1; x^=low
        res[name]=(max(degs) if degs else -1, dict(sorted(degs.items())))
    print(n,{k:v[0] for k,v in res.items()}, 'mu=-1 deg profile', res['mu=-1'][1] if n<=12 else '')
os.remove('anf_tmp.bin')
