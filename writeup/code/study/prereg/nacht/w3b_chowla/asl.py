import sys,subprocess
from lib import *
def compose_w(F):
    w=6; r=0; p=1
    while F:
        if F&1: r^=p
        p=clmul(p,w); F>>=1
    return r
def pal(F,k):
    # t^k F(t+1/t) = sum F_j t^(k-j) (t^2+1)^j
    r=0
    for j in range(k+1):
        if F>>j&1: r^=clmul(1<<(k-j), pw5(j))
    return r
def pw5(j):
    r=1
    for _ in range(j): r=clmul(r,5)
    return r
bad1=bad2=tot1=tot2=0
for n in range(2,23,2):
    subprocess.run(['./chow',str(n),'bits','asl_tmp.bin'],check=True,capture_output=True)
    b=open('asl_tmp.bin','rb').read(); k=n//2
    for low in range(1<<k):
        F=(1<<k)|low
        f=compose_w(F); assert f>>n==1
        lam=-1 if (b[f^(1<<n)]>>2)&1 else 1
        pred=-1 if (F>>(k-1))&1 else 1
        tot1+=1; bad1+=(lam!=pred)
        if F&1:
            g=pal(F,k); lam=-1 if (b[g^(1<<n)]>>2)&1 else 1
            pred=-1 if (F>>1)&1 else 1
            tot2+=1; bad2+=(lam!=pred)
    print(n,'sigma-subring',tot1,bad1,'palindromes',tot2,bad2,flush=True)
import os; os.remove('asl_tmp.bin')
