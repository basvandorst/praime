import sys,math,subprocess
from collections import defaultdict
ODD=0xAAAAAAAAAAAA; EVEN=0x555555555555
for n in range(12,23):
    subprocess.run(['./chow',str(n),'mu','fib_tmp.bin'],check=True,capture_output=True)
    d=open('fib_tmp.bin','rb').read(); N=1<<n
    mu=[c-256 if c>127 else c for c in d]
    for name,mask in (('fixB(vary A)',ODD),('fixA(vary B)',EVEN)):
        sums=defaultdict(int); sq=defaultdict(int)
        for x in range(N):
            k=x&mask; sums[k]+=mu[x]; sq[k]+=mu[x]*mu[x]
        r=[sums[k]**2/sq[k] for k in sums if sq[k]>0]
        m=sum(r)/len(r)
        mx=max(sums.values(),key=abs); 
        big=max(r)
        print(n,name,'fibres',len(sums),'mean M^2/#sqfree',round(m,3),'max ratio',round(big,1),'fibre size',N//len(sums))
import os; os.remove('fib_tmp.bin')
