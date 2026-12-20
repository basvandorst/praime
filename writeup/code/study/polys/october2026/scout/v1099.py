import numpy as np, time
t=time.time()
d=9699690
TOP=60_000_000
LIM=TOP+9*d+1
s=np.ones(LIM//2+1,dtype=bool);s[0]=False
for i in range(3,int(LIM**.5)+1,2):
    if s[i//2]: s[i*i//2::i]=False
def isp(n): return n==2 or (n%2==1 and s[n//2])
cand=np.nonzero(s[:TOP//2])[0]*2+1
cand=cand[cand>2]
ok=cand
for k in range(1,10):
    ok=ok[s[(ok+k*d)//2]]
aps=[int(x) for x in ok]
print('AP-10 starts with d=19# below',TOP,':',len(aps),aps,'time',round(time.time()-t,1))
# disjointness: starts congruent mod d would overlap only if difference < 10d
starts=[]
for a in aps:
    if all(abs(a-b)%d!=0 or abs(a-b)>=10*d for b in starts): starts.append(a)
B=len(starts)
I=starts
c=[0]*B
for m in range(1,B):
    c[m]=(I[m]-I[m-1]-10*d)-sum(c[j] for j in range(1,m) if m%j==0)
def H(n):
    return I[0]+d*n+sum(c[j]*(n//(10*j)) for j in range(1,B))
vals=[H(n) for n in range(10*B)]
from gmpy2 import is_prime
print('blocks',B,'n range 0..',10*B-1,'all prime',all(is_prime(v) for v in vals),'distinct',len(set(vals)))
print('H[n] =',I[0],'+',d,'*n',' '.join(f'{c[j]:+d}*floor(n/{10*j})' for j in range(1,B)))
