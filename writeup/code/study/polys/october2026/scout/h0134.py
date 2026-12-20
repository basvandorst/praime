import sys, random, subprocess, gmpy2
from sympy import primerange
T={1:3,3:7,7:9,9:1,0:0,2:2,4:4,5:5,6:6,8:8}
def tr(s,i):
    for _ in range(i): s=''.join(str(T[int(c)]) for c in s)
    return s
mode=sys.argv[1]; n=int(sys.argv[2]); seed=int(sys.argv[3]); maxout=int(sys.argv[4])
random.seed(seed)
ACT=[1,3,7,9]; INA=[0,2,4,5,6,8]
k1=k2=6 if mode=='q4' else 5
if mode=='q4':
    s1=ACT; s2=ACT
    head=[random.choice(ACT) for _ in range(n-k1-k2)]
    head[random.randrange(1,len(head))]=random.choice(INA)
    lastfix=None
else:
    s1=INA; s2=INA
    head=[random.choice([2,4,5,6,8])]+[random.choice(INA) for _ in range(n-k1-k2-1)]
head=''.join(map(str,head))
qs=list(primerange(2,8192))
K=k1+k2
if mode=='q3':
    qs=list(primerange(2,8192))
lines=[f"{len(qs)} {k1} {k2} {len(s1)} {len(s2)}",' '.join(map(str,qs))]
H=[]
for i in range(4):
    hv=int(tr(head,i))
    if mode=='q3': hv=hv*10**(K+1)+[1,3,7,9][i]
    else: hv=hv*10**K
    H+= [hv%q for q in qs]
lines.append(' '.join(map(str,H)))
lines.append(' '.join(map(str,s1))); lines.append(' '.join(map(str,s2)))
lines.append(' '.join(str(T[d]) for d in range(10)))
fn=f'/tmp/prime/scout/h0134_{mode}_{seed}.in'
open(fn,'w').write('\n'.join(lines)+'\n')
lines[0]=f"{len(qs)} {k1} {k2} {len(s1)} {len(s2)} {1 if mode=='q3' else 0}"
open(fn,'w').write('\n'.join(lines)+'\n')
out=subprocess.run(['/tmp/prime/scout/h0134c',fn,str(maxout)],capture_output=True,text=True).stdout.split('\n')
def num(a,b,i):
    da=[];t=a
    for _ in range(k1): da.append(s1[t%len(s1)]); t//=len(s1)
    db=[];t=b
    for _ in range(k2): db.append(s2[t%len(s2)]); t//=len(s2)
    tail=''.join(map(str,reversed(da)))+''.join(map(str,reversed(db)))
    s=head+tail+('1' if mode=='q3' else '')
    return tr(s,i)
cnt=0;best=0
for line in out:
    if not line: continue
    a,b=map(int,line.split()); cnt+=1
    ok=0
    for i in range(4):
        if gmpy2.is_prime(int(num(a,b,i)),1): ok+=1
        else: break
    best=max(best,ok)
    if ok==4:
        print('FOUND',[num(a,b,i) for i in range(4)]); break
print('survivors tested',cnt,'best chain',best)
