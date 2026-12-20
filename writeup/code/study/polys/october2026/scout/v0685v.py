import json
from sympy import isprime
d=json.load(open('/tmp/prime/scout/v0685.json'))
B={int(k):v for k,v in d['blocks'].items()}; base={int(k):v for k,v in d['base'].items()}
for c,b in B.items():
    assert sorted(b)==list(range(31)) and b[0]==0 and b[-1]==30
    for x,y in zip(b,b[1:]):
        s=2*c+x+y; assert s%2==1 and (s%3==0 or s%5==0)
def build(N):
    N0=15+(N-15)%30; seq=list(base[N0]); n=N0
    while n<N:
        seq+= [n+o for o in B[n%15][1:]]; n+=30
    return seq
bad=0
for N in range(15,3001):
    s=build(N)
    ok = sorted(s)==list(range(1,N+1)) and all((a+b)%2 and not isprime(a+b) and a+b>1 for a,b in zip(s,s[1:]))
    bad+= not ok
print("bad",bad); print(base[15]); print(B[0])
