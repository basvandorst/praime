import collections, time
t=time.time()
def run(a0, limit=10**7):
    a=a0; seq=[a]
    while True:
        y=a%10
        base=a+10*y
        nxt=None
        for x in range(1,10):
            cand=base+x
            if int(str(cand)[0])==x: nxt=cand;break
        if nxt is None: return seq
        a=nxt; seq.append(a)
        if len(seq)>limit: return seq
s1=run(1)
print('A121805 terms',len(s1),'last',s1[-1],'time',round(time.time()-t,1))
diffs=[b-a for a,b in zip(s1,s1[1:])]
C=collections.Counter(diffs)
print('count D=5,55:',C[5],C[55],' D=15,65:',C[15],C[65],' D=4,24,44,64,84:',[C[k] for k in (4,24,44,64,84)])
# invariant: within a stretch of leading digit x, last digit y -> (y+x) mod 10. Record (leading digit, set of last digits seen) per decade
per=collections.defaultdict(set)
for a,b in zip(s1,s1[1:]):
    x=int(str(b)[0]); k=len(str(b))
    per[(k,x)].add(a%10)
for k in sorted({kk for kk,_ in per}):
    print('decade',k,{x:''.join(map(str,sorted(per[(k,x)]))) for x in range(1,10) if (k,x) in per})
