import json
from predict import model
ex=json.load(open('exact240_test.json'))
PER={7:3,11:7,13:7,19:60,25:60,31:60,73:9,91:9,109:1,49:21,35:21,4:2,8:8,16:24,32:24,5:2,15:8,17:24,21:12,28:6,69:14,12:2}
N0,N1,FLOOR=241,1000,1e-8
def part(E,n):
    d={}
    for r,v in zip(E['G'],E['pi'][str(n)]): d.setdefault(v,[]).append(r)
    return sorted(sorted(p) for p in d.values() if len(p)>1)
out={'ties':{},'rank':{},'golden':{}}
for M in map(int,open('moduli.txt').read().split()):
    G,F,Bk,Bu=model(M,N1)
    if M!=64:
        p=PER.get(M,1); T={}
        for n in range(N0,N1+1):
            m=n
            while m>240: m-=p
            assert m>=61
            T[n]=part(ex[str(M)],m)
        out['ties'][M]=T
    R={}
    for n in range(N0,N1+1):
        order=sorted(range(len(G)),key=lambda i:F[n][i])
        groups=[[G[order[0]]]]
        for a,b in zip(order,order[1:]):
            if F[n][b]-F[n][a]>FLOOR: groups.append([G[b]])
            else: groups[-1].append(G[b])
        R[n]=groups
    out['rank'][M]=R
    if M==19:
        ix={r:i for i,r in enumerate(G)}
        gs={}
        E=ex['19']
        def sgn(n):
            if n<=240:
                p=dict(zip(E['G'],E['pi'][str(n)])); return (p[6]>p[7])-(p[6]<p[7])
            if (n%2==1 and n%10!=5) or n%20==0: return 0
            if n%20==10: return sgn(n//2)
            d=F[n][ix[6]]-F[n][ix[7]]
            assert abs(d)>FLOOR
            return 1 if d>0 else -1
        for n in range(N0,N1+1): gs[n]=sgn(n)
        out['golden']=gs
json.dump(out,open('PRED_3.json','w'))
print('done')
