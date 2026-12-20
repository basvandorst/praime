import json
ex=json.load(open('exact240_test.json')); P=json.load(open('PRED_2.json'))
def part(E,n):
    d={}
    for r,v in zip(E['G'],E['pi'][str(n)]): d.setdefault(v,[]).append(r)
    return sorted(sorted(p) for p in d.values() if len(p)>1)
bad=[];cases=0
for M,T in P['ties'].items():
    for n,pp in T.items():
        cases+=1
        if part(ex[M],int(n))!=pp: bad.append((M,n))
print('L2-1 (modulus,n) cases',cases,'mismatches',len(bad),bad[:10])
ok=wr=0; ws=[]
for M,L in P['leaders'].items():
    E=ex[M]
    for n,lst in L.items():
        pi=dict(zip(E['G'],E['pi'][n]))
        for a,b,s in lst:
            d=pi[a]-pi[b]
            if d!=0 and (d>0)==(s>0): ok+=1
            else: wr+=1; ws.append((M,n,a,b,s,d))
print('L2-2 correct',ok,'wrong',wr,ws[:5])
E=ex['19']; f=0
for n in range(121,241):
    p=dict(zip(E['G'],E['pi'][str(n)])); t=p[6]==p[7]; pred=(n%2==1 and n%10!=5) or n%20==0
    f+=t!=pred
print('L2-3 failures',f,'of 120')
