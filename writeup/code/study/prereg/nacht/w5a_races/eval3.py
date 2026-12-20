import json, sys
from engine import counts
P=json.load(open('PRED_3.json'))
N0,N1=241,1000
tot=dict(rank_ok=0,rank_wrong=0,tie_cases=0,tie_bad=0,golden_bad=0)
for M in map(int,open('moduli.txt').read().split()):
    G,pi=counts(M,N1)
    ix={r:i for i,r in enumerate(G)}
    rw=0
    for n in range(N0,N1+1):
        c=pi[n]
        groups=P['rank'][str(M)][str(n)]
        for gi in range(len(groups)):
            for gj in range(gi+1,len(groups)):
                for a in groups[gi]:
                    for b in groups[gj]:
                        if c[ix[b]]>c[ix[a]]: tot['rank_ok']+=1
                        else: tot['rank_wrong']+=1; rw+=1
        if str(M) in P['ties']:
            d={}
            for r,v in zip(G,c): d.setdefault(v,[]).append(r)
            part=sorted(sorted(p) for p in d.values() if len(p)>1)
            tot['tie_cases']+=1
            if part!=P['ties'][str(M)][str(n)]: tot['tie_bad']+=1; print('tie mismatch',M,n,flush=True)
        if M==19:
            s=(c[ix[6]]>c[ix[7]])-(c[ix[6]]<c[ix[7]])
            if s!=P['golden'][str(n)]: tot['golden_bad']+=1; print('golden mismatch',n,s,P['golden'][str(n)],flush=True)
    print(M,len(G),'rank wrong',rw,tot,flush=True)
print('FINAL',tot)
