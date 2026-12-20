#!/usr/bin/env python3
"""Leer-experiment: hoeveel informatie (bits) dragen goedkope kenmerken van n over d = f − ⌈n^¼⌉ en over de grootte van d?"""
import math, itertools, random
from collections import Counter, defaultdict
random.seed(7)
primes=[p for p in range(3,1500) if all(p%d for d in range(2,int(p**.5)+1))]
data=[]
for p,q in itertools.combinations(primes,2):
    m=p*q
    if m>=40000: continue
    n=m*m; f=(p+q)//2; c4=math.ceil(n**0.25-1e-9); data.append((n,m,f,f-c4))
print("aantal (pq)² met pq < 40000:",len(data))
def dsum(x,b):
    s=0
    while x: s+=x%b; x//=b
    return s
def frac_bin(x,k): return int((x-math.floor(x))*k)
feats={}
for k in (3,4,5,7,8,9,11,12,13,16,24,32,48,64,128):
    feats[f"n mod {k}"]=lambda n,m,k=k: n%k
    feats[f"√n mod {k}"]=lambda n,m,k=k: m%k
for b in (2,3,5,7,10):
    feats[f"cijfersom(n) base {b}"]=lambda n,m,b=b: dsum(n,b)
    feats[f"cijfersom(√n) base {b}"]=lambda n,m,b=b: dsum(m,b)
for k in (4,8,16):
    feats[f"frac(n^¼)·{k}"]=lambda n,m,k=k: frac_bin(n**0.25,k)
    feats[f"frac(√n^(1/2))·{k} (zelfde)"]=None
feats={k:v for k,v in feats.items() if v}
feats["bits(n)"]=lambda n,m: n.bit_length()
feats["popcount(n)"]=lambda n,m: bin(n).count("1")
feats["laatste 2 cijfers n"]=lambda n,m: n%100
feats["eerste cijfer n"]=lambda n,m: int(str(n)[0])
def H(xs):
    c=Counter(xs); N=len(xs); return -sum(v/N*math.log2(v/N) for v in c.values())
def MI(xs,ys): return H(xs)+H(ys)-H(list(zip(xs,ys)))
targets={"d = f−⌈n^¼⌉ (exact)":[r[3] for r in data],
         "d mod 2":[r[3]%2 for r in data],
         "f mod 4":[r[2]%4 for r in data],
         "d ≤ 1 (puzzelregime)":[int(r[3]<=1) for r in data],
         "log2(d+1) afgerond (grootte)":[round(math.log2(r[3]+1)) for r in data]}
print()
for tn,ty in targets.items():
    res=[]
    for fn,fv in feats.items():
        xs=[fv(r[0],r[1]) for r in data]
        res.append((MI(xs,ty),fn))
    res.sort(reverse=True)
    print(f"doel: {tn:32s} H = {H(ty):.3f} bits | beste kenmerken: " + ", ".join(f"{fn} {mi:.3f}" for mi,fn in res[:4]))
# houdbaarheid: train/test op 'd ≤ 1' met beste kenmerkenpaar vs basislijn
print()
ty=targets["d ≤ 1 (puzzelregime)"]; idx=list(range(len(data))); random.shuffle(idx); tr=set(idx[:len(idx)*2//3])
def acc(fnames):
    table=defaultdict(Counter)
    for i in idx:
        key=tuple(feats[f](data[i][0],data[i][1]) for f in fnames)
        if i in tr: table[key][ty[i]]+=1
    ok=tot=0
    for i in idx:
        if i in tr: continue
        key=tuple(feats[f](data[i][0],data[i][1]) for f in fnames)
        pred=table[key].most_common(1)[0][0] if table[key] else 0
        ok+= pred==ty[i]; tot+=1
    return ok/tot
base=max(Counter(ty[i] for i in idx if i not in tr).values())/sum(1 for i in idx if i not in tr)
print(f"basislijn (altijd 'nee'): {base:.3f}")
for combo in (["n mod 16"],["√n mod 48"],["n mod 64","cijfersom(n) base 10"],["√n mod 48","frac(n^¼)·16"],["n mod 128","√n mod 48","popcount(n)"]):
    print(f"testnauwkeurigheid {combo}: {acc(combo):.3f}")
print("\nverdeling van d: ", sorted(Counter(r[3] for r in data).items())[:12], "... max", max(r[3] for r in data))
