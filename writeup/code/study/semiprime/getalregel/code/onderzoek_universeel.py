# Universele formule: f(n) = min{ (u+v)/2 : 1 <= u < v, u ≡ v (mod 2), n | u·v }  (j = (v-u)/2 >= 1).  Toets op ALLE n in [2,30000] tegen de dataset.
import csv, math
rows=[r for r in csv.DictReader(open('results/dataset_herhaling.csv')) if int(r['n'])<=12000]
def f_formula(n):
    best=None
    for u in range(1,n):
        g=math.gcd(u,n); step=n//g           # v moet veelvoud van n/g zijn
        if step%2==0 and u%2==1: continue      # even veelvoud kan nooit de pariteit van oneven u hebben
        v=((u//step)+1)*step
        tries=0
        while (v-u)%2:
            v+=step; tries+=1
            if tries>2: break
        if (v-u)%2: continue
        k=(u+v)//2
        if best is None or k<best: best=k
        if u>=best: break                     # (u+v)/2 > u >= best: klaar
    return best
bad=[]
for r in rows:
    n=int(r['n']); f=int(r['f'])
    if f_formula(n)!=f: bad.append((n,f,f_formula(n)))
print("universele formule f = min (u+v)/2 over n | uv, u<v, u≡v mod 2:", "JUIST voor alle n in [2,12000]" if not bad else f"FOUT bij {bad[:8]}")
# gevolgen per klasse
import collections
cls=collections.Counter()
for r in rows:
    n=int(r['n']); f=int(r['f']); d=int(r['d']); pr=r['priem']=='True'; npf=int(r['aantal_priemfactoren']); kf=int(r['kleinste_factor'])
    if n%2==1:
        if pr: cls['oneven priem: f=(n+1)/2, d=1']+= (f==(n+1)//2 and d==1)
        elif kf*kf==n and npf==2: cls['oneven p²: f=2p, d=p (p>=5)']+= (f==2*kf and d==kf) if kf>=5 else 0
    else:
        if n%4==2 and npf==2 and kf==2: cls['n=2q (q priem): f=n/2+1, d=2']+= (f==n//2+1 and d==2)
        if n%4==0 and (n//4)>1 and all(x!=2 for x in [int(r['kleinste_factor'])] ) : pass
print(dict(cls))
# n=2q controle-aantal
tot2q=sum(1 for r in rows if int(r['n'])%4==2 and int(r['aantal_priemfactoren'])==2 and int(r['kleinste_factor'])==2); print("aantal n=2q:",tot2q)
# even n: d altijd even? f-n/2 waarden
ev=[r for r in rows if int(r['n'])%2==0]
print("even n: d altijd even?", all(int(r['d'])%2==0 for r in ev), "| d=2 bij", sum(1 for r in ev if int(r['d'])==2), "van", len(ev))
# n ≡ 0 mod 4, n=4m: f = min over even u<v met n|uv -> vergelijk met f(m)? 
pairs=collections.Counter()
for r in rows:
    n=int(r['n'])
    if n%4==0 and n//4>=3:
        m=n//4; fm=int(rows[m-2]['f']); fn=int(r['f'])
        pairs[fn-fm]+=1
print("n=4m: f(4m) - f(m) verdeling (top5):",pairs.most_common(5))
