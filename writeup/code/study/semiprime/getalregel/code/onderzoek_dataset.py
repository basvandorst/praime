# Dataset + automatische toetsing van vermoedens voor de eerste herhaling van kwadratische resten mod n, ALLE n in [2, N].
import math, csv, sys
from collections import Counter, defaultdict
N=int(sys.argv[1]) if len(sys.argv)>1 else 30000
def first_collision(n):
    seen={}
    for k in range(1,2*n+2):
        r=k*k%n
        if r in seen: return k,seen[r],r
        seen[r]=k
    return None
def spf_table(N):
    spf=list(range(N+1))
    for i in range(2,int(N**.5)+1):
        if spf[i]==i:
            for j in range(i*i,N+1,i):
                if spf[j]==j: spf[j]=i
    return spf
spf=spf_table(N)
def factors(n):
    f=[]
    while n>1: f.append(spf[n]); n//=spf[n]
    return f
def divisors(n):
    ds=[1]
    for p,e in Counter(factors(n)).items(): ds=[d*p**k for d in ds for k in range(e+1)]
    return sorted(ds)
def phi(n):
    r=n
    for p in set(factors(n)): r=r//p*(p-1)
    return r
rows=[]
with open('results/dataset_herhaling.csv','w',newline='') as fh:
    w=csv.writer(fh); w.writerow(['n','f','j','d','rest','unieke_resten','2f/n','g=(2f-1)/n','h=f-(n+1)/2','priem','aantal_priemfactoren','kleinste_factor','phi'])
    for n in range(2,N+1):
        k,j,r=first_collision(n); fs=factors(n); isp=len(fs)==1
        d=k-j; row=(n,k,j,d,r,k-1,2*k/n,(2*k-1)/n,k-(n+1)/2,isp,len(fs),fs[0],phi(n))
        rows.append(row); w.writerow(row)
print(f"dataset: {len(rows)} rijen -> results/dataset_herhaling.csv")
# ---- vermoedens toetsen
odd=[r for r in rows if r[0]%2==1 and r[0]>=3]; even=[r for r in rows if r[0]%2==0]
def balanced_odd(n):
    best=None
    for u in divisors(n):
        if u>1 and u*u<=n:
            v=n//u
            if best is None or u+v<best[0]+best[1]: best=(u,v)
    return best
T={}
# T1: oneven n: f = (u+v)/2 voor de gebalanceerde splitsing u>1, of (n+1)/2 als die er niet is of groter uitkomt
bad=[]
for r in odd:
    n,f,j,d=r[0],r[1],r[2],r[3]; b=balanced_odd(n)
    exp=(n+1)//2 if (b is None or (b[0]+b[1])//2>=(n+1)//2) else (b[0]+b[1])//2
    if f!=exp: bad.append((n,f,exp))
T['T1 oneven: f = min((u+v)/2, (n+1)/2)']=(len(bad)==0,bad[:5])
# T2: oneven: d = 1 <=> priem of n=9
bad=[r[0] for r in odd if (r[3]==1)!=(r[9] or r[0]==9)]
T['T2 oneven: d=1 <=> n priem of n=9']=(len(bad)==0,bad[:5])
# T3: oneven: j = (v-u)/2 en d = u (van dezelfde splitsing), dus (d, 2f-d) is de splitsing; d | n
bad=[r[0] for r in odd if r[0]%r[3]!=0 or (r[3]>1 and r[3]*(2*r[1]-r[3])!=r[0])]
T['T3 oneven: d | n en d·(2f−d) = n (d>1)']=(len(bad)==0,bad[:5])
# T4: oneven: h = -(d-1)(2f-d-1)/2   (semipriem: -phi/2)
bad=[r[0] for r in odd if abs(r[8]-(-(r[3]-1)*(2*r[1]-r[3]-1)/2))>1e-9]
T['T4 oneven: h = −(d−1)(2f−d−1)/2']=(len(bad)==0,bad[:5])
bad=[r[0] for r in odd if r[10]==2 and r[11]*r[11]!=r[0] and abs(r[8]+r[12]/2)>1e-9]
T['T4b semipriem pq: h = −φ(n)/2']=(len(bad)==0,bad[:5])
# T5: verschil opeenvolgende resten r_{k+1}-r_k ≡ 2k+1 (mod n) — triviaal maar gecontroleerd op n<=200
bad=[]
for n in range(3,201):
    for k in range(1,n-1):
        if ((k+1)**2%n - k*k%n - (2*k+1))%n: bad.append(n); break
T['T5 r_{k+1} − r_k ≡ 2k+1 (mod n)']=(len(bad)==0,bad[:5])
# T6: tweede botsing bij f + d (oneven samengesteld, zolang < (n+1)/2)
bad=[]; checked=0
for r in odd:
    n,f,d=r[0],r[1],r[3]
    if r[9] or n>5000 or f+d>=(n+1)//2: continue
    seen=set(); hits=[]
    for k in range(1,n):
        rr=k*k%n
        if rr in seen:
            hits.append(k)
            if len(hits)==2: break
        seen.add(rr)
    checked+=1
    if hits[1]!=f+d: bad.append((n,hits,f,d))
T[f'T6 tweede botsing = f + d (oneven samengesteld, {checked} getest)']=(len(bad)==0,bad[:5])
# T7: aantal verschillende kwadraatresten (incl. 0) minus (f-1) bij oneven semipriem pq = ?
vals=Counter()
for r in odd:
    n=r[0]
    if r[10]==2 and r[11]*r[11]!=n and n<=3000:
        q=len({x*x%n for x in range(n)}); vals[(q-(r[1]-1))*4-r[12]]+=1
T['T7 semipriem: 4·(#kwadraatresten − (f−1)) − φ(n) constant?']=(len(vals)==1, dict(vals.most_common(4)))
# E1: even n
cls=defaultdict(Counter)
for r in even:
    n,f,d=r[0],r[1],r[3]
    cls[n%8][(f-n//2, d)]+=1
T['E1 even n: (f − n/2, d) per n mod 8 (top 3)']=(True,{m:cls[m].most_common(3) for m in sorted(cls)})
# E2: even: n=2m met m oneven: f = ?  ; n=4m: ?
bad2=[]; bad4=[]
for r in even:
    n,f,d=r[0],r[1],r[3]
    if n%4==2:
        m=n//2; b=balanced_odd(m) if m>1 else None
        exp=min(n//2+1, (b[0]+b[1]) if b else 10**9)  # u·v=m -> (2u+2v)/2 = u+v
        if f!=exp: bad2.append((n,f,exp))
T['E2 n ≡ 2 mod 4: f = min(n/2+1, u+v) met uv = n/2 gebalanceerd']=(len(bad2)==0,bad2[:6])
# E3: n ≡ 0 mod 4: f = (u+v)/2 over splitsingen n = u·v met u,v even
bad=[]
for r in even:
    n,f=r[0],r[1]
    if n%4==0:
        best=min((u+n//u) for u in divisors(n) if u%2==0 and (n//u)%2==0 and u*u<=n)
        if f!=best//2: bad.append((n,f,best//2))
T['E3 n ≡ 0 mod 4: f = min (u+v)/2 over even u,v met uv = n']=(len(bad)==0,bad[:6])
for k,(ok,info) in T.items(): print(f"  {'JUIST' if ok else 'FOUT '}  {k}   {info if (not ok or 'top' in k or 'constant' in k) else ''}")
# ---- automatische correlaties (Spearman via rangen) tussen kolommen, oneven samengesteld
import statistics
comp=[r for r in odd if not r[9]]
def ranks(xs):
    order=sorted(range(len(xs)),key=lambda i:xs[i]); rk=[0]*len(xs)
    for pos,i in enumerate(order): rk[i]=pos
    return rk
def spearman(a,b):
    ra,rb=ranks(a),ranks(b); ma,mb=statistics.mean(ra),statistics.mean(rb)
    num=sum((x-ma)*(y-mb) for x,y in zip(ra,rb)); den=math.sqrt(sum((x-ma)**2 for x in ra)*sum((y-mb)**2 for y in rb))
    return num/den
cols={'f':1,'d':3,'2f/n':6,'h':8,'aantal_pf':10,'kleinste_factor':11,'phi':12,'n':0}
print("\nSpearman-correlaties (oneven samengesteld, n<=%d):"%N)
for a in ('f','d','2f/n','h'):
    print("  ",a,":",", ".join(f"{b} {spearman([r[cols[a]] for r in comp],[r[cols[b]] for r in comp]):+.2f}" for b in ('n','aantal_pf','kleinste_factor','phi')))
# uitzonderingen: d samengesteld
dc=[r[0] for r in comp if len(factors(r[3]))>=2]
print(f"\nd samengesteld bij {len(dc)} van {len(comp)} oneven samengestelde n (altijd ≥3 priemfactoren? {all(len(factors(x))>=3 for x in dc)}); voorbeelden {dc[:8]}")
print("n met ≥3 priemfactoren maar d priem:",[r[0] for r in comp if r[10]>=3 and len(factors(r[3]))==1][:8])
Rs=sorted(r[6] for r in comp); print(f"2f/n oneven samengesteld: min {Rs[0]:.4f} mediaan {Rs[len(Rs)//2]:.4f} max {Rs[-1]:.4f}; bovengrens (n+3)/(3n)→1/3 bij p=3: max is bij n=15: {Rs[-1]:.4f}")
