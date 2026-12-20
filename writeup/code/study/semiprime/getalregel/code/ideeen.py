# Twaalf formules (A–L) en twintig ideeën: toetsing op de dataset (n <= 30000) + gerichte experimenten.
import csv, math, statistics, random
from collections import Counter, defaultdict
random.seed(8)
rows=[{k:(float(v) if k in ('2f/n','g=(2f-1)/n','h=f-(n+1)/2') else (v=='True' if k=='priem' else int(v))) for k,v in r.items()} for r in csv.DictReader(open('results/dataset_herhaling.csv'))]
rows=[r for r in rows if r['n']>=3]
def spf(n):
    d=2
    while d*d<=n:
        if n%d==0: return d
        d+=1
    return n
def squarefree(n):
    d=2
    while d*d<=n:
        if n%(d*d)==0: return False
        d+=1
    return True
out=[]
P=out.append
# ---- 12 formules als functies van (u,v) = (d, 2f-d)
odd=[r for r in rows if r['n']%2==1]
bad=defaultdict(list)
for r in odd:
    n,f,j,d=r['n'],r['f'],r['j'],r['d']; u,v=d,2*f-d
    if f+j!=v: bad['C=f+j=v'].append(n)
    if (f*j)%n!=((v*v-u*u)//4)%n: bad['D=fj=(v²−u²)/4'].append(n)
    E=f*f-j*j
    if squarefree(n) and E!=n: bad['E=f²−j²=n (kwadraatvrij)'].append(n)
    if E%n!=0: bad['E veelvoud van n'].append(n)
    H=((f-1)**2%n-(j-1)**2%n)%n
    if H!=(-2*d)%n: bad['H=r_{f−1}−r_{j−1}≡−2d'].append(n)
    if (f*f+j*j)%n!=((u*u+v*v)//2)%n: bad['J=(u²+v²)/2'].append(n)
P("## 12 formules — identiteiten in (u,v)=(d,2f−d), getoetst op alle oneven n ≤ 30000")
for k in ['C=f+j=v','D=fj=(v²−u²)/4','E=f²−j²=n (kwadraatvrij)','E veelvoud van n','H=r_{f−1}−r_{j−1}≡−2d','J=(u²+v²)/2']:
    P(f"  {k}: {'JUIST' if not bad[k] else 'FOUT bij '+str(bad[k][:6])}")
Esq=Counter((r['f']**2-r['j']**2)//r['n'] for r in odd if not squarefree(r['n']))
P(f"  E/n voor niet-kwadraatvrije oneven n: verdeling {dict(Esq.most_common(6))}")
# controle van de voorbeelden van de gebruiker
def rk(k,n): return k*k%n
P(f"  controle voorbeelden gebruiker: H(77)={(rk(8,77)-rk(1,77))%77} (gebruiker 63) | H(69)={(rk(12,69)-rk(9,69))%69} (gebruiker 23: r_9=81 mod 69=12, niet 52) | H(191)={(rk(95,191)-rk(94,191))%191} (gebruiker 142: r_94=50, niet 96)")
# ---- idee 13 netwerk: graden
P("\n## idee 13 botsingsnetwerk (knopen 1..n−1, kant bij gelijke rest), oneven semipriemen n ≤ 3000")
ok=0;tot=0
for r in odd:
    n=r['n']
    if n>3000 or r['aantal_priemfactoren']!=2 or not squarefree(n): continue
    cnt=Counter(k*k%n for k in range(1,n)); deg=Counter(cnt[k*k%n]-1 for k in range(1,n))
    tot+=1; p=r['kleinste_factor']; q=n//p
    if deg[3]==(p-1)*(q-1) and deg[1]==p+q-2 and deg[0]==0: ok+=1
P(f"  graad 3 voor φ(n) knopen, graad 1 voor p+q−2 = 2f−2 knopen, geen isolaten: {ok}/{tot}")
# ---- idee 9/12: machten
P("\n## idee 9/12: eerste herhaling van i⁴ en i³ vs i² (oneven n ≤ 30000)")
def first_rep(n,e,kmax):
    seen={}
    for k in range(1,kmax):
        r=pow(k,e,n)
        if r in seen: return k,seen[r]
        seen[r]=k
    return None
c4=Counter(); c3=Counter(); ratio3=[]
for r in odd:
    n,f=r['n'],r['f']
    if n>30000: continue
    k4=first_rep(n,4,f+1)
    if k4 and k4[0]<f:
        k,j=k4; g=math.gcd(k-j,n); g2=math.gcd(k+j,n); informative=(1<g<n) or (1<g2<n)
        c4['eerder dan f, met factor' if informative else 'eerder dan f, zonder factor (k²≡−j²)']+=1
    else: c4['zelfde als f']+=1
    if n%3==0 or r['priem']: continue
    k3=first_rep(n,3,int(3*math.sqrt(n))+50)
    if k3: c3['k³-herhaling < 3√n']+=1; ratio3.append(k3[0]/math.sqrt(n))
    else: c3['geen k³-herhaling < 3√n']+=1
P(f"  i⁴: {dict(c4)}")
P(f"  i³ (samengesteld, 3∤n): {dict(c3)}; k₃/√n mediaan {statistics.median(ratio3):.2f}" if ratio3 else "  i³: geen data")
# ---- idee 17: t_i = r_i² + r_i
P("\n## idee 17: getransformeerde reeks t_i = r_i² + r_i (mod n): eerste herhaling f_t")
def first_t(n):
    seen={}
    for k in range(1,n):
        r=k*k%n; t=(r*r+r)%n
        if t in seen: return k,seen[t]
        seen[t]=k
grp=defaultdict(list); kind=Counter()
for r in odd:
    n=r['n']
    if n>30000: continue
    k,j=first_t(n); typ='r-botsing' if k*k%n==j*j%n else 'k²+j²≡−1'
    kind[typ]+=1
    if r['priem']: grp[('priem', n%4)].append(k/math.sqrt(n))
    elif r['aantal_priemfactoren']==2 and squarefree(n):
        p=r['kleinste_factor']; q=n//p; grp[('pq', p%4, q%4)].append(k/math.sqrt(n))
P(f"  soort eerste t-botsing: {dict(kind)}")
for key in sorted(grp, key=str):
    L=grp[key]; P(f"  klasse {key}: aantal {len(L)}, f_t/√n gemiddeld {statistics.mean(L):.3f}, mediaan {statistics.median(L):.3f}")
# ---- idee 18: resonantie
P("\n## idee 18: resonantie f(n) vs f(n+1), f(n+2)")
def spearman(a,b):
    def ranks(xs):
        o=sorted(range(len(xs)),key=lambda i:xs[i]); rk=[0]*len(xs)
        for pos,i in enumerate(o): rk[i]=pos
        return rk
    ra,rb=ranks(a),ranks(b); ma,mb=statistics.mean(ra),statistics.mean(rb)
    return sum((x-ma)*(y-mb) for x,y in zip(ra,rb))/math.sqrt(sum((x-ma)**2 for x in ra)*sum((y-mb)**2 for y in rb))
F={r['n']:r['f'] for r in rows}
pairs1=[(F[n],F[n+1]) for n in range(3,29999)]; pairs2=[(F[n]/n,F[n+2]/(n+2)) for n in range(3,29998,2)]
P(f"  Spearman(f(n), f(n+1)) over alle n: {spearman(*zip(*pairs1)):+.3f};  Spearman(f(n)/n, f(n+2)/(n+2)) over oneven n: {spearman(*zip(*pairs2)):+.3f}")
# ---- idee 10/11: (ci)² en (i+a)²
P("\n## idee 10/11: (c·i)² en (i+a)² (oneven kwadraatvrije samengestelde n ≤ 3000)")
same=0;tot=0;shift_ok=0;shift_tot=0
for r in odd:
    n,f,j=r['n'],r['f'],r['j']
    if n>3000 or r['priem'] or not squarefree(n): continue
    for c in (2,3,5,7):
        if math.gcd(c,n)!=1: continue
        tot+=1; seen={}
        for k in range(1,n):
            rr=(c*k)**2%n
            if rr in seen: same+= (k==f); break
            seen[rr]=k
    for a in (1,2,3):
        if j-a<1: continue
        shift_tot+=1; seen={}
        for k in range(1,n):
            rr=(k+a)**2%n
            if rr in seen: shift_ok+= (k==f-a); break
            seen[rr]=k
P(f"  (c·i)² met ggd(c,n)=1: zelfde f in {same}/{tot}   |   (i+a)²: f_a = f − a (als j > a) in {shift_ok}/{shift_tot}")
# ---- idee 16: kruisbotsingen tussen (i+a)² en (i+b)²
P("\n## idee 16: parallelle reeksen a,b ∈ {0,1,2,3}: eerste kruisbotsing (i+a)² ≡ (j+b)², positie max(i,j) t.o.v. f")
gain=Counter()
for r in odd:
    n,f=r['n'],r['f']
    if n>3000 or r['priem'] or not squarefree(n): continue
    best=f
    for a in range(4):
        for b in range(a+1,4):
            seen={}
            for i in range(1,f+1):
                seen[(i+a)**2%n]=i
                rb=(i+b)**2%n
                if rb in seen and seen[rb]!=i:
                    ii=seen[rb]
                    if math.gcd(abs((i+b)-(ii+a)),n) not in (1,n): best=min(best,i); break
    gain['eerder dan f' if best<f else 'niet eerder']+=1
P(f"  {dict(gain)}  (kruisbotsingen zijn verschoven gewone botsingen: geen winst in orde)")
# ---- idee 20: zelfrefererende reeks
P("\n## idee 20: x_{i+1} = (x_i + d)² mod n vanaf x_0 = 1 — cykellengte (oneven semipriemen n ≤ 5000)")
cyc=[]; fac=0; tot=0
for r in odd:
    n,d=r['n'],r['d']
    if n>5000 or r['aantal_priemfactoren']!=2 or not squarefree(n): continue
    tot+=1; x=1; seen={}
    for i in range(1,4*n):
        x=(x+d)*(x+d)%n
        if x in seen: cyc.append(i-seen[x]); break
        seen[x]=i
    p=r['kleinste_factor']
    # mod p is dit zuiver kwadrateren (d ≡ 0 mod p): cykel deelt een deler van p−1
P(f"  {tot} getallen; cykellengte mediaan {statistics.median(cyc):.0f}, max {max(cyc)}; modulo p is het proces x→x² (want d ≡ 0 mod p)")
# ---- prefix-functionalen: stelling + één numerieke illustratie (idee 1,2,3,5,6,7,8,14,15,19)
P("\n## ideeën 1,2,3,5,6,7,8,14,15,19: functionalen van het voorstuk")
P("  Stelling: r_i = i² − n·⌊i²/n⌋ voor i < f, dus elke functie van (r_1..r_f) is een functie van (n, f) alleen. Idee 6: P_i = r_i + 2i + 1 ≡ r_{i+1}: 100 % voorspelbaar (triviaal).")
ok=0
for r in odd[:3000]:
    n,f=r['n'],r['f']
    if all(((k+1)**2%n)==((k*k%n)+2*k+1)%n for k in range(1,f)): ok+=1
P(f"  numeriek: P_i = r_{{i+1}} voor alle i < f bij {ok}/3000 getallen")
open('results/ideeen.txt','w').write('\n'.join(out)); print('\n'.join(out))
