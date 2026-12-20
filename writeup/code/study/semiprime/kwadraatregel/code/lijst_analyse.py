import sys, math, json
sys.path.insert(0, '.')
from r14_common import zeef
D='../data/'
toks=[]
for i in (1,2,3):
    toks += open(D+f'lijst_fb_{i}.txt').read().split()
pairs=[tuple(map(int,t.split('-'))) for t in toks]
N=len(pairs)
M=max(f*f-b*b for f,b in pairs)
isp=zeef(2*M+10)
rows=[]
fouten=[]
for i,(f,b) in enumerate(pairs):
    m=f*f-b*b; p=f-b; q=f+b
    ok = p<q and p>=3 and isp[p] and isp[q]
    rows.append((i,f,b,m,p,q,ok))
    if not ok: fouten.append((i,f,b,m,p,q))
ms=[r[3] for r in rows]
# volledigheid: alle oneven kwadraatvrije semipriemen pq (3<=p<q) <= M
semi=[]
for p in range(3,int(math.isqrt(M))+1):
    if not isp[p]: continue
    for q in range(p+2, M//p+1, 2):
        if isp[q]: semi.append(p*q)
semi.sort()
semiset=set(semi); mset=set(ms)
ontbreekt=sorted(semiset-mset)
teveel=sorted(mset-semiset)
dubbel=[m for m in mset if ms.count(m)>1]
stijgend=all(ms[i]<ms[i+1] for i in range(N-1))
dalingen=[(i,ms[i],ms[i+1]) for i in range(N-1) if ms[i]>=ms[i+1]]
out=[]
out.append(f"Geplakte lijst: {N} paren a² − b² (laatste paar 150² − ?² afgebroken, weggelaten). Maximum m = {M} = {rows[ms.index(M)][4]}·{rows[ms.index(M)][5]}.")
out.append(f"Elke a² − b² = (a−b)(a+b) met a−b en a+b beide oneven priem: {sum(r[6] for r in rows)}/{N}. Fouten: {fouten[:10]}")
out.append(f"Strikt stijgend in m: {stijgend}; dalingen: {dalingen[:10]}")
out.append(f"Alle oneven kwadraatvrije semipriemen ≤ {M}: {len(semi)}; in lijst {len(mset)}; ontbrekend {len(ontbreekt)}: {ontbreekt[:40]}; te veel: {teveel[:10]}; dubbel: {dubbel[:10]}")
# logica: lijnen per p
from collections import Counter
cp=Counter(r[4] for r in rows)
out.append("Aantal per kleinste priem p: "+", ".join(f"{p}:{c}" for p,c in sorted(cp.items())[:16])+" …")
out.append(f"Lijn per p: f = m/(2p) + p/2 en b = m/(2p) − p/2; controle exact: {sum(2*r[1]*r[4]==r[3]+r[4]*r[4] for r in rows)}/{N}; raaklijn aan f=√m in m=p².")
d=[r[1]-math.isqrt(r[3]-1)-1 for r in rows]  # f - ceil(sqrt m)
d=[r[1]-(math.isqrt(r[3])+(0 if math.isqrt(r[3])**2==r[3] else 1)) for r in rows]
cd=Counter(d)
out.append(f"Hyperboolstappen d = f − ⌈√m⌉: d=0 {cd[0]} ({100*cd[0]/N:.1f} %), d=1 {cd[1]}, d≤2 {cd[0]+cd[1]+cd[2]} ({100*(cd[0]+cd[1]+cd[2])/N:.1f} %), mediaan {sorted(d)[N//2]}, max {max(d)}.")
cb=Counter(r[2] for r in rows)
out.append("b-telling (b: aantal): "+", ".join(f"{b}:{cb[b]}" for b in range(1,21)))
# b even/oneven pariteit: f en b verschillende pariteit? p=f-b oneven => f,b verschillende pariteit
out.append(f"f en b verschillende pariteit (want p oneven): {sum((r[1]+r[2])%2==1 for r in rows)}/{N}.")
# b=1 tweelingen, b multiples of 3 count
out.append(f"b deelbaar door 3: {sum(r[2]%3==0 for r in rows)} ({100*sum(r[2]%3==0 for r in rows)/N:.1f} %), verwacht zonder structuur 33 %; Hardy–Littlewood-gewicht 2 voor 3|b.")
# volgorde-logica: gaps between consecutive m
gaps=Counter(ms[i+1]-ms[i] for i in range(N-1))
out.append("Verschillen tussen opeenvolgende m: "+", ".join(f"{g}:{c}" for g,c in sorted(gaps.items())[:12])+" …; alle even.")
# maker rows positions
for mm in (15,21,39,65,91,1225,13225):
    if mm in mset: out.append(f"  m={mm} staat op positie {ms.index(mm)+1}")
# large b fraction: p=3 rows have b = (m/3-3)/2
out.append(f"Grootste f: {max(r[1] for r in rows)} (p=3, m={max(rows,key=lambda r:r[1])[3]}); grootste b: {max(r[2] for r in rows)}.")
open('../results/lijst_analyse.txt','w').write("\n".join(out)+"\n")
print("\n".join(out))
json.dump({'rows':[(r[1],r[2],r[3],r[4],r[5],d[i]) for i,r in enumerate(rows)], 'ontbreekt':ontbreekt, 'teveel':teveel}, open('../results/lijst_rows.json','w'))
