"""Ronde 16, idee 1: vier-priemen-model, b-permutatie en figuratieve sommen van de vijf makerrijen."""
import sys, math, random, itertools, time
sys.path.insert(0, '.')
from r14_common import priemen, controle
t0 = time.time()
random.seed(16)
MAKER = [(225,4),(441,5),(1521,8),(4225,9),(8281,10)]
def pqfb(n):
    m = math.isqrt(n)
    for p in range(3, math.isqrt(m)+1):
        if m % p == 0: q = m//p; return p, q, (p+q)//2, (q-p)//2
rows = [pqfb(n) for n,_ in MAKER]
out = []
def P(*a): s = ' '.join(str(x) for x in a); print(s); out.append(s)

P("Makerrijen (p,q,f,b):", rows)
primes_used = sorted({x for p,q,_,_ in rows for x in (p,q)})
P("Gebruikte priemen:", primes_used, "-> alle paren:", [p*q for p,q in itertools.combinations(primes_used,2)])
bs = [b for *_,b in rows]; fs = [f for _,_,f,_ in rows]; ms = [p*q for p,q,_,_ in rows]
P("b-waarden:", bs, "permutatie van 1..5:", sorted(bs)==[1,2,3,4,5])
P("Weggelaten paar 35 = 5*7: f=6, b=1 (dubbel b met 15=3*5)")

# figuratieve getallen
def is_tri(x): return x>0 and math.isqrt(8*x+1)**2 == 8*x+1
def is_sq(x): return x>0 and math.isqrt(x)**2 == x
def is_tet(x):
    k = round((6*x)**(1/3))
    return any(j*(j+1)*(j+2)//6 == x for j in range(max(1,k-2), k+3))
def figur(vals):
    """aantal van de 5 sommen dat driehoeks-, kwadraat- of tetraedergetal is"""
    return sum(1 for v in vals if is_tri(v) or is_sq(v) or is_tet(v))
def sommen(rws):
    f=[r[2] for r in rws]; b=[r[3] for r in rws]; m=[r[0]*r[1] for r in rws]
    return [sum(f), sum(b), sum(m), sum(x*x for x in f), sum(x*x for x in b)]
S = sommen(rows)
P("Sommen Σf, Σb, Σ√n, Σf², Σb² =", S, "figuratief:", figur(S), "van 5",
  "(36=T8=6², 15=T5, 231=T21, 286=Tet11, 55=T10)")
pf = math.prod(fs); P("Πf =", pf, "= 120² :", pf == 120**2, "; Πb =", math.prod(bs), "= 5!")

# Populaties
pr = [p for p in priemen(300) if p > 2]
pop230 = [(p,q,(p+q)//2,(q-p)//2) for p,q in itertools.combinations(pr,2) if p*q <= 230]
pop8 = [(p,q,(p+q)//2,(q-p)//2) for p,q in itertools.combinations(pr[:8],2)]
P("\nPopulaties: pq<=230:", len(pop230), "paren; eerste 8 oneven priemen:", len(pop8), "paren")

def stats(pop, naam, N=100000):
    c4 = cb = cfig = cboth = 0; cfig_hi = 0
    for _ in range(N):
        s = random.sample(pop, 5)
        npr = len({x for p,q,_,_ in s for x in (p,q)})
        bset = sorted(r[3] for r in s)
        a4 = npr == 4; ab = bset == [1,2,3,4,5]
        fg = figur(sommen(s))
        c4 += a4; cb += ab; cboth += a4 and ab; cfig += fg >= 5; cfig_hi += fg >= 4
    P(f"{naam}: P(4 priemen)={c4/N:.4f}  P(b=1..5 distinct)={cb/N:.5f}  P(beide)={cboth/N:.5f}  "
      f"P(5/5 figuratief)={cfig/N:.4f}  P(>=4/5)={cfig_hi/N:.4f}")
    return c4/N, cb/N, cboth/N, cfig/N
for pop, naam in ((pop230,"H1 pq<=230"),(pop8,"H1 eerste 8 priemen")):
    stats(pop, naam)

# Exact: alle 5-subsets uit pop8 (C(28,5)=98280) -- exacte kansen
tot=0; e4=0; eb=0; eboth=0; efig=0; e4b_fig=0
for s in itertools.combinations(pop8,5):
    tot+=1
    npr = len({x for p,q,_,_ in s for x in (p,q)}); a4 = npr==4
    ab = sorted(r[3] for r in s)==[1,2,3,4,5]
    fg = figur(sommen(s))
    e4+=a4; eb+=ab; eboth+=a4 and ab; efig += fg>=5; e4b_fig += (a4 and ab and fg>=5)
    if fg>=5: P("   5/5 figuratief:", [p*q for p,q,_,_ in s], sommen(s), "priemen:", npr, "b:", sorted(r[3] for r in s))
P("Opmerking: de vijf sommen zijn achteraf gekozen (post hoc); de kans hieronder is daarom een bovengrens van de verbazing.")
P(f"Exact over alle {tot} 5-subsets uit 8 priemen: 4 priemen {e4} ({e4/tot:.4f}), b distinct 1..5 {eb} ({eb/tot:.5f}), "
  f"beide {eboth}, 5/5 figuratief {efig} ({efig/tot:.4f}), alle drie {e4b_fig}")

# Welke 4-priemsets geven 6 paren waarvan 5 met b distinct 1..5?
P("\n4-priemsets (priemen<100) waarvan een 5-subset van de 6 paren b=1..5 distinct heeft:")
hits=[]
for S4 in itertools.combinations(pr[:24],4):
    pairs=[(p,q,(p+q)//2,(q-p)//2) for p,q in itertools.combinations(S4,2)]
    for drop in range(6):
        sub=[pairs[i] for i in range(6) if i!=drop]
        if sorted(r[3] for r in sub)==[1,2,3,4,5]:
            hits.append((S4, pairs[drop][0]*pairs[drop][1]))
for h in hits: P("  ", h[0], "weggelaten pq =", h[1])
P("Aantal:", len(hits))
# zonder de b-eis: hoeveel 4-priemsets hebben 6 paren met hoogstens 1 dubbele b
P("Analoog, 4-priemsets met alle 6 b-waarden <= 6:",
  [S4 for S4 in itertools.combinations(pr[:24],4) if all((q-p)//2<=6 for p,q in itertools.combinations(S4,2))])

# Alternatieve verklaringen voor het weglaten van 35
P("\nWaarom 35 weg? b dubbel (1, met 15); f=6 zou ook uniek zijn; alle f van 1..6 paren:",
  sorted((p+q)//2 for p,q in itertools.combinations([3,5,7,13],2)))
P("Voorspelling rij 6 onder 'vier priemen minus dubbel b': 1225 -> 6 (35). Onze eigen rijen 6-7 (13225=5*23, 43681=11*19) vallen buiten {3,5,7,13}.")
# Hoeveel rijen (pq<=230) hebben f en b die beide 'nieuw' zijn t.o.v. de 5 maker-f en -b?
P("Kandidaten pq<=230 met f niet in", fs, "en b niet in", bs, ":",
  [(p*q,(p+q)//2) for p,q,f,b in pop230 if f not in fs and b not in bs][:12])
P(f"\nlooptijd {time.time()-t0:.1f} s")
open('../results/r16_01.txt','w').write('\n'.join(out)+'\n')
