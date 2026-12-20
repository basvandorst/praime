"""Ronde 20, idee 10: overgangsmatrix van de kleinste priem p tussen opeenvolgende oneven semipriemen ≤ 3·10⁵; wederzijdse informatie; tweelingen (m, m+2)."""
import math, time, sys
t0 = time.time(); sys.path.insert(0, 'code')
from r19_common import semipriemen
out = []
def P(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
LIM = 300000
S = semipriemen(LIM)
KL = [3, 5, 7, 11, 13, 17]   # 17 = '≥ 17'
def kl(p): return p if p < 17 else 17
lab = {3: '3', 5: '5', 7: '7', 11: '11', 13: '13', 17: '≥17'}
def matrix(paren):
    M = {a: {b: 0 for b in KL} for a in KL}
    for a, b in paren: M[a][b] += 1
    return M
def toon(M, titel, verwacht=None):
    P(titel)
    tot = sum(M[a][b] for a in KL for b in KL)
    ra = {a: sum(M[a].values()) for a in KL}; cb = {b: sum(M[a][b] for a in KL) for b in KL}
    P("   p \\ p'  " + "".join(f"{lab[b]:>9}" for b in KL) + "   | rij-marginaal")
    for a in KL:
        P(f"   {lab[a]:>5}   " + "".join(f"{M[a][b]:9d}" for b in KL) + f"   | {ra[a]/tot:.4f}")
    P("   kolom    " + "".join(f"{cb[b]/tot:9.4f}" for b in KL))
    P("   verhouding gemeten/(rij·kolom/totaal):")
    for a in KL:
        P(f"   {lab[a]:>5}   " + "".join(f"{M[a][b]/(ra[a]*cb[b]/tot):9.3f}" if ra[a]*cb[b] else '        -' for b in KL))
    mi = sum(M[a][b]/tot * math.log2(M[a][b]*tot/(ra[a]*cb[b])) for a in KL for b in KL if M[a][b])
    Ha = -sum(ra[a]/tot*math.log2(ra[a]/tot) for a in KL if ra[a])
    chi = sum((M[a][b]-ra[a]*cb[b]/tot)**2/(ra[a]*cb[b]/tot) for a in KL for b in KL if ra[a]*cb[b])
    P(f"   wederzijdse informatie I(p; p') = {mi:.5f} bit (entropie H(p) = {Ha:.3f} bit, dus {100*mi/Ha:.2f} %); χ² = {chi:.0f} op {(len(KL)-1)**2} vrijheidsgraden; n = {tot}")
    return mi
# 1. opeenvolgende semipriemen
paren = [(kl(S[i][1]), kl(S[i+1][1])) for i in range(len(S)-1)]
M1 = matrix(paren)
mi1 = toon(M1, f"\n1. Overgangsmatrix P(p' | p) voor opeenvolgende oneven semipriemen m_k, m_(k+1) ≤ {LIM} (kleinste priem, klassen 3, 5, 7, 11, 13, ≥17)")
# geschudde controle
import random
rnd = random.Random(1); ps = [kl(p) for m, p, q in S]; sh = ps[:]; rnd.shuffle(sh)
Msh = matrix(list(zip(sh[:-1], sh[1:])))
tot = len(sh)-1; ra = {a: sum(Msh[a].values()) for a in KL}; cb = {b: sum(Msh[a][b] for a in KL) for b in KL}
mish = sum(Msh[a][b]/tot*math.log2(Msh[a][b]*tot/(ra[a]*cb[b])) for a in KL for b in KL if Msh[a][b])
P(f"   geschudde controle: I = {mish:.5f} bit (ruisniveau)")
# verklaring: minimale afstand tussen twee semipriemen met dezelfde p is 2p (p·q, p·q' met q' ≥ q+2), en gemiddeld gat 5,7 → diagonaal onderbezet
P("   Verklaring: twee opeenvolgende m met dezelfde kleinste priem p liggen minstens 2p uit elkaar (p·q en p·q′), terwijl het gemiddelde gat 5,68 is; de diagonaal is daardoor")
P("   voor p = 3 op 38 % van de onafhankelijke verwachting (P(3→3) = 0,069), voor p = 5 op 21 %, p = 7 op 9 %, p = 11, 13 op 2 %; de overmaat (×1,1–1,2) zit in alle paren")
P("   van twee verschillende kleine priemen (3↔5, 3↔7, 5↔7, …), en (≥17 → ≥17) is 5 % onderbezet. Dat is het anti-geheugen van ronde 18.9, nu per priem.")
diag = {a: M1[a][a]/sum(M1[a].values()) for a in KL}
P("   diagonaal P(p' = p | p): " + ", ".join(f"{lab[a]}: {diag[a]:.4f}" for a in KL))
# 2. gaten per paartype
gaps = {}
for i in range(len(S)-1):
    k = (kl(S[i][1]), kl(S[i+1][1])); g = S[i+1][0]-S[i][0]
    gaps.setdefault(k, []).append(g)
P("\n2. Gemiddeld gat per overgangstype (p → p'):")
P("   p \\ p'  " + "".join(f"{lab[b]:>9}" for b in KL))
for a in KL:
    P(f"   {lab[a]:>5}   " + "".join(f"{sum(gaps[(a,b)])/len(gaps[(a,b)]):9.2f}" if (a,b) in gaps else '        -' for b in KL))
# 3. tweelingen (m, m+2)
semi = {m: p for m, p, q in S}
tw = [(kl(p), kl(semi[m+2])) for m, p in semi.items() if m+2 in semi]
Mt = matrix(tw)
P(f"\n3. Tweelingen (m, m+2) beide oneven semipriem: {len(tw)}; matrix (p van m, p van m+2):")
mit = toon(Mt, "   (zelfde opmaak)")
P("   Verboden: de diagonaal (p | m en p | m+2 kan niet voor oneven p); (3,3), (5,5), … zijn exact 0. Bovendien is van m, m+2 er precies één een 3-voud als m ≡ 1 (mod 3),")
P("   dus in een tweeling heeft minstens één van beide p = 3 óf m ≡ 2 (mod 3): tel beide gevallen:")
n3 = sum(1 for a, b in tw if a == 3 or b == 3); n_geen3 = len(tw) - n3
P(f"   tweelingen met p = 3 aan één kant: {n3} ({n3/len(tw):.3f}); zonder 3: {n_geen3} (alle met m ≡ 2 mod 3: {sum(1 for m,p in semi.items() if m+2 in semi and p!=3 and semi[m+2]!=3 and m%3==2)})")
# verwachting (3, ·) als onafhankelijk met marginaal P(p=3)
f3 = sum(1 for m, p, q in S if p == 3)/len(S)
P(f"   aandeel p = 3 onder alle semipriemen: {f3:.3f}; bij onafhankelijkheid zou een tweeling met kans 1 − (1−{f3:.3f})² = {1-(1-f3)**2:.3f} een 3 bevatten, gemeten {n3/len(tw):.3f}")
# 4. puzzelrijen
P("\n4. Puzzelrijen in de reeks: voorganger en opvolger met hun kleinste priem")
idx = {m: i for i, (m, p, q) in enumerate(S)}
for m in (15, 21, 39, 65, 91, 115, 209):
    i = idx[m]
    prev = S[i-1] if i > 0 else None; nxt = S[i+1]
    P(f"   {m} = {S[i][1]}·{S[i][2]}: voorganger {prev[0] if prev else '-'} (p={prev[1] if prev else '-'}), opvolger {nxt[0]} (p={nxt[1]}); gaten {m-prev[0] if prev else '-'} / {nxt[0]-m}")
P(f"\nrekentijd {time.time()-t0:.1f} s")
open('results/r20_10.txt', 'w').write('\n'.join(out) + '\n')
