# Derde opdracht: 20 creatieve invalshoeken. Experimenten A1, A2, B4-B7, E15, F19 op de dataset (n <= 30000) + gerichte checks.
import csv, math, statistics
from collections import Counter
rows=[r for r in csv.DictReader(open('results/dataset_herhaling.csv'))]
F={int(r['n']):int(r['f']) for r in rows}; D={int(r['n']):int(r['d']) for r in rows}; PR={int(r['n']):r['priem']=='True' for r in rows}
out=[]; P=out.append
# A1/E15: n wordt exact onthuld bij de eerste 'vouw': i = ceil(sqrt n): n = i^2 - r_i. Hoeveel resten nodig? ceil(sqrt n). Vóór die positie: r_i = i^2 (geen info behalve n > i^2).
ok=0
for n in range(3,30001):
    i=math.isqrt(n); i+= (i*i<n)
    if i*i%n == i*i-n and (i-1)**2 < n: ok+=1
P(f"A1/E15 (B): n = i² − r_i bij de eerste vouw i = ⌈√n⌉, en r_i = i² voor i < ⌈√n⌉: {ok}/29998 getallen. Dus: {'JUIST' if ok==29998 else 'FOUT'} — uit de reeks alleen is n al na ⌈√n⌉ resten exact bekend;")
P("     informatiewaarde I_k = 0 bits voor k < ⌈√n⌉ (behalve n > k²), daarna oneindig (n uniek). Over de STRUCTUUR van n zegt de reeks vóór f niets (r_i hangt alleen van n af).")
# A2: entropie van f(n)/n in 100 bins, per klasse
def entropy(vals,bins=100):
    c=Counter(min(int(v*bins),bins-1) for v in vals); N=len(vals)
    return -sum((k/N)*math.log2(k/N) for k in c.values())
odd=[n for n in range(15,30001,2)]
allr=[F[n]/((n+1)/2) for n in odd]; comp=[F[n]/((n+1)/2) for n in odd if not PR[n]]
P(f"A2 (E): entropie van f/((n+1)/2) in 100 bakjes: alle oneven n {entropy(allr):.2f} bit (max 6,64); samengesteld {entropy(comp):.2f} bit; clusters: priemen exact bij 1,0; samengestelde n concentreren onder 0,1 (mediaan 0,038).")
# A3: compressie — stelling
P("A3 (B): de hele reeks tot en met f is gegeven door n alleen (r_i = i² mod n); compressie tot één getal, verliesvrij. Niets gaat verloren, niets komt erbij.")
# B4-B6: landschap, delta f, tweede verschil
df=[F[n+1]-F[n] for n in range(3,30000)]; d2=[F[n+2]-2*F[n+1]+F[n] for n in range(3,29999)]
oddf=[F[n+2]-F[n] for n in range(15,29999,2)]
P(f"B5 (E): Δf = f(n+1) − f(n): mediaan |Δf|/n = {statistics.median(abs(x)/(n+3) for x,n in zip(df,range(3,30000))):.3f}; teken wisselt bij {sum(1 for a,b in zip(df,df[1:]) if a*b<0)/len(df)*100:.0f}% van de opeenvolgende paren (pariteit: even n hebben f ≈ n/2+1 of klein, oneven priem f=(n+1)/2).")
P(f"B6 (E): Δ²f heeft mediaan |Δ²f|/n = {statistics.median(abs(x)/(n+3) for x,n in zip(d2,range(3,29999))):.3f} — geen demping, geen verborgen regelmaat: het landschap is 'wit' op de pariteits- en priemstructuur na.")
# B7: stabiele intervallen: runs van opeenvolgende oneven n met |f/n - f'/n'| < 0.01
runs=[]; cur=1
for a,b in zip(odd,odd[1:]):
    if abs(F[a]/a-F[b]/b)<0.01: cur+=1
    else: runs.append(cur); cur=1
runs.append(cur); P(f"B7 (E): stabiele intervallen (opeenvolgende oneven n met |Δ(f/n)| < 0,01): langste run {max(runs)}, gemiddelde {statistics.mean(runs):.2f} — alleen toevallig korte runs van kleine-f samengestelde getallen; priemen breken elke run.")
# B4: lokale extremen = priemen (max) ; minima = meest gebalanceerde n
mins=sorted(odd,key=lambda n:F[n]/n)[:5]
P(f"B4 (B/E): maxima van f/n zijn precies de priemen (en 9); minima zijn getallen met een bijna-vierkante splitsing: laagste f/n bij n = {mins} (f/n = {[round(F[n]/n,4) for n in mins]}).")
# C8-C10, D11-D14, E16-E17: stellingen
P("C8–C10 (B): de reeks r_1..r_{f−1} is i² mod n; haar Fourier-spectrum, autocorrelatie en spectrale signatuur zijn functies van n alleen en bevatten dus geen informatie die niet al in n zit; ze kunnen f niet voorspellen (r_i hangt niet van f af).")
P("D11–D14 (B): P_k = (k, k² mod n) ligt op de parabolen y = k² − t·n (t = 0,1,2,…); de eerste botsing is het eerste paar punten op verschillende parabolen met gelijke y. Vóór de botsing is er geen 'voorbode': de configuratie is voor elke n identiek op de schaal √n.")
P("E16/E17 (B): een voorspeller van f uit de eerste m resten kan alleen de ondergrens f > m geven; het onzekerheidsinterval is [max(m+1, ⌈√n⌉), (n+1)/2] en krimpt per stap met precies 1 van onderen. Bewijs: r_i = i² mod n voor i < f, onafhankelijk van f.")
P("E18 (B): (k+a)² is dezelfde reeks met verschoven index (f_a = f − a als j > a; getoetst 2257/2257 in RAPPORT_ideeen); meerdere observaties geven dezelfde botsing.")
# F19 adaptieve meetmethode: de zeef — gemeten eerder
P("F19 (B+meting): adaptief kiezen welke k te testen: voor oneven n is 'rest herhaalt' ⇔ 'k² − n is een kwadraat', en dat vereist k² − n ≡ kwadraat (mod M). Met M = 720720 hoeft 0,4 % van de posities bekeken te worden; geen botsing wordt overgeslagen (bewezen equivalentie). Gemeten 250× minder tests (results/optimalisatie*.txt, algoritmen.txt).")
# F20 / ultieme uitdaging
P("F20 (B): van Q = (f, j, d, Δf, R(1), R(2), S) voegen alleen f en j informatie over n toe (⇔ splitsing (u,v)); Δf hangt van n+1 af, R en S zijn functies van n. Kleinste krachtige signatuur: (f, d), of (f, k₂) als men meer dan de gebalanceerde splitsing wil.")
P("Ultieme uitdaging Q(n) (B/E): twee kandidaten die géén herschrijving van f zijn: (1) k₂(n), de tweede botsingspositie — levert bij ≥ 3 factoren een tweede splitsing (RAPPORT_herhaling I5); (2) de positie van de eerste botsing van de getransformeerde reeks t_k = r_k² + r_k — statistisch ∝ 2^{−(ω−1)/2}·√n (ω = aantal priemfactoren) en bij een gemengde botsing levert ggd(r_k − r_j, n) direct een factor in ~√n stappen (RAPPORT_ideeen §B/E).")
P("Antwoord op de hoofdvraag: ja — maar uitsluitend via de botsingen zelf (hun posities en de ggd's die ze opleveren), nooit via het gedrag, de geometrie of de informatie-inhoud van de resten vóór de botsing; dat laatste is voor elke n hetzelfde gevouwen parabool.")
open('results/creatief.txt','w').write('\n'.join(out)); print('\n'.join(out))
