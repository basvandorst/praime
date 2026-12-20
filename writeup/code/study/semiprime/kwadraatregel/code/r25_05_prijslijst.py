"""Ronde 25, idee 5: prijslijst van hints bij 1024 en 2048 bits. Bronnen: hint-economie 17.2 (W_b(k) = b^2/(f 2^k), W_d(k) = d/2^k, p-bits brute 2^(log2 p - k),
Coppersmith vanaf ~50-57 % van p's bits), P(d < D) ~ 4 sqrt(2 D sqrt N)/R (24.5), informatie ⊥ grootte 17.4 (residuen: 0 bit over d of b).
Sleutelmodel: p, q oneven met de twee topbits gezet (FIPS/OpenSSL/Go), k = nlen/2 bits per priem, R = 2^(k-2); mediaan |p-q| = R(1 - 1/sqrt2) -> b = 2^(k-4,8),
f = (p+q)/2 ~ 2^(k-0,2), d = b^2/(2f) ~ 2^(k-10,3) (gevalideerd met 1e5 trekkingen in 24.5). Budget W = resterende hyperboolstappen (1 stap ~ 1 ns in C, 16.6/23.6)."""
import math, time
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
L2 = math.log2
pr("# Ronde 25 idee 5: hoeveel hintbits zijn nodig om f = (p+q)/2 binnen een budget W hyperboolstappen te vinden, per hintsoort, voor RSA-1024 en RSA-2048.")
pr("# waarde-hints: de k hoogste bits van d, b, theta of p (brute); gebeurtenis-hint: 'd < W' (de sleutel ligt in de haarlijn); Coppersmith: topbits van p, daarna polynomiaal (geen W nodig).")
pr("# mediaan-sleutel: b = 2^(k-4,8), f = 2^(k-0,2), d = 2^(k-10,3), theta_max = 0,5 ln(4/3) = 0,144 (q/p < 4/3 door de twee topbits).")
for nlen in (1024, 2048):
    k = nlen//2
    l2b = k - 4.8; l2f = k - 0.2; l2d = k - 10.3; thmax = 0.5*math.log(4/3)
    l2R = k - 2; l2sqN = k - 0.2
    pr(f"\n=== RSA-{nlen}: k = {k} bits per priem; mediaan log2 b = {l2b:.1f}, log2 d = {l2d:.1f}, log2 f = {l2f:.1f}")
    pr(f"{'budget W (stappen)':<20}{'d-bits':>8}{'b-bits':>8}{'theta-bits':>11}{'p-bits brute*':>14}{'Coppersmith':>12}{'gebeurtenis d<W':>17}{'residu-bits':>12}")
    for lw in (9, 11, 13, 15):
        W = 10**lw; l2W = L2(W)
        dbits = l2d - l2W                      # W_d = d / 2^k
        bbits = (2*l2b - l2f) - l2W            # W_b = b^2/(f 2^k)
        thbits = (l2b + L2(thmax)) - l2W       # Delta theta = thmax/2^k -> Delta b = f Delta theta -> stappen b Delta b / f = b thmax / 2^k
        pbits = k - L2(W/100)                  # proefdeling: 1 kandidaat ~ 100 hyperboolstappen (bignum-deling)
        copp = math.ceil(0.57*k)               # dim 8 (17.2); 0,5 k in de limiet
        l2P = min(0.0, 2 + 0.5*(1 + l2W + l2sqN) - l2R); ev = -l2P
        pr(f"{'10^'+str(lw):<20}{dbits:>8.0f}{bbits:>8.0f}{thbits:>11.0f}{pbits:>14.0f}{copp:>12}{ev:>17.0f}{0:>12}")
    pr(f"  * brute p-bits: per bit halveert de proefdeling, maar een kandidaat kost ~100 hyperboolstappen (bignum-deling), dus W/100 kandidaten; Coppersmith (limiet h->oo): {math.ceil(0.5*k)} bits.")
    pr(f"  gebeurtenis-hint tegen d-waarde-hint: {-min(0.0, 2 + 0.5*(1 + L2(1e9) + l2sqN) - l2R):.0f} tegen {l2d - L2(1e9):.0f} bits bij W = 10^9 -> verhouding {(-min(0.0, 2 + 0.5*(1 + L2(1e9) + l2sqN) - l2R))/(l2d - L2(1e9)):.2f}; formule: bits(d<W) = 0,5 bits_d(W) + 0,5 (10,3 - 8,2) ~ 0,5 bits_d + 1.")
pr("\nRangorde per bit (goedkoopst eerst):")
pr("  1. gebeurtenis 'd < W' (de sleutel ligt bovenaan de hyperbool): half zo veel bits als d-waardebits, omdat d ~ b^2 kwadratisch in b is bij de top: een b-interval van relatieve grootte 2^-j kost j bits maar laat 4^-j werk over. Dit is de makerrij-eigenschap (d = 0 bij 4 van 5 rijen, 17.10) en de Fermat-aanval van 2022 (17.5).")
pr("  2. Coppersmith-p-bits: 0,5-0,57 k bits, onafhankelijk van W (polynomiaal), de enige hint met een klif (17.2).")
pr("  3. d-, b- en theta-waardebits: binnen 2 bits gelijk (W_b = b^2/(f 2^k) ~ 2d/2^k; theta ~ b/f), elke bit halveert het werk lineair.")
pr("  4. brute p-bits: duurst, want elke bit halveert een proefdeling die zelf ~100x duurder is dan een hyperboolstap; alleen via Coppersmith worden p-bits waardevol.")
pr("  0. residu-/grootte-informatie (n mod l, laatste cijfers, delersommen): 0 bit over d of b (stelling 17.4: I(f mod l; m mod l) = 1 + log2(l/(l-1)) bit over f mod l, 0 over de grootte) -> maakt stappen goedkoper, niet minder.")
pr("Waarom: de hyperbool f^2 - b^2 = m is in b vlak bij de top (df/db = b/f -> 0): informatie over 'hoe dicht bij de top' koopt kwadratisch, informatie over 'waar precies' lineair, en informatie over m's restklassen koopt niets; alles hier is herschikking van 17.2/17.4/24.5, geen nieuwe meting.")
pr(f"\ntijd {time.time()-t0:.2f} s")
open('results/r25_05.txt', 'w').write('\n'.join(out) + '\n')
