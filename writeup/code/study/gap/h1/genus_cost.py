# Loop 231. Cost of the complete coset-window sum A_j = sum_u chi(D(r u^(2^j))) by a real point-count routine
# (PARI hyperellcharpoly, Kedlaya-type) as a function of the genus (depth j), n = 3, fixed p. Shows the growth
# of the per-query cost with depth; compared with the window size (p-1)/2^j.
import sys, time
import cypari2
pari = cypari2.Pari(); pari.allocatemem(600*10**6)
p = int(sys.argv[1]) if len(sys.argv) > 1 else 10009       # 10009 = 2^3 * 1251 + 1 ; try also 12289 = 3*2^12+1
jmax = int(sys.argv[2]) if len(sys.argv) > 2 else 4
gc = [0, 2, 3]  # g = x^3 + 2x + 3
g = pari('x')**3 + 2*pari('x') + 3
D = pari.poldisc(g + pari('s'), 'x')
print("p", p, "p-1 =", pari.factor(p-1))
for j in range(0, jmax+1):
    m = 2**j
    if (p-1) % m: break
    Du = pari.subst(D, 's', 3*pari('u')**m)        # r = 3
    core = pari(f"Mod(1,{p})")*Du
    sqf = int(pari.poldegree(pari.gcd(core, pari.deriv(core, 'u')))) == 0
    dg = int(pari.poldegree(core)); genus = (dg - 1)//2 if dg % 2 else (dg - 2)//2
    t0 = time.time()
    try:
        cp = pari.hyperellcharpoly(core)
        t = time.time() - t0
        tr = -int(cp[2*genus - 1]) if genus >= 1 else 0
        print(f"j={j} window=(p-1)/{m}={(p-1)//m} deg={dg} genus={genus} squarefree={sqf} charpoly {t:.2f}s  trace={tr}")
    except Exception as ex:
        print(f"j={j} genus={genus} FAILED {str(ex)[:60]}")
