"""Ronde 24, idee 5: hoe vaak valt een echte RSA-sleutel in de haarlijn? p, q willekeurig met nlen/2 bits en de twee hoogste bits gezet
(standaard keygen: p, q in [3*2^(k-2), 2^k)), d = f - ceil(sqrt N) ~ b^2/(2 sqrt N), b = |p - q|/2.
Analytisch: P(|p - q| < t) = 2t/R - t^2/R^2 met R = 2^(k-2) de breedte van het trekgebied, dus P(d < D) ~ 4 sqrt(2 D sqrt N)/R ~ 17 sqrt(D)/N^(1/4).
Monte Carlo (1e5 trekkingen, oneven getallen; priemheid verandert de d-verdeling niet, gecontroleerd met 300 echte priemparen) voor de meetbare staart;
vergelijking met de 26 RSA-getallen (results/r17_09.txt) en de 172 certificaten van 2022 (d = 0). Alles in log2-rekenkunde (2^1024 past niet in een float)."""
import sys, math, time, random
sys.path.insert(0, 'code')
from r14_common import miller_rabin
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
rng = random.Random(24)
def log2d(p, q):
    N = p*q; f = (p + q)//2; s = math.isqrt(N); c = s if s*s == N else s + 1; d = f - c
    return math.log2(d) if d > 0 else float('-inf')
def l2P(l2D, l2sqN, l2R):   # log2 van 4 sqrt(2 D sqrt N)/R
    return min(0.0, 2 + 0.5*(1 + l2D + l2sqN) - l2R)
pr("# Ronde 24 idee 5: kans dat een willekeurige RSA-sleutel in de haarlijn valt (d = f - ceil(sqrt N) klein).")
pr("# Trekgebied: p, q oneven in [3*2^(k-2), 2^k) (twee hoogste bits gezet, zoals FIPS 186 / OpenSSL / Go), k = nlen/2.")
pr("# Formule: b = |p-q|/2, d ~ b^2/(2 sqrt N); P(|p-q| < t) = 2t/R - t^2/R^2 met R = 2^(k-2); dus P(d < D) ~ 4 sqrt(2 D sqrt N)/R.")
for k in (512, 1024):
    lo = 3 << (k - 2); hi = 1 << k; R = hi - lo; l2R = math.log2(R); l2sqN = math.log2(lo + hi) - 1   # sqrt N ~ (lo+hi)/2
    n = 100000; ld = []
    for _ in range(n):
        p = rng.randrange(lo, hi) | 1; q = rng.randrange(lo, hi) | 1
        ld.append(log2d(p, q))
    ld.sort()
    pr(f"\n== nlen = {2*k} (k = {k} bits per priem), {n} trekkingen van oneven paren:")
    qs = [ld[int(n*f)] for f in (0.001, 0.01, 0.1, 0.5, 0.9, 0.99)]
    pr("  kwantielen van log2 d: 0,1 % {:.1f}, 1 % {:.1f}, 10 % {:.1f}, 50 % {:.1f}, 90 % {:.1f}, 99 % {:.1f}".format(*qs))
    l2med_b = l2R + math.log2(1 - 1/math.sqrt(2)) - 1
    pr(f"  theorie mediaan: |p-q| mediaan = R(1 - 1/sqrt2) -> b = 2^{l2med_b:.1f}, d = b^2/(2 sqrt N) = 2^{2*l2med_b - 1 - l2sqN:.1f} (gemeten mediaan 2^{qs[3]:.1f}); d ~ 2^(k - 10,3) typisch")
    pr("  staart: P(d < D) gemeten tegen formule 4 sqrt(2 D sqrt N)/R:")
    for sh in (60, 40, 30, 20, 15):
        gem = sum(1 for v in ld if v < k - sh)/n; form = 2**l2P(k - sh, l2sqN, l2R)
        pr(f"    D = 2^{k-sh}: gemeten {gem:.4f}, formule {form:.4f}" + ("" if gem else " (0 van 1e5)"))
    pr("  extrapolatie (formule), kans dat d < D:")
    for l2D, naam in ((0.0, "d < 1 (eerste stap raak, Fermat-aanval)"), (math.log2(1e9), "d < 1e9 (hyperbool in seconden)"), (math.log2(1e12), "d < 1e12 (hyperbool in een half uur)"),
                      (k/2, "d < 2^(k/2) = N^(1/4) (haarlijn K = 1)"), (k - 203, "FIPS-grens d ~ 2^(k-203) (|p-q| = 2^(k-100))")):
        lp = l2P(l2D, l2sqN, l2R)
        pr(f"    {naam:<52}: P = 2^{lp:7.1f} = 10^{lp*math.log10(2):7.1f}")
    pr(f"  FIPS-controle: P(|p-q| <= 2^(k-100)) = 2*2^(k-100)/R = 2^{1 + (k-100) - l2R:.0f} (Go-broncommentaar: 2^-97).")
    if k == 512:
        t1 = time.time(); lp_ = []
        while len(lp_) < 300 and time.time() - t1 < 20:
            p = rng.randrange(lo, hi) | 1
            while not miller_rabin(p, 8): p += 2
            q = rng.randrange(lo, hi) | 1
            while not miller_rabin(q, 8): q += 2
            lp_.append(log2d(p, q))
        lp_.sort(); m = len(lp_)
        pr(f"  controle met {m} echte priemparen ({time.time()-t1:.1f} s): kwartielen log2 d {lp_[m//4]:.1f} / {lp_[m//2]:.1f} / {lp_[3*m//4]:.1f} tegen oneven getallen {ld[n//4]:.1f} / {ld[n//2]:.1f} / {ld[3*n//4]:.1f}")
pr("\nIn puzzelcoördinaten (m = sqrt N = pq, p en q ~ sqrt m, R ~ sqrt(m)/3): P(d < D) ~ 4 sqrt(2 D m^(1/2)) * 3/m^(1/2) = 12 sqrt2 sqrt(D) m^(-1/4) ~ 17 sqrt(D)/m^(1/4).")
pr("Haarlijn d <= K m^(1/4) (23.6): P ~ 17 sqrt(K) m^(-1/8) — dezelfde m^(-1/8) als de band r* - 1 van ronde 16.6/23.6, nu als kans voor gebalanceerde sleutels:")
for dig in (30, 50, 100, 155, 232, 309, 617):
    l2m = dig*math.log2(10)
    pr(f"  m met {dig} cijfers (N {2*dig} cijfers): P(haarlijn K=6) = 10^{math.log10(17*math.sqrt(6)) - dig/8:6.1f}, P(d < 1e9) = 10^{min(0, math.log10(17*math.sqrt(1e9)) - dig/4):6.1f}, P(d = 0) = 10^{math.log10(17) - dig/4:6.1f}")
pr("\nDe 26 RSA-getallen: percentiel van hun d in de verdeling van willekeurige sleutels van dezelfde grootte, P(d_random < d_RSA) = 4 sqrt(2 d sqrt N)/R met R = 2^(bits/2 - 2), sqrt N = 2^(bits/2 - 0,2):")
rows = [l.split() for l in open('results/r17_09.txt') if l.startswith('RSA-')]
pr(f"  {'naam':<8}{'bits':>5}{'log10 d':>8}{'r-1':>8}{'P(d_rand < d)':>15}  opmerking")
for r in rows:
    naam, bits, rm1, ld_ = r[0], int(r[2]), float(r[4]), float(r[6])
    k = bits/2; lp = l2P(ld_*math.log2(10), k - 0.2, k - 2); P = 2**lp
    opm = "dichter dan 97 % van willekeurige sleutels" if P < 0.03 else ("typisch" if 0.1 < P < 0.9 else "")
    pr(f"  {naam:<8}{bits:>5}{ld_:>8.1f}{rm1:>8.3f}{P:>15.3f}  {opm}")
pr("  Lezing: willekeurige sleutels hebben mediaan r - 1 = |p-q|/p ~ 0,2; RSA-896 (0,017) en RSA-100/110/155/160 (0,04-0,06) zijn ongewoon dicht maar nog altijd 10^40+ hyperboolstappen van de haarlijn.")
pr("  De 172 certificaten van 2022 (17.5) hadden d = 0: kans 10^-150 per willekeurige 2048-bit-sleutel, dus geen toeval maar een generatorfout (opeenvolgende priemen). Bekende theorie (Boeck 2022, FIPS 186); nieuw is alleen de formule P(d < D) ~ 17 sqrt(D)/m^(1/4) en het m^(-1/8)-verband met de haarlijn.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r24_05.txt', 'w').write('\n'.join(out) + '\n')
