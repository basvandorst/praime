"""32-34 Lampen: hoeveel nulpunten moet je 'aandoen' om n goed als priem te lezen?
De gladde expliciete formule ψ_K(x) = x − ln2π − ½ln(1−x⁻²) − Σ_{k≤K} 2√x[½cos(γ ln x)+γ sin(γ ln x)]/(¼+γ²)
reconstrueert met K nulpunten de sprong Λ(n) van ψ rond n. K_min(n) = kleinste K waarmee de beslissing
priem/samengesteld klopt. De omhullende blijkt LINEAIR: K_min ≈ N(π·n) (Landau 1911/1967, resolutiewet
κ=1: een stap van breedte 1 op ln-schaal vraagt hoogte T ≈ π·n). De 2,8√x-wet uit de repo hoort niet bij
losse decodering maar bij de bootstrappende bewijsketen (kleine priemen scherpen latere beslissingen) —
hier als onderste referentiekromme getekend. Nulpunten tot t ≈ 500 via r31_zeta."""
import sys, math, time
sys.path.insert(0, 'code'); import r32_common as C
import r31_zeta as RZ
from r31_paneel import Paneel
t0 = time.time()
G = RZ.nulpunten(tmax=500.0, stap=0.05); KMAX = len(G); spf = C.spf
L2P = math.log(2 * math.pi)
def primepow(n):
    m = n; p = spf[m]
    while m % p == 0: m //= p
    return m == 1 and n > 1
def psi(x, K):
    lx = math.log(x); s = 0.0
    for k in range(K):
        g = G[k]; s += 2 * math.sqrt(x) * (0.5 * math.cos(g * lx) + g * math.sin(g * lx)) / (0.25 + g * g)
    return x - L2P - 0.5 * math.log(1 - x ** -2) - s
def jump(n, K): return psi(n + 0.5, K) - psi(n - 0.5, K) - 1.0
def Kmin(n):
    want = (spf[n] == n)                                            # n priem?
    tau = 0.5 * math.log(n)
    for K in range(2, KMAX):
        if ((jump(n, K) > tau) == want) and all(((jump(n, KK) > tau) == want) for KK in range(K, KMAX, 10)):
            return K
    return KMAX                                                    # niet opgelost binnen t≈500

NMAX = 159; ns = list(range(3, NMAX + 1, 2))
km = {n: Kmin(n) for n in ns}
onopgelost = [n for n in ns if km[n] >= KMAX]
ppows = [n for n in ns if primepow(n) and spf[n] != n]             # oneven priemmachten (priem/priemmacht-dubbelzinnig)
# ---- controlemeting: omhullende vs N(π n) en N(2.8√n) ----
print(f'{KMAX} nulpunten tot t≈500. Onopgelost binnen bereik: {onopgelost} (te klein / priemmacht-ambiguïteit)')
for lo, hi in [(3, 40), (40, 80), (80, 120), (120, 160)]:
    sub = [km[n] for n in ns if lo <= n < hi and km[n] < KMAX]; xm = (lo + hi) / 2
    print(f'  n~{xm:3.0f}: omhullende maxK = {max(sub):3d}   N(π·n) = {RZ.N_glad(math.pi*xm)-1:.0f}   N(2,8√n) = {RZ.N_glad(2.8*math.sqrt(xm))-1:.0f}')
print('→ omhullende volgt N(π·n) (lineair), niet 2,8√x; dat laatste is de bewijsketen.')

# ---- beeld ----
BLU = (31, 119, 180); RED = (200, 40, 40); ORA = (230, 150, 30); GR = (150, 150, 150)
def paneel(img, box, n0, n1, k0, k1, nstap, kstap, r=3):
    A = Paneel(img, *box, n0, n1, k0, k1)
    A.yas(kstap); A.xas(nstap, label=True)
    xs = [n0 + (n1 - n0) * i / 400 for i in range(401)]
    A.kromme(xs, [min(k1, RZ.N_glad(math.pi * x) - 1) for x in xs], GR, 1)       # lineaire wet N(π n)
    A.kromme(xs, [RZ.N_glad(2.8 * math.sqrt(x)) - 1 for x in xs], ORA, 2)        # repo-bewijsketen 2,8√x
    for n in ns:
        if not (n0 <= n <= n1): continue
        y = min(km[n], k1)
        if n in onopgelost: A.stip(n, k1, r + 1, RED)              # tegen het plafond
        elif n in ppows: A.stip(n, y, r + 1, ORA)                 # priemmacht-lamp
        elif spf[n] == n: A.stip(n, y, r, BLU)                    # priem
        else: A.stip(n, y, r, (200, 200, 200))                   # samengesteld
    A.rand(); return A

img = C.Img(900, 900)
A = paneel(img, (60, 20, 880, 880), 3, NMAX, 0, KMAX, 20.0, 40.0, r=2)
A.kader(3, 45, 0, 100)
img.save(C.OUT + '3234_lampen_uit.png')

img = C.Img(900, 900)
B = paneel(img, (60, 20, 880, 880), 3, 45, 0, 100, 5.0, 20.0, r=4)
img.save(C.OUT + '3234_lampen_in.png')
print('tijd', round(time.time() - t0, 1), 's')
