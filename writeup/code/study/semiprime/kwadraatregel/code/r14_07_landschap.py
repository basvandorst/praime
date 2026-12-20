"""Idee 7: continu landschap Phi(x) = sin^2(pi x) + sin^2(pi sqrt(x^2-m)), m = sqrt n; nulpunten = oplossingen.
Telling van valse minima, bassins onder gedempte Newton, 2D-variant."""
import math, sys, time, random
sys.path.insert(0, __file__.rsplit('/',1)[0])
from r14_common import rijen_pqfb, controle

def Phi(x, m):
    s = math.sqrt(max(x*x - m, 0.0)); return math.sin(math.pi*x)**2 + math.sin(math.pi*s)**2
def dPhi(x, m):
    s = math.sqrt(max(x*x - m, 1e-300)); return math.pi*math.sin(2*math.pi*x) + math.pi*math.sin(2*math.pi*s)*x/s

def tel_minima(m, f, stap=0.01):
    lo, hi = math.sqrt(m), (m+1)/2
    N = int((hi-lo)/stap); prev = Phi(lo, m); cur = Phi(lo+stap, m); cnt = 0
    for i in range(2, N+1):
        nxt = Phi(lo+i*stap, m)
        if cur < prev and cur <= nxt: cnt += 1
        prev, cur = cur, nxt
    return cnt

def minimaliseer(x0, m, iters=200):
    """gradiëntafdaling met backtracking (robuust), daarna Newton-polish."""
    x = x0; lo = math.sqrt(m) + 1e-9
    for _ in range(iters):
        g = dPhi(x, m); step = 0.05
        while step > 1e-12:
            xn = max(x - step*g, lo)
            if Phi(xn, m) < Phi(x, m): break
            step /= 2
        if abs(xn - x) < 1e-12: break
        x = xn
    return x

random.seed(3); t0 = time.time()
print("rij: m, f, aantal lokale minima op [sqrt m, (m+1)/2], aantal gehele getallen daarin, bassinfracties (echt f / triviaal / vals)")
res = []
for n, p, q, f, b in rijen_pqfb() + [c for c in controle(30) if c[2] < 30][:10]:
    m = p*q; lo, hi = math.sqrt(m), (m+1)/2
    nmin = tel_minima(m, f)
    nint = math.floor(hi) - math.ceil(lo) + 1
    S = 400; echt = triv = 0
    for _ in range(S):
        x = minimaliseer(random.uniform(lo, hi), m)
        if abs(x - f) < 1e-3: echt += 1
        elif abs(x - hi) < 1e-3: triv += 1
    res.append((m, f, nmin, nint, echt/S, triv/S))
    print(f"  m={m:4d} f={f:3d}: minima {nmin:4d}, gehele {nint:4d}, verhouding {nmin/nint:.2f}; bassin echt {echt/S:.3f} (1/(hi-lo)={1/(hi-lo):.3f}), triviaal {triv/S:.3f}, vals {1-(echt+triv)/S:.3f}")
# formule voor bassin: ~ 1/(hi-lo)?
import statistics
print(f"  mediaan van bassin_echt·(hi−lo): {statistics.median(e*((m+1)/2-math.sqrt(m)) for m,f,_,_,e,_ in res):.2f}  (1 = 'elk heel getal een even grote put')")
print(f"  mediaan minima/gehele: {statistics.median(nm/ni for _,_,nm,ni,_,_ in res):.2f}")
# 2D-variant Psi(x,y) = sin^2 pi x + sin^2 pi y + ((x^2-y^2)^2 - n)^2/n^2 op de 7 rijen
def Psi(x, y, n): return math.sin(math.pi*x)**2 + math.sin(math.pi*y)**2 + ((x*x-y*y)**2 - n)**2/(n*n)
def grad(x, y, n):
    c = 4*((x*x-y*y)**2 - n)*(x*x-y*y)/(n*n)
    return math.pi*math.sin(2*math.pi*x) + c*2*x, math.pi*math.sin(2*math.pi*y) - c*2*y
print("2D-variant Psi(x,y) op (f,b)-vlak, 300 starts per rij, gradiëntafdaling met backtracking:")
for n, p, q, f, b in rijen_pqfb():
    m = p*q; lo, hi = math.sqrt(m), (m+1)/2; echt = 0; S = 300
    for _ in range(S):
        x = random.uniform(lo, hi); y = random.uniform(0, x)
        for _ in range(300):
            gx, gy = grad(x, y, n); st = 0.02; v = Psi(x, y, n)
            while st > 1e-12:
                xn, yn = x - st*gx, max(y - st*gy, 0.0)
                if Psi(xn, yn, n) < v: break
                st /= 2
            if abs(xn-x) + abs(yn-y) < 1e-10: break
            x, y = xn, yn
        if abs(x-f) < 1e-3 and abs(y-b) < 1e-3: echt += 1
    print(f"  n={n:6d}: bassin van (f,b)=({f},{b}): {echt/S:.3f}")
print(f"tijd {time.time()-t0:.1f}s")
