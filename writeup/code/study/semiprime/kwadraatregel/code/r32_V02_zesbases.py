"""V02 ord_p(b)/(p-1) tegen p voor zes bases b = 2,3,6,7,10,12 naast elkaar. Punt op de bovenrand (ratio = 1) =
b is primitieve wortel mod p = 1/p is cyclisch (volledig reptend) in basis b. Aandeel cyclische priemen per basis
→ Artin 1927 (0,3739558; voor een kwadraatbasis 0, want b is dan altijd kwadraatrest). Controle: 2 is nooit
primitief voor p ≡ ±1 mod 8, want dan is (2/p) = +1 (Gauss), dus 2 een kwadraatrest en geen primitieve wortel."""
import sys, time
sys.path.insert(0, 'code'); import r32_common as C
from r31_paneel import Paneel
t0 = time.time()
BASES = [2, 3, 6, 7, 10, 12]

def order(b, p):
    n = p - 1; divs = []; j = 1
    while j * j <= n:
        if n % j == 0: divs += [j, n // j]
        j += 1
    for d in sorted(set(divs)):
        if pow(b, d, p) == 1: return d
    return n

# ---- controlemeting tot 20000 ----
PM = C.priemen(20000)
print(f'priemen tot 20000: {len(PM)}')
for b in BASES:
    pr = [p for p in PM if p > 2 and p % b != 0 and p not in (2, 5)]
    cyc = sum(1 for p in pr if order(b, p) == p - 1)
    extra = ''
    if b == 2:
        viol = sum(1 for p in pr if p % 8 in (1, 7) and order(2, p) == p - 1)
        extra = f'  | p≡±1 mod8 én cyclisch: {viol} (verwacht 0)'
    print(f'  b={b:2d}: cyclisch {cyc:4d}/{len(pr)} = {cyc/len(pr):.4f}   Artin 0,3739{extra}')

# ---- beeld: 6 panelen ----
BLAUW = (70, 120, 205); ROOD = (210, 40, 40); GRIJS = (190, 190, 185); GROEN = (26, 160, 60)
def paneel(img, b, X0, Y0, X1, Y1, PMAX, r):
    P = Paneel(img, X0, Y0, X1, Y1, 0, PMAX, 0, 1.0)
    P.yas(0.5, label=False)
    pr = [p for p in C.priemen(PMAX) if p > 2 and p % b != 0 and p not in (2, 5)]
    for p in pr:
        o = order(b, p); ratio = o / (p - 1)
        if ratio == 1.0:
            P.stip(p, 1.0, r + 1, ROOD)                     # cyclisch: op de bovenrand
        elif b == 2 and p % 8 in (1, 7):
            P.stip(p, ratio, r, GROEN)                      # p≡±1 mod8: nooit bovenaan
        else:
            P.stip(p, ratio, r, BLAUW)
    P.rand(); img.text(X0 + 4, Y0 + 4, 'b' + str(b), C.ZWART, 3)

# uit: 6 panelen, p tot 3000, rood kader = venster p≤400 van 'in'
img = C.Img(900, 900)
W, H = 288, 430; mx, my = 6, 12
for i, b in enumerate(BASES):
    X0 = 6 + (i % 3) * (W + mx); Y0 = 8 + (i // 3) * (H + my)
    paneel(img, b, X0, Y0, X0 + W, Y0 + H, 3000, 1.0)
    P = Paneel(img, X0, Y0, X0 + W, Y0 + H, 0, 3000, 0, 1.0); P.kader(0, 400, 0, 1.0)
img.save(C.OUT + '32V02_zesbases_uit.png')

# in: 6 panelen, p tot 400, grote stippen
img = C.Img(900, 900)
for i, b in enumerate(BASES):
    X0 = 6 + (i % 3) * (W + mx); Y0 = 8 + (i // 3) * (H + my)
    paneel(img, b, X0, Y0, X0 + W, Y0 + H, 400, 2.4)
img.save(C.OUT + '32V02_zesbases_in.png')
print('tijd', round(time.time() - t0, 1), 's')
