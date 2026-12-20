"""V04 cyclisch getal 142857 = (10^6-1)/7 = de periode van 1/7. Voor een volledig-reptende priem p is C =
(10^(p-1)-1)/p een cyclisch getal: de veelvouden ×1 … ×(p-1) zijn precies de p-1 cyclische rotaties van C.
'in' = de klok van 142857 met de zes veelvouden op hun rotatiepositie. 'uit' = 1/7, 1/17, 1/19, 1/23 als ring
van cijfers (kleur = positie in de periode). Eigenschap bekend sinds Midy/Gauss; cyclische getallen, Rademacher."""
import sys, time, math
sys.path.insert(0, 'code'); import r32_common as C
t0 = time.time()

def order(p):
    n = p - 1; divs = []; j = 1
    while j * j <= n:
        if n % j == 0: divs += [j, n // j]
        j += 1
    for d in sorted(set(divs)):
        if pow(10, d, p) == 1: return d
    return n
def cijfers(p):
    r = 1; ds = []
    for _ in range(order(p)):
        r *= 10; ds.append(r // p); r %= p
    return ds

# ---- controlemeting: ×k is een rotatie, voor cyclische priemen ----
for p in [7, 17, 19, 23, 29, 47]:
    k = order(p)
    if k != p - 1:
        print(f'p={p}: niet cyclisch (periode {k} ≠ {p-1})'); continue
    cij = cijfers(p); s = ''.join(map(str, cij)); C_ = int(s)
    rots = {s[i:] + s[:i] for i in range(k)}            # alle k rotaties als string
    allrot = all(str(m * C_).zfill(k) in rots for m in range(1, p))
    print(f'p={p:2d}: C={C_} ; ×1..×{p-1} allemaal een rotatie van C: {allrot}  ({len(rots)} verschillende rotaties)')

# ---- beeld: uit = vier cyclische getallen als ringen ----
ZW = C.ZWART
def ring(img, cx, cy, R, p, rp=5, lbl=True):
    cij = cijfers(p); k = len(cij)
    for j in range(k):
        a = 2 * math.pi * j / k - math.pi / 2
        x = cx + R * math.cos(a); y = cy + R * math.sin(a)
        col = C.wiel(j / k)
        img.disc(x, y, rp, (int(col[0] * .85 + 20), int(col[1] * .85 + 20), int(col[2] * .85 + 20)))
        img.text(int(x) - 3, int(y) - 5, str(cij[j]), ZW, 2)
    img.text(int(cx) - 10, int(cy) - 7, '1' + str(p), ZW, 3)

img = C.Img(900, 900)
for i, p in enumerate([7, 17, 19, 23]):
    cx = 240 + (i % 2) * 420; cy = 240 + (i // 2) * 420
    R = 70 + 7 * order(p) ** 0.5
    ring(img, cx, cy, min(R, 185), p, rp=5 if p < 20 else 4)
img.save(C.OUT + '32V04_cyclischgetal_uit.png')

# ---- beeld: in = klok van 142857 met de zes veelvouden ----
img = C.Img(900, 900)
p = 7; cij = cijfers(p); s = ''.join(map(str, cij)); C7 = int(s); k = 6
cx, cy, R = 450, 470, 300
# welke multiplier geeft de rotatie die op positie j begint?
mult_op = {}
for m in range(1, 7):
    rs = str(m * C7).zfill(6)
    j = s.index(rs[0]) if rs in {s[i:] + s[:i] for i in range(6)} else None
    # exacte rotatie-offset: vind i met s[i:]+s[:i]==rs
    for i in range(6):
        if s[i:] + s[:i] == rs: mult_op[i] = m; break
for j in range(6):
    a = 2 * math.pi * j / k - math.pi / 2
    x = cx + R * math.cos(a); y = cy + R * math.sin(a)
    col = C.wiel(j / k)
    img.disc(x, y, 22, (int(col[0] * .85 + 20), int(col[1] * .85 + 20), int(col[2] * .85 + 20)))
    img.text(int(x) - 7, int(y) - 11, str(cij[j]), ZW, 5)
    # arm vanuit centrum + multiplier-label
    xe = cx + (R - 30) * math.cos(a); ye = cy + (R - 30) * math.sin(a)
    n = int(R);
    for t in range(n + 1): img.put(int(cx + (xe - cx) * t / n), int(cy + (ye - cy) * t / n), (200, 200, 195))
    xm = cx + (R + 55) * math.cos(a); ym = cy + (R + 55) * math.sin(a)
    img.text(int(xm) - 16, int(ym) - 8, 'x' + str(mult_op[j]), (200, 40, 40), 3)
    img.text(int(xm) - 36, int(ym) + 14, str(mult_op[j] * C7), (90, 90, 90), 2)
img.disc(cx, cy, 6, ZW)
img.text(30, 30, '142857 x1..x6 rotaties', ZW, 3)
img.save(C.OUT + '32V04_cyclischgetal_in.png')
print('tijd', round(time.time() - t0, 1), 's')
