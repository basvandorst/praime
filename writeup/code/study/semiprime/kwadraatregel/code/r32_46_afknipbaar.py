"""32-46 Afknipbare priemen als radiale bomen. Rechts-afknipbaar: begin bij 2,3,5,7 en plak rechts een cijfer, zolang het
getal priem blijft (83 knopen, diepte 8, grootste 73939133). Links-afknipbaar: plak links een cijfer != 0 (4260 knopen, 24
lagen, grootste 357686312646216567629137). Beide als zonnestraal: straal = diepte, hoek ~ aantal bladafstammelingen; de 15
priemen die in beide bomen voorkomen (2,3,5,7,23,37,53,73,313,317,373,797,3137,3797,739397) in rood.
Uitgezoomd: links de grote links-afknipbare boom, rechts de kleine rechts-afknipbare boom (rood kader eromheen).
Ingezoomd: de rechts-afknipbare boom vergroot met de getallen erbij. Theorie: Angell & Godwin 1977 (volledige telling); bekend."""
import sys, math, time
sys.path.insert(0, "code"); import r32_common as C
T0 = time.time()
_MR = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
def isp(n):
    if n < 2: return False
    for p in _MR:
        if n % p == 0: return n == p
    d = n - 1; r = 0
    while d % 2 == 0: d //= 2; r += 1
    for a in _MR:
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
def boom(rechts):
    """Bouw kinderenlijst en diepte. rechts=True -> cijfer rechts; anders links (geen 0)."""
    kind = {}; diepte = {2: 0, 3: 0, 5: 0, 7: 0}; fr = [2, 3, 5, 7]
    kind[0] = [2, 3, 5, 7]                                   # virtuele wortel 0
    for x in (2, 3, 5, 7): kind.setdefault(x, [])
    while fr:
        nf = []
        for x in fr:
            if rechts:
                cand = [x * 10 + d for d in (1, 3, 7, 9)]
            else:
                p10 = 10 ** len(str(x)); cand = [d * p10 + x for d in range(1, 10)]
            for y in cand:
                if isp(y):
                    kind[x].append(y); kind.setdefault(y, []); diepte[y] = diepte[x] + 1; nf.append(y)
        fr = nf
    return kind, diepte
def bladen(node, kind, memo):
    ch = kind.get(node, [])
    if not ch: return 1
    if node in memo: return memo[node]
    s = sum(bladen(c, kind, memo) for c in ch); memo[node] = s; return s
def layout(kind):
    """hoek per knoop via bladgewicht; wortel 0 krijgt [0, 2pi)."""
    memo = {}; hoek = {}
    def rec(node, a0, a1):
        hoek[node] = (a0 + a1) / 2
        ch = kind.get(node, [])
        if not ch: return
        tot = sum(bladen(c, kind, memo) for c in ch); a = a0
        for c in ch:
            w = bladen(c, kind, memo) / tot; rec(c, a, a + w * (a1 - a0)); a += w * (a1 - a0)
    rec(0, 0, 2 * math.pi); return hoek
GEMEEN = {2, 3, 5, 7, 23, 37, 53, 73, 313, 317, 373, 797, 3137, 3797, 739397}
kr, dr_ = boom(True); kl, dl = boom(False)
nr = len([n for n in kr if n != 0]); nl = len([n for n in kl if n != 0])
dmaxr = max(dr_.values()); dmaxl = max(dl.values())
print(f"rechts-afknipbaar: {nr} knopen, diepte {dmaxr}, grootste {max(n for n in kr if n!=0)}")
print(f"links-afknipbaar:  {nl} knopen, {dmaxl+1} lagen, grootste {max(n for n in kl if n!=0)}")
print(f"gemeenschappelijk: {len(set(kr)&set(kl)&GEMEEN)}  (meting: 83 rechts / 4260 links / 15 beide)")

def dkleur(d, dmax):
    t = d / dmax; return (int(40 + 60 * t), int(90 + 120 * t), int(200 - 120 * t))
def tekenboom(img, kind, hoek, diepte, cx, cy, R, dmax, labels=False):
    dstap = R / max(dmax, 1)
    def pos(n):
        return cx + diepte[n] * dstap * math.cos(hoek[n]), cy + diepte[n] * dstap * math.sin(hoek[n])
    for n in kind:
        if n == 0: continue
        for c in kind[n]:
            Xa, Ya = pos(n); Xb, Yb = pos(c)
            steps = int(max(abs(Xb - Xa), abs(Yb - Ya))) + 1
            for i in range(steps + 1):
                t = i / steps; img.put(int(Xa + t * (Xb - Xa)), int(Ya + t * (Yb - Ya)), (205, 205, 205))
    for n in kind:
        if n == 0: continue
        X, Y = pos(n)
        if n in GEMEEN: img.disc(X, Y, 4 if labels else 3, (214, 39, 40))
        else: img.disc(X, Y, 3 if labels else 1.6, dkleur(diepte[n], dmax))
        if labels: img.text(int(X) + 4, int(Y) - 3, str(n), C.ZWART, 1)

hr = layout(kr); hl = layout(kl)
# uit
img = C.Img(900, 900)
tekenboom(img, kl, hl, dl, 258, 450, 238, dmaxl)          # links: grote boom
tekenboom(img, kr, hr, dr_, 690, 450, 190, dmaxr)         # rechts: kleine boom
# rood kader rond rechterboom (x 480..899, y 258..642)
for xx in range(480, 900): img.put(xx, 258, (200, 40, 40)); img.put(xx, 642, (200, 40, 40))
for yy in range(258, 643): img.put(480, yy, (200, 40, 40)); img.put(898, yy, (200, 40, 40))
img.text(60, 30, str(nl), C.ZWART, 3); img.text(560, 30, str(nr), C.ZWART, 3)
img.save(C.OUT + "3246_afknipbaar_uit.png")
# in: alleen de rechts-afknipbare boom, groot, met getallen
img2 = C.Img(900, 900)
tekenboom(img2, kr, hr, dr_, 450, 450, 410, dmaxr, labels=True)
img2.save(C.OUT + "3246_afknipbaar_in.png")
print("klaar", round(time.time() - T0, 1), "s")
