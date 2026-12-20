"""32-30 GPD-cykels: de functionele graaf p -> GPD(p+b) (GPD = grootste priemfactor) op de priemen p <= 10^5.
Elke knoop heeft uitgraad 1, dus de graaf is een bos van bomen die in cykels (ringen) uitmonden. b = 210 heeft veel
delers. In = de bekende cykel 5 -> 13 -> 29 -> 61 van de afbeelding p -> GPD(2p+3) (want GPD(2*61+3)=GPD(125)=5),
met zijn aanvoerbomen. Puzzel P19 (praime, writeup 1250/1251). Zuivere Python."""
import math, time, sys, os
sys.path.insert(0, os.path.dirname(__file__)); import r31_common as C
t0 = time.time()
NMAX = 200010                                                # spf tot hier: dekt p+210 (p<=10^5) en 2p+3 (p<=10^5)
spf = list(range(NMAX + 1))
for i in range(2, math.isqrt(NMAX) + 1):
    if spf[i] == i:
        for j in range(i * i, NMAX + 1, i):
            if spf[j] == j: spf[j] = i
def GPD(n):
    g = 1
    while n > 1:
        p = spf[n]; g = p
        while n % p == 0: n //= p
    return g
PLIM = 100000
PR = [p for p in range(2, PLIM + 1) if spf[p] == p]          # priemen p <= 10^5
print(f'spf + {len(PR)} priemen  ({time.time()-t0:.1f} s)')
def analyse(fmap, nodes):
    """fmap: dict p->f(p). Vind cykels en bassins. Geeft (cycles, pred, basin_of, basin_size)."""
    state = {}                                               # 0 bezig, 1 klaar
    cyc_id = {}; cycles = []
    for s in nodes:
        if s in state: continue
        pad = []
        x = s
        while x not in state and x in fmap:
            state[x] = 0; pad.append(x); x = fmap[x]
        if x in fmap and state.get(x) == 0:                 # nieuwe cykel gevonden bij x
            cid = len(cycles); cyc = []
            y = x
            while True:
                cyc.append(y); cyc_id[y] = cid; y = fmap[y]
                if y == x: break
            cycles.append(cyc)
        for z in pad: state[z] = 1
    # predecessors + bassin (via cykel-id, volgen tot cykel)
    pred = {}
    for p in nodes:
        if p in fmap: pred.setdefault(fmap[p], []).append(p)
    basin_of = {}
    def wortel(p):
        seen = []
        while p not in cyc_id:
            seen.append(p)
            if p not in fmap: return None
            p = fmap[p]
        return cyc_id[p]
    bsize = [0] * len(cycles)
    for p in nodes:
        # bepaal cykel door te volgen (met memo)
        path = []; x = p
        while x not in basin_of and x not in cyc_id:
            path.append(x)
            if x not in fmap: break
            x = fmap[x]
        cid = basin_of.get(x, cyc_id.get(x))
        for z in path: basin_of[z] = cid
        if cid is not None: pass
    for p, cid in basin_of.items():
        if cid is not None: bsize[cid] += 1
    for cyc in cycles:
        for q in cyc:
            cid = cyc_id[q]; bsize[cid] += 1
    return cycles, pred, cyc_id, basin_of, bsize
# ---- hoofdkaart: p -> GPD(p+210) ----
B = 210
fmap = {p: GPD(p + B) for p in PR}
nodes = set(PR) | set(fmap.values())
cycles, pred, cyc_id, basin_of, bsize = analyse(fmap, nodes)
order = sorted(range(len(cycles)), key=lambda c: -bsize[c])
print(f'b = {B}: {len(cycles)} cykels; lengtes {sorted(len(c) for c in cycles)[:12]}... max {max(len(c) for c in cycles)}')
print(f'grootste bassins (cykel-lengte, bassin-grootte): {[(len(cycles[c]), bsize[c]) for c in order[:6]]}')
print(f'grootste cykel: {cycles[max(range(len(cycles)), key=lambda c: len(cycles[c]))][:10]}...')
# ---- in-kaart: p -> GPD(2p+3), de cykel 5->13->29->61 ----
g2 = {p: GPD(2 * p + 3) for p in PR}
nodes2 = set(PR) | set(g2.values())
cyc2, pred2, cid2, bas2, bs2 = analyse(g2, nodes2)
c5 = cid2.get(5)
print(f'p->GPD(2p+3): {len(cyc2)} cykels; cykel van 5 = {cyc2[c5] if c5 is not None else None}, bassin {bs2[c5] if c5 is not None else 0}')
# ===================== tekenen (radiale lay-out) =====================
ROOD = (200, 40, 40); ORANJE = C.KLEUR[5]; BLAUW = C.KLEUR[13]; GROEN = (40, 150, 60)
DEPTHKL = [(200, 60, 40), (235, 150, 40), (150, 180, 60), (40, 160, 120), (60, 130, 200), (120, 110, 200), (160, 160, 170)]
def radiaal(img, cx, cy, R0, dR, cyc, pred, budget, labelcyc=False, maxdepth=3, maxkids=16):
    """Teken cykel als ring + aanvoerbomen naar buiten. pred[q] = voorgangers van q.
    Symmetrisch: per knoop hoogstens maxkids takken (grootste bassins eerst), tot diepte maxdepth."""
    L = len(cyc)
    pos = {}; parent = {}; depth = {}; kids = {}
    for i, q in enumerate(cyc):
        th = 2 * math.pi * i / L; pos[q] = (cx + R0 * math.cos(th), cy + R0 * math.sin(th), th); depth[q] = 0
    cset = set(cyc); laag = list(cyc); seen = set(cyc); tot = len(cyc)
    while laag and tot < budget:
        nieuw = []
        for q in laag:
            if depth[q] >= maxdepth: continue
            vs = [p for p in pred.get(q, []) if p not in seen and p not in cset]
            vs.sort(key=lambda p: -len(pred.get(p, [])))      # dikste takken eerst
            for p in vs[:maxkids]:
                seen.add(p); parent[p] = q; depth[p] = depth[q] + 1; kids.setdefault(q, []).append(p); nieuw.append(p); tot += 1
                if tot >= budget: break
            if tot >= budget: break
        laag = nieuw
    # subtree-grootte voor hoekverdeling
    nodes_by_depth = sorted(seen, key=lambda z: -depth.get(z, 0))
    sz = {z: 1 for z in seen}
    for z in nodes_by_depth:
        if z in parent: sz[parent[z]] = sz.get(parent[z], 1) + sz[z]
    # hoeken toekennen: elke cykelknoop krijgt wig [th - pi/L, th + pi/L]
    wig = {}
    for i, q in enumerate(cyc):
        th = pos[q][2]; wig[q] = (th - math.pi / L, th + math.pi / L)
    def plaats(q):
        a0, a1 = wig[q]; ch = kids.get(q, [])
        if not ch: return
        tot_sz = sum(sz[c] for c in ch); a = a0
        for c in ch:
            span = (a1 - a0) * sz[c] / tot_sz; mid = a + span / 2; a += span
            r = R0 + depth[c] * dR; pos[c] = (cx + r * math.cos(mid), cy + r * math.sin(mid), mid)
            wig[c] = (mid - span / 2, mid + span / 2); plaats(c)
    for q in cyc: plaats(q)
    # teken kanten (kind -> ouder)
    for p, q in parent.items():
        if p in pos and q in pos:
            xa, ya, _ = pos[p]; xb, yb, _ = pos[q]; lijn(img, xa, ya, xb, yb, DEPTHKL[min(depth[p], 6)])
    # cykelring-kanten
    for i, q in enumerate(cyc):
        xa, ya, _ = pos[q]; xb, yb, _ = pos[cyc[(i + 1) % L]]; lijn(img, xa, ya, xb, yb, ROOD)
    # knopen
    for z, (x, y, _) in pos.items():
        d = depth.get(z, 0); img.disc(x, y, 1.6 if d else 4.0, ROOD if d == 0 else DEPTHKL[min(d, 6)])
    if labelcyc:
        for q in cyc:
            x, y, _ = pos[q]; img.text(int(x) + 5, int(y) - 4, str(q), C.ZWART, 2)
def lijn(img, xa, ya, xb, yb, c):
    n = int(max(abs(xb - xa), abs(yb - ya))) + 1
    for i in range(n + 1):
        t = i / n; img.put(int(xa + t * (xb - xa)), int(ya + t * (yb - ya)), c)
def kader_rood(img):
    img.rect(2, 2, img.w - 2, 4, ROOD); img.rect(2, img.h - 4, img.w - 2, img.h - 2, ROOD)
    img.rect(2, 2, 4, img.h - 2, ROOD); img.rect(img.w - 4, 2, img.w - 2, img.h - 2, ROOD)
# uit: het ene reuzenbassin (cykel van lengte 15 slokt bijna alle priemen op) als centrale ring + aanvoerbomen
img = C.Img(900, 900)
cbig = order[0]
radiaal(img, 450, 450, 110, 72, cycles[cbig], pred, 2000, labelcyc=False, maxdepth=3, maxkids=14)
img.text(20, 20, str(B), ROOD, 3)                            # b
img.text(20, 870, str(len(cycles[cbig])), ROOD, 2); img.text(70, 870, str(bsize[cbig]), BLAUW, 2)  # cykellengte, bassin
kader_rood(img); img.save(C.OUT + '3230_gpdcykels_uit.png')
# in: de cykel 5->13->29->61 van p->GPD(2p+3) met aanvoerbomen
img = C.Img(900, 900)
radiaal(img, 450, 450, 130, 85, cyc2[c5], pred2, 1200, labelcyc=True, maxdepth=4, maxkids=9)
kader_rood(img); img.save(C.OUT + '3230_gpdcykels_in.png')
print('tijd', round(time.time() - t0, 1), 's')
