import sys, itertools

def pack(p, r, c):
    q = p ** r
    M = q - 1
    cols = [[(w, k) for k in range(c[w])] for w in range(r)]
    cols = [[[u] for u in col] for col in cols]
    def S(i):
        return sum(len(cols[w]) * p ** ((w + i) % r) for w in range(r))
    def L():
        return min(S(i) // M for i in range(r))
    groups = []
    while L() >= 1:
        l = L()
        if all(len(cols[w]) >= p - 1 for w in range(r)):
            g = []
            for w in range(r):
                for _ in range(p - 1):
                    g += cols[w].pop()
            groups.append(g)
            continue
        js = [j for j in range(r) if len(cols[j]) >= p and S((r - 1 - j) % r) // M >= l + 1]
        if not js:
            return None
        j = js[0]
        fused = []
        for _ in range(p):
            fused += cols[j].pop()
        cols[(j + 1) % r].append(fused)
    return groups

def run(p, r, B):
    q = p ** r
    M = q - 1
    bad = 0
    for c in itertools.product(range(B + 1), repeat=r):
        Lc = min(sum(c[w] * p ** ((w + i) % r) for w in range(r)) // M for i in range(r))
        gs = pack(p, r, c)
        ok = gs is not None and len(gs) == Lc
        if ok:
            used = [u for g in gs for u in g]
            ok = len(used) == len(set(used)) and all(g and sum(p ** w for w, _ in g) % M == 0 for g in gs)
            ok = ok and all(k < c[w] for w, k in used)
        if not ok:
            bad += 1
            if bad <= 5:
                print("FAIL", p, r, c, Lc, gs, flush=True)
    print(f"p={p} r={r} B={B} R_fail={bad}", flush=True)

for a in sys.argv[1:]:
    run(*map(int, a.split(",")))
