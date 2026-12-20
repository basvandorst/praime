import sys, itertools

def run(p, r, B):
    q = p ** r
    M = q - 1
    W = [p ** w for w in range(r)]
    def S(c, i):
        return sum(c[w] * p ** ((w + i) % r) for w in range(r))
    def L(c):
        return min(S(c, i) // M for i in range(r))
    box = sorted(itertools.product(range(B + 1), repeat=r), key=sum)
    isg = {t: any(t) and sum(a * b for a, b in zip(t, W)) % M == 0 for t in box}
    minimal = []
    for t in box:
        if not isg[t]:
            continue
        if not any(isg[s] for s in itertools.product(*[range(x + 1) for x in t]) if s != t):
            minimal.append(t)
    G = {}
    badE = 0
    badF = 0
    for c in box:
        best = 0
        stepok = False
        lc = L(c)
        for t in minimal:
            if all(a <= b for a, b in zip(t, c)):
                rest = tuple(b - a for a, b in zip(t, c))
                best = max(best, 1 + G[rest])
                if L(rest) == lc - 1:
                    stepok = True
        G[c] = best
        if best != lc:
            badE += 1
            if badE <= 5:
                print("MISMATCH", p, r, c, best, lc, flush=True)
        if lc >= 1 and not stepok:
            badF += 1
            if badF <= 5:
                print("STEPFAIL", p, r, c, lc, flush=True)
    print(f"p={p} r={r} B={B} boxes={len(box)} minimal={len(minimal)} E_mismatch={badE} F_fail={badF}", flush=True)

for a in sys.argv[1:]:
    p, r, B = map(int, a.split(","))
    run(p, r, B)
