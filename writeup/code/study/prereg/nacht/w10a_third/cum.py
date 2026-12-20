import sys, gzip, math

def load_obs(path):
    rows = {}
    for line in open(path):
        parts = line.split('|')
        m, D = map(int, parts[0].split())
        st = {}
        for p in parts[1:]:
            t = p.split()
            k = int(t[0])
            st[k] = [float(x) for x in t[1:]]
        rows[m] = (D, st)
    return rows

def load_st(path):
    out = {}
    with gzip.open(path, 'rt') if path.endswith('.gz') else open(path) as f:
        for line in f:
            parts = line.split('|')
            h = parts[0].split()
            m, D = int(h[0]), int(h[1])
            for p in parts[1:]:
                t = p.split()
                if t[0] == 'ST':
                    out[m] = {D + i: float(x) for i, x in enumerate(t[1:])}
    return out

def summary(rows):
    D = next(iter(rows.values()))[0]
    ks = sorted(next(iter(rows.values()))[1].keys())
    res = {}
    for k in ks:
        acc = [0.0] * 10
        for m, (_, st) in rows.items():
            for i in range(10): acc[i] += st[k][i]
        acc = [a / len(rows) for a in acc]
        res[k] = acc
    return D, res

if __name__ == '__main__':
    for path in sys.argv[1:]:
        rows = load_obs(path)
        D, res = summary(rows)
        print(f"D={D} moduli={len(rows)}")
        print(" n  j   E_obs    | single deg: mu var k3 k3bin | cumulative: mu var k3 k3bin k3poi | within-Q3: lam rho k3 k3bin excess eps=exc/lam")
        for k, a in res.items():
            E, mu1, v1, t1, muc, vc, tc, wl, wk2, wk3 = a
            r1 = v1 / mu1
            rc = vc / muc
            rw = wk2 / wl
            b1 = mu1 * r1 * (2 * r1 - 1)
            bc = muc * rc * (2 * rc - 1)
            bw = wl * rw * (2 * rw - 1)
            print(f"{k:3d} {k-D:2d} {E:10.2f} | {mu1:.4f} {v1:.4f} {t1:.4f} {b1:.4f} | {muc:.4f} {vc:.4f} {tc:.4f} {bc:.4f} {muc:.4f} | {wl:.4f} {rw:.4f} {wk3:.4f} {bw:.4f} {wk3-bw:+.4f} {(wk3-bw)/wl:+.5f}")
