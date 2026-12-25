#!/usr/bin/env python3
"""Window parity law across theta: ops of `winpar win p h` for h = x^theta, 5 random p per cell,
parity checked against a numpy sieve of (p, p+h] (primes + prime powers)."""
import subprocess, random, math, sys, json
import numpy as np

BIN = './winpar'
random.seed(20261225)

def sieve_pp_parity(p, h):
    """number of prime powers in (p, p+h], mod 2, by a segmented sieve (ground truth)."""
    lo, hi = p + 1, p + h            # inclusive
    L = hi - lo + 1
    r = math.isqrt(hi)
    small = np.ones(r + 1, dtype=bool); small[:2] = False
    for i in range(2, math.isqrt(r) + 1):
        if small[i]:
            small[i*i::i] = False
    primes = np.nonzero(small)[0]
    seg = np.ones(L, dtype=bool)
    for q in primes:
        q = int(q)
        start = (-lo) % q
        seg[start::q] = False
    nprimes = int(seg.sum())
    # prime powers q^e <= hi with e >= 2
    npp = 0
    for q in primes:
        q = int(q); v = q * q
        while v <= hi:
            if v >= lo: npp += 1
            v *= q
    return (nprimes + npp) % 2, nprimes

def win(p, h):
    out = subprocess.run([BIN, 'win', str(p), str(h)], capture_output=True, text=True, timeout=600).stdout
    par = int(out.split('mod 2 =')[1].split()[0])
    ops = int(out.split('ops=')[1].split()[0])
    return par, ops

def main():
    xs = [10**12, 10**14]
    thetas = [0.1, 0.2, 0.3, 0.4, 0.5]
    res = {}
    for x in xs:
        res[str(x)] = {}
        for th in thetas:
            h = int(round(x ** th))
            cells = []
            for _ in range(5):
                p = random.randrange(x, 2 * x)
                par, ops = win(p, h)
                spar, npr = sieve_pp_parity(p, h)
                cells.append(dict(p=p, h=h, ops=ops, par=par, sieve=spar, ok=(par == spar), nprimes=npr))
                print(f"x={x:.0e} th={th} h={h} p={p} ops={ops} par={par} sieve={spar} {'OK' if par==spar else 'MISMATCH'}", flush=True)
            res[str(x)][str(th)] = cells
        # fit alpha
        hs = []; mo = []
        for th in thetas:
            c = res[str(x)][str(th)]
            hs.append(math.log(c[0]['h'])); mo.append(math.log(sum(d['ops'] for d in c) / 5))
        a, b = np.polyfit(hs, mo, 1)
        r = math.exp(mo[-1] - mo[0])
        res[str(x)]['alpha'] = a; res[str(x)]['ratio_05_01'] = r
        print(f"x={x:.0e}: alpha = {a:.4f}, ops(0.5)/ops(0.1) = {r:.3f}", flush=True)
    # full-count comparison at theta = 0.5
    for x in xs:
        p = res[str(x)]['0.5'][0]['p']; h = res[str(x)]['0.5'][0]['h']
        o1 = subprocess.run([BIN, 'pi', str(p)], capture_output=True, text=True).stdout
        o2 = subprocess.run([BIN, 'pi', str(p + h)], capture_output=True, text=True).stdout
        f1 = int(o1.split('ops=')[1].split()[0]); f2 = int(o2.split('ops=')[1].split()[0])
        res[str(x)]['full_two'] = f1 + f2
        print(f"x={x:.0e}: two full parities ops = {f1+f2}, window(0.5) ops = {res[str(x)]['0.5'][0]['ops']}, ratio window/full = {res[str(x)]['0.5'][0]['ops']/(f1+f2):.3f}", flush=True)
    mism = sum(1 for x in xs for th in thetas for d in res[str(x)][str(th)] if not d['ok'])
    print("total mismatches:", mism)
    json.dump(res, open('results.json', 'w'), indent=1)

if __name__ == '__main__':
    main()
