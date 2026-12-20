import sys, json
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x21_consec2/src")
import los
from los import phi, prime_divisors, von_mangoldt, characters, is_principal, L0, L1, A, B, log, pi, gcd

CACHE = {}

def chardata(q, m):
    if (q, m) not in CACHE:
        CACHE[(q, m)] = [(chi, L0(chi, m) * L1(chi, m) * A(q, chi, m)) for chi in characters(m) if not is_principal(chi, m)]
    return CACHE[(q, m)]

def s0c_table(q):
    f = phi(q)
    t = {}
    for v in range(q):
        if v == 0:
            t[0] = f / (2 * q) * log(q / (2 * pi)) - f / (2 * q) * sum(log(p) / (p - 1) for p in prime_divisors(q)) + 0.5
            continue
        d = gcd(v, q)
        m = q // d
        val = -f / (2 * q) * von_mangoldt(m) / phi(m) - B(q, v)
        acc = sum(chi[(v // d) % m].conjugate() * w for chi, w in chardata(q, m))
        t[v] = val + (acc / phi(m)).real
    return t

los.s0c_table = s0c_table

if __name__ == "__main__":
    out = {}
    for q in [int(x) for x in sys.argv[2].split(",")]:
        c1, c2, S = los.constants(q)
        out[str(q)] = {"c1": {f"{a},{b}": v for (a, b), v in c1.items()}, "c2": {f"{a},{b}": v for (a, b), v in c2.items()}, "S0c": {str(k): v for k, v in S.items()}}
        units = sorted({a for a, _ in c1})
        print(f"q={q} sum c2={sum(c2.values()):.2e} max|row sum|={max(abs(sum(c2[(a, b)] for b in units)) for a in units):.2e}")
    json.dump(out, open(sys.argv[1], "w"), indent=1)
