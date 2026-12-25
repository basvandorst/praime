"""Window count of prime powers MODULO 3 by lattice counts (loop 293).

Identity (exact over Z): 3^omega = d_3 * g (Dirichlet convolution); 3^omega has local factor (1 + 2T)/(1 - T),
d_3 has (1 - T)^{-3}, so g has local factor (1 + 2T)(1 - T)^2 = 1 - 3 T^2 + 2 T^3:
g is supported on m = s^2 t^3, s, t squarefree and coprime, g(m) = (-3)^omega(s) 2^omega(t).
    sum_{n in W} 3^omega(n) = sum_{m powerful} g(m) * T3(W_m),   W_m = integers N in (p/m, (p+h)/m],
    T3(P, Q) = #{(a, b, c) : P < abc <= Q}  (ordered triples).
3^omega(n) mod 9 = 1, 3, 0 for omega = 0, 1, >= 2, so for 1 not in W:
    sum_{n in W} 3^omega(n) == 3 * PP(W)  (mod 9),   PP = number of prime powers in W.

T3 of a window by the smallest coordinate a <= Q^(1/3):
    T3 = sum_a [ 3 E(a) + 3 F(a) + G(a) ],
    E(a) = #{(b, c) : b, c > a, bc in (P', Q']},  P' = P // a, Q' = Q // a   (2-d shell: hull differences)
    F(a) = #{c > a : a^2 c in (P, Q]},  G(a) = [a^3 in (P, Q]].
Rows a with Q' == P' contribute nothing (only about h ln(Q^(1/3)/h) rows beyond a = h survive).
Rows m > h of the powerful sum are located by T-differences + bisection on s for m = s^2 t^3 (t squarefree).
Cost (derived): about x^(1/3) h^(2/3) hull units plus a scan of a <= x^(1/3)."""
import sys, time
from math import isqrt
sys.path.insert(0, '/home/bas/praime/writeup/code/study/parity')
from gcount import D, T, S_hyp, icbrt, iroot4
from hull import Stat

def g_val(m_fact):
    """g(m) from the factorisation {p: e}; 0 if any e == 1 or e >= 5."""
    v = 1
    for e in m_fact.values():
        if e == 2: v *= -3
        elif e == 3: v *= 2
        else: return 0
    return v

def S_range(Y, a):
    """sum_{b=1}^{a} Y // b, a <= sqrt(Y) assumed when a > direct range (hull), else direct."""
    if Y <= 0 or a <= 0: return 0
    if a * a > Y:
        # split: b <= sqrt Y by S_hyp, b in (sqrt Y, a] by rows (Y//b small): direct, bounded by a - sqrt(Y)
        s = isqrt(Y)
        tot = S_hyp(Y, s)
        for b in range(s + 1, a + 1):
            tot += Y // b
        Stat.ops += a - s
        return tot
    return S_hyp(Y, a)

def E_count(P1, Q1, a):
    """#{(b, c): b > a, c > a, P1 < bc <= Q1}."""
    if Q1 <= P1: return 0
    tot = D(Q1) - D(P1)
    tot -= 2 * (S_range(Q1, a) - S_range(P1, a))
    # add back b <= a and c <= a: bc <= a^2
    if a * a > P1:
        add = 0
        for b in range(1, a + 1):
            add += min(a, Q1 // b) - min(a, P1 // b)
        Stat.ops += a
        tot += add
    return tot

def T3_window(P, Q, stats=None):
    """#{(a, b, c): P < abc <= Q}, P < Q integers."""
    if Q <= P: return 0
    A = icbrt(Q)
    tot = 0; rows = 0
    for a in range(1, A + 1):
        Stat.ops += 1
        P1 = P // a; Q1 = Q // a
        G = 1 if (P < a ** 3 <= Q) else 0
        # F(a): c > a with a^2 c in (P, Q]
        cq = Q // (a * a); cp = P // (a * a)
        F = (cq - cp) - max(0, min(a, cq) - min(a, cp))
        if Q1 > P1:
            rows += 1
            E = E_count(P1, Q1, a)
        else:
            E = 0
        tot += 3 * E + 3 * F + G
    if stats is not None:
        stats['rows'] = stats.get('rows', 0) + rows
    return tot

def sqfree_table(R):
    t = bytearray([1]) * (R + 1)
    q = 2
    while q * q <= R:
        t[q * q::q * q] = bytearray(len(range(q * q, R + 1, q * q)))
        q += 1
    return t

def locate_s(P, Q, lo, hi):
    """all s in (lo, hi] with floor(Q/s^2) > floor(P/s^2), by bisection on T-differences."""
    out = []
    def cnt(a, b):
        if b <= a: return 0
        return T(Q, a + 1, min(b, isqrt(Q))) - T(P, a + 1, min(b, isqrt(P)))
    def rec(a, b):
        if cnt(a, b) == 0: return
        if b - a == 1:
            out.append(b); return
        mid = (a + b) // 2
        rec(a, mid); rec(mid, b)
    rec(lo, hi)
    return out

def factor_small(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def window_3omega_sum(p, h, stats=None):
    """sum_{n in (p, p+h]} 3^omega(n), exact, by the powerful-number convolution."""
    x = p + h
    tot = 0
    tmax = icbrt(x)
    sq = sqfree_table(tmax)
    nrows = 0
    for t in range(1, tmax + 1):
        if not sq[t]: continue
        t3 = t ** 3
        Pt = p // t3; Qt = x // t3
        if Qt <= Pt: continue
        ft = factor_small(t)
        # s rows: s^2 with floor(Qt/s^2) > floor(Pt/s^2)
        smax = isqrt(Qt)
        sdirect = min(smax, isqrt(Qt - Pt) + 1)
        ss = list(range(1, sdirect + 1))
        Stat.ops += sdirect
        if smax > sdirect:
            ss += locate_s(Pt, Qt, sdirect, smax)
        for s in ss:
            m = s * s * t3
            Pm = p // m; Qm = x // m
            if Qm <= Pm: continue
            # factorisation of m = s^2 t^3 with t squarefree: exponents 2*e_s(p) + 3*[p | t]
            fm = {}
            for q, e in factor_small(s).items(): fm[q] = fm.get(q, 0) + 2 * e
            for q in ft: fm[q] = fm.get(q, 0) + 3
            gm = g_val(fm)
            if gm == 0: continue
            nrows += 1
            tot += gm * T3_window(Pm, Qm, stats)
    if stats is not None: stats['mrows'] = nrows
    return tot

def window_pp_mod3(p, h, stats=None):
    S = window_3omega_sum(p, h, stats)
    assert S % 3 == 0
    return (S // 3) % 3

def pp_direct(p, h):
    import sympy
    c = 0
    for n in range(p + 1, p + h + 1):
        if sympy.isprime(n): c += 1
        else:
            pp = sympy.perfect_power(n)
            if pp and sympy.isprime(pp[0]): c += 1
    return c

def sum3omega_direct(p, h):
    import sympy
    return sum(3 ** len(sympy.factorint(n)) for n in range(p + 1, p + h + 1))

if __name__ == "__main__":
    import random
    mode = sys.argv[1]
    if mode == "check":
        x0 = int(float(sys.argv[2])); n = int(sys.argv[3]); hs = [int(v) for v in sys.argv[4].split(',')]; seed = int(sys.argv[5])
        random.seed(seed); bad = 0; bad3 = 0; cnt = 0
        for h in hs:
            for i in range(n):
                p = x0 + random.randrange(10 ** 6)
                Stat.ops = 0
                S = window_3omega_sum(p, h)
                ref = sum3omega_direct(p, h)
                if S != ref: bad3 += 1; print("MISMATCH 3omega", p, h, S, ref)
                r = (S // 3) % 3 if S % 3 == 0 else -1
                refpp = pp_direct(p, h) % 3
                if r != refpp: bad += 1; print("MISMATCH pp", p, h, r, refpp)
                cnt += 1
        print(f"x0={x0:g} checks={cnt} hs={hs} mismatches_3omega={bad3} mismatches_ppmod3={bad}")
    elif mode == "ops":
        x0 = int(float(sys.argv[2])); n = int(sys.argv[3]); seed = int(sys.argv[4]); hs = [int(v) for v in sys.argv[5].split(',')]
        random.seed(seed)
        for h in hs:
            opsl = []; rows = []; tt = time.time()
            for i in range(n):
                p = x0 + random.randrange(10 ** 6)
                Stat.ops = 0; st = {}
                window_pp_mod3(p, h, st); opsl.append(Stat.ops); rows.append(st.get('rows', 0))
            mo = sum(opsl) / n
            print(f"x0={x0:g} h={h} windows={n} mean_ops={mo:.0f} ops/(x^(1/3) h^(2/3))={mo/(x0**(1/3)*h**(2/3)):.2f} mean_rows={sum(rows)/n:.1f} sec/window={(time.time()-tt)/n:.2f}", flush=True)
    elif mode == "full":
        x0 = int(float(sys.argv[2]))
        Stat.ops = 0; t = time.time(); v = T3_window(0, x0)
        print(f"T3(0, {x0:g}) = {v} ops={Stat.ops} ops/x^(5/9)={Stat.ops/x0**(5/9):.2f} time={time.time()-t:.1f}s")
