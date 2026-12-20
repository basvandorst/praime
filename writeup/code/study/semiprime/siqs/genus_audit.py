import random
from math import isqrt, log, sqrt

def is_prime(n):
    if n < 2 or n % 2 == 0: return n == 2
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0: return False
    return True

def kronecker_p(D, p):
    if p == 2:
        r = D & 7
        return 0 if (r & 1) == 0 else (1 if r in (1, 7) else -1)
    a = D % p
    if a == 0: return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r

def egcd(a, b):
    or_, r, os, s, ot, t = a, b, 1, 0, 0, 1
    while r:
        q = or_ // r
        or_, r = r, or_ - q * r
        os, s = s, os - q * s
        ot, t = t, ot - q * t
    return (-or_, -os, -ot) if or_ < 0 else (or_, os, ot)

def reduce_f(a, b, c, D):
    while True:
        if a > c or (a == c and b < 0): a, b, c = c, -b, a
        if -a < b <= a and (a < c or (a == c and b >= 0)): return (a, b, c)
        bn = ((b + a) % (2 * a)) - a
        if bn == -a: bn = a
        c = (bn * bn - D) // (4 * a); b = bn

def compose_f(f1, f2, D):
    a1, b1, c1 = f1; a2, b2, c2 = f2
    s, n = (b1 + b2) // 2, (b2 - b1) // 2
    d1, y1, x1 = egcd(a2, a1)
    d, y2, x2 = egcd(s, d1)
    v1, v2 = a1 // d, a2 // d
    a3 = v1 * v2
    r = (-x2 * y1 * n - y2 * c2) % v1
    b3 = b2 + 2 * v2 * r
    return reduce_f(a3, b3, (b3 * b3 - D) // (4 * a3), D)

def z_stat(a, b):
    ma, mb = sum(a)/len(a), sum(b)/len(b)
    va = sum((x - ma)**2 for x in a) / (len(a) - 1)
    vb = sum((x - mb)**2 for x in b) / (len(b) - 1)
    z = (ma - mb) / sqrt(va/len(a) + vb/len(b) + 1e-18)
    return ma, mb, z

# 300 random semipriemen in Klasse +1 ((5/p)=(5/q)=+1) vs 300 in Klasse -1 ((5/p)=(5/q)=-1)
rng = random.Random(2026)
p_plus, p_minus = [], []
cand = 1000003
while len(p_plus) < 700 or len(p_minus) < 700:
    if is_prime(cand):
        if cand % 5 in (1, 4) and len(p_plus) < 700: p_plus.append(cand)
        elif cand % 5 in (2, 3) and len(p_minus) < 700: p_minus.append(cand)
    cand += 2
rng.shuffle(p_plus); rng.shuffle(p_minus)
N_plus  = [p_plus[2*i]  * p_plus[2*i + 1]  for i in range(300)]
N_minus = [p_minus[2*i] * p_minus[2*i + 1] for i in range(300)]
small_p = [p for p in range(2, 400) if is_prime(p)]
split_cands = [p for p in small_p if p >= 7 and (p & 3) == 3]

def measure(N_list):
    L_arr, nst_arr, mean_g5, diff_g5_id, small_hit = [], [], [], [], []
    for N in N_list:
        D = -20 * N
        sqD = sqrt(-D)
        # 1) L_250
        lp = 0.0
        for p in small_p:
            if p > 250: break
            chi = kronecker_p(D, p)
            if chi != 0: lp += log(p / (p - chi))
        L_arr.append(lp)

        # 2) Exact 16-staps wandeling met KWADRATEN fp^2 (blijft 100% in het genus van start!)
        cur_g5 = reduce_f(5, 0, N, D)
        cur_id = (1, 0, 5 * N)
        acc_g5 = acc_id = 0.0
        hits = 0
        steps = 0
        for p in split_cands:
            if kronecker_p(D, p) != 1: continue
            r = pow(D % p, (p + 1) // 4, p)
            if (r & 1) != 0: r = p - r
            fp = reduce_f(p, r, (r*r - D)//(4*p), D)
            fp2 = compose_f(fp, fp, D)  # kwadraat -> zit gegarandeerd in hoofdgenus!
            cur_g5 = compose_f(cur_g5, fp2, D)
            cur_id = compose_f(cur_id, fp2, D)
            if steps >= 4:  # sla eerste 4 opstartstappen over (mixen)
                acc_g5 += log(cur_g5[0])
                acc_id += log(cur_id[0])
                if cur_g5[0] < sqD / 5.0: hits += 1
            steps += 1
            if steps == 16: break
        nst_arr.append(sum(1 for p in split_cands if p < 250 and kronecker_p(D, p) == 1))
        mean_g5.append(acc_g5 / 12.0)
        diff_g5_id.append((acc_g5 - acc_id) / 12.0)
        small_hit.append(hits / 12.0)
    return L_arr, nst_arr, mean_g5, diff_g5_id, small_hit

A = measure(N_plus)
B = measure(N_minus)
names = ["L_250", "n_steps_old", "mean_log_a(g5)", "g5_minus_id", "small_a_frac"]
print("=== GENUS AUDIT (600 SEMIPRIEMEN, ell=5) ===")
for nm, xa, xb in zip(names, A, B):
    ma, mb, z = z_stat(xa, xb)
    print(f"{nm:14s}: {ma:+.4f} vs {mb:+.4f}")
    print(f"  -> z = {z:+.2f} sigma")
