# F_q[t] twin of KNOTS 10a: the square-residue family of the Legendre column.
# For monic squarefree g of degree d and monic irreducible P of degree n: (P/g) = (r/g), r = P mod g.
# If r = c h^2 (c in F_q^*, h monic) then (P/g) = (c/g) = chi2(c)^d: deterministic.
# Column S_g = sum_P (P/g); deterministic part B_g = sum_{P: r = c h^2} chi2(c)^d; N_g = #such P, N_sq / N_ns by class of c.
# Outputs per (q, n, d): V = Pi/D (per-column variance excess), own = sum_g (B_g^2 - N_g)/D, cross = 2 sum_g B_g (S_g - B_g)/D,
# rest = [sum_g (S_g - B_g)^2 - (D - sum N_g)]/D, kernel units ku = Pi q^n/(#g I (I-1)), counts.
import sys, time, json
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic')
from fqvar import jacobi, irreducibles, squarefree_monics, pmod, pmul, chi2, trim, monics
q = int(sys.argv[1]); n = int(sys.argv[2]); d = int(sys.argv[3]); out = sys.argv[4] if len(sys.argv) > 4 else None
t0 = time.time()
irr = irreducibles(n, q); I = len(irr)
# c-square polynomials of degree < d: c * h^2 with h monic of degree j <= (d-1)//2
csq = {}
for j in range(0, (d - 1) // 2 + 1):
    for h in monics(j, q):
        h2 = pmul(h, h, q)
        for c in range(1, q):
            poly = trim([(c * x) % q for x in h2])
            csq[poly] = c
ncand = len(csq)
gs = list(squarefree_monics(d, q)); ng = len(gs)
S2 = 0; D = 0; sumB2 = 0; sumN = 0; sumBS = 0; sumNsq = 0; sumNns = 0; sumN2 = 0; sumNsq2 = 0; sumNns2 = 0; sumNsqNns = 0
chk = 0
rows = []
for g in gs:
    s = 0; B = 0; N = 0; Nsq = 0; Nns = 0; Dg = 0
    for P in irr:
        v = jacobi(P, g, q)
        if v == 0: continue
        Dg += 1; s += v
        r = pmod(P, g, q)
        c = csq.get(r)
        if c is not None:
            sgn = chi2(c, q) ** d
            if sgn != v: chk += 1
            B += sgn; N += 1
            if chi2(c, q) == 1: Nsq += 1
            else: Nns += 1
    S2 += s * s; D += Dg; sumB2 += B * B; sumN += N; sumBS += B * (s - B); sumNsq += Nsq; sumNns += Nns
    sumN2 += N * N; sumNsq2 += Nsq * Nsq; sumNns2 += Nns * Nns; sumNsqNns += Nsq * Nns
    rows.append((g, s, B, N, Nsq, Nns))
Pi = S2 - D
res = dict(q=q, n=n, d=d, ng=ng, I=I, D=D, ncand=ncand, Pi=Pi, V=Pi / D, ku=Pi * q ** n / (ng * I * (I - 1)),
           own=(sumB2 - sumN) / D, cross=2 * sumBS / D, rest=(S2 - 2 * sumBS - sumB2 - (D - sumN)) / D,
           EN=sumN / ng, ENsq=sumNsq / ng, ENns=sumNns / ng, EN2mN=(sumN2 - sumN) / ng,
           ENsq2mNsq=(sumNsq2 - sumNsq) / ng, ENns2mNns=(sumNns2 - sumNns) / ng, ENsqNns=sumNsqNns / ng,
           sign_mismatch=chk, secs=time.time() - t0)
print(json.dumps(res))
if out:
    with open(out, 'w') as f: json.dump(res, f)
