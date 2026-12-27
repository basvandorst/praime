import math
def B2(u):
    u -= math.floor(u); return 6*u*u - 6*u + 1

print("=== O7: does the exact autocovariance predict the BLOCK-SUM variance? ===")
print("    (342 prices the pair structure at sqrt(1+rho*nu) = sqrt(1/2) = 0.707, i.e. a factor 1.41)\n")
for Y in (10**9, 10**10, 3331667999977):
    X = math.isqrt(Y)
    psi = [ (Y % x)/x - 0.5 for x in range(X+1, 2*X+1) ]
    n = len(psi)
    var1 = sum(p*p for p in psi)/n
    betas = [ Y/(x*x) for x in range(X+1, 2*X+1) ]
    print("  Y=%-16d  Var(psi)=%.6f" % (Y, var1))
    for L in (2, 5, 20, 47, 200):
        # measured: variance of sums over consecutive windows of length L
        tot = 0.0; cnt = 0
        for i in range(0, n-L, L):
            s = sum(psi[i:i+L]); tot += s*s; cnt += 1
        meas = tot/cnt
        # law: L*Var(psi)*[1 + 2*sum_{h=1}^{L-1}(1-h/L)*E 6B2({h beta})]
        acc = 0.0
        for h in range(1, L):
            m = sum(B2(h*b) for b in betas)/n
            acc += (1 - h/L)*m
        law = L*var1*(1 + 2*acc)
        print("     L=%-4d  measured E[sum^2]=%10.4f   law=%10.4f   law/meas=%.3f"
              % (L, meas, law, law/meas if meas else float('nan')))
    print()
