"""
Use a solver (PSLQ integer-relation) to FIND and VALIDATE the drift-law formula of round 11,
instead of trusting the hand-algebra:
   D(a) = 2 sqrt(a(b+1)N) - 2 sqrt(abN),  b=(p a - 1)/2 (delta=-1 resonant line),
   claimed: D(a) = Gamma (1 + c2/(p^2 a^2) + ...),  Gamma=sqrt(2N/p),  claimed c2 = 1/8.
PSLQ recovers c2 from high-precision numerics; a second independent check recomputes the derivative.
"""
import mpmath as mp
mp.mp.dps = 60

def D_of_a(N, p, a):
    b = (p*a - 1)  # keep integer *2 to avoid half; use b=(p a -1)/2 exactly -> require p a odd
    # p odd, a odd => p a odd => p a -1 even => b integer
    assert (p*a - 1) % 2 == 0, "need p*a odd"
    b = (p*a - 1)//2
    N = mp.mpf(N)
    return 2*mp.sqrt(a*(b+1)*N) - 2*mp.sqrt(a*b*N)

def find_c2(N, p, a):
    Gamma = mp.sqrt(2*N/mp.mpf(p))
    D = D_of_a(N, p, a)
    y = D/Gamma - 1          # should be ~ c2/(p^2 a^2) + O(1/a^3)
    basis = [y, mp.mpf(1)/(p*p*a*a)]
    rel = mp.pslq(basis, maxcoeff=10**6, maxsteps=10**5)
    return y, rel

if __name__ == "__main__":
    N = 10**18; p = 7
    print(f"N={N} p={p}  Gamma=sqrt(2N/p)")
    print("PSLQ: find integers [m0,m1] with m0*y + m1/(p^2 a^2) = 0, i.e. y = -(m1/m0)/(p^2 a^2):")
    for a in (401, 801, 1601, 3201):
        y, rel = find_c2(N, p, a)
        if rel:
            c2 = -mp.mpf(rel[1])/rel[0]
            print(f"  a={a:5d}: y={mp.nstr(y,8)}  PSLQ rel={rel}  => c2={mp.nstr(c2,10)}  (claim 1/8={0.125})")
        else:
            print(f"  a={a:5d}: y={mp.nstr(y,8)}  no relation found")
    # VALIDATE independently: second-order series of D/Gamma - 1 in 1/a (sympy, exact)
    import sympy as sp
    A, P = sp.symbols('A P', positive=True)
    Nn = sp.Integer(10**18)
    bsym = (P*A - 1)/2
    Dsym = 2*sp.sqrt(A*(bsym+1)*Nn) - 2*sp.sqrt(A*bsym*Nn)
    Gam = sp.sqrt(2*Nn/P)
    expr = sp.series((Dsym/Gam).rewrite(sp.sqrt), A, sp.oo, 3)  # expand for large A
    print("\nINDEPENDENT sympy large-a series of D/Gamma:")
    ser = sp.series(Dsym/Gam, A, sp.oo, 4).removeO()
    print("  D/Gamma =", sp.nsimplify(ser))
    # extract coefficient of 1/A^2
    coeff = sp.simplify(ser.coeff(A, -2))
    print("  coeff of 1/A^2 =", sp.simplify(coeff), " (claim: 1/(8 P^2))")
    print("  matches 1/(8P^2)?", sp.simplify(coeff - 1/(8*P**2)) == 0)
