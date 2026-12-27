import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pl, numpy as np, json, math

def DM(t, M):
    """D_M(t)=sum_{m=1}^M cos(2 pi m t), stable at t->0."""
    s = np.sin(np.pi * t)
    out = np.where(np.abs(s) < 1e-12, float(M),
                   np.sin((2 * M + 1) * np.pi * t) / (2 * np.where(np.abs(s) < 1e-12, 1.0, s)) - 0.5)
    return out

def pair_stats(u, M, rows=256):
    N = len(u)
    A = Sp = S = 0.0
    for i in range(0, N, rows):
        blk = u[i:i+rows][:, None] - u[None, :]
        d = DM(blk, M)
        # remove the diagonal entries present in this block
        for r in range(blk.shape[0]):
            d[r, i + r] = 0.0
        A += np.abs(d).sum(); Sp += np.maximum(d, 0.0).sum(); S += d.sum()
    return A, Sp, S

def direct(u, M):
    tot = 0.0
    for m in range(1, M + 1):
        tot += abs(np.exp(2j * np.pi * m * u).sum())**2
    return tot

out = {}
for Y, M in ((10**6, 200), (10**7, 400), (10**8, 1000)):
    d = pl.block(Y); u, pid, xs = pl.narrow_u(d); N = len(u)
    A, Sp, S = pair_stats(u, M)
    dirsum = direct(u, M)
    lhs = dirsum                      # sum_{m<=M}|T_m|^2
    rhs = S + M * N                   # Lemma PC
    OD = S
    der_A = N * N * (1 + math.log(M))
    rec = dict(Y=Y, M=M, N=N, A=A, Sp=Sp, OD=OD, lhs=lhs, rhs=rhs,
               rel_ident=abs(lhs - rhs) / lhs,
               R=lhs / (M * N),
               A_over_der=A / der_A,
               C=A / abs(OD),
               CM_over=A / abs(OD) * M / (N * (1 + math.log(M))),
               rho_plus=Sp / A,
               Lplus=Sp / (M * N),
               Lplus_over_der=(Sp / (M * N)) / (0.56 * N * (1 + math.log(M)) / M))
    out[str(Y)] = rec
    print('Y=%-10g M=%-5d |N|=%-7d  ident rel %.2e   R=%.4f  OD/(M|N|)=%.4f' %
          (Y, M, N, rec['rel_ident'], rec['R'], OD/(M*N)))
    print('   A/(|N|^2(1+lnM)) = %.5f   C=A/|OD| = %.1f   C*M/(|N|(1+lnM)) = %.3f' %
          (rec['A_over_der'], rec['C'], rec['CM_over']))
    print('   rho+ = %.4f   Lplus = %.2f   Lplus/derived = %.3f' %
          (rec['rho_plus'], rec['Lplus'], rec['Lplus_over_der']))
json.dump(out, open('main.json', 'w'), indent=1)
