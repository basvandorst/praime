# gapH63: mean-square check of the smoothed pure-norm cell sums for the hyperbola, with
# (a) proxy weights a'(n) cbar(lambda_n), (b) the full s-dependent weights a_n = sum_{qp'=n} c(lambda_n, s_{q,p'}; 1),
# (c) the s-dependent remainder alone. Also verifies the identity sum_n |T_n|^2 = sum_g K(g) S(g) (circularity of the
# Cauchy-Schwarz route) and lists |S(h)|/sqrt(N) per h.
# c(lambda, s; k) = int e(-k phi) P(edge | lambda, phi, s) dphi, with P the exact union-of-arcs measure in theta (h42).
import numpy as np, json, sys, time
from math import gcd
t0 = time.time()
Y0 = float(sys.argv[1]) if len(sys.argv) > 1 else 1e9
L = int(sys.argv[2]) if len(sys.argv) > 2 else 12
k1 = 1
R = np.sqrt(Y0); smax = Y0**0.18
lam_grid = np.arange(0.1, 6.001, 0.1)
NS = 256; s_grid = np.arange(NS)/NS
NPHI = 32; phis = (np.arange(NPHI)+0.5)/NPHI
NTH = 2048; th = (np.arange(NTH)+0.5)/NTH
def dist(x):  # distance to nearest integer
    return np.abs((x + 0.5) % 1.0 - 0.5)
# P(edge | lam, phi, s) on the (s, theta) grid
def P_edge(lam, phi):
    m1 = max(0, int(np.ceil(lam/8.0 - phi - 1e-12)))   # first m with W_m >= 1
    while 2*np.sqrt(2*(m1+phi)/lam) < 1: m1 += 1
    while m1 > 0 and 2*np.sqrt(2*(m1-1+phi)/lam) >= 1: m1 -= 1
    blocked = np.zeros((NS, NTH), bool)
    for m in range(m1):
        W = 2*np.sqrt(2*(m+phi)/lam)
        blocked |= dist(th[None, :] + m*s_grid[:, None]) < W/2
    W1 = 2*np.sqrt(2*(m1+phi)/lam)
    if W1 >= 2: edge = ~blocked
    else: edge = (~blocked) & (dist(th[None, :] + m1*s_grid[:, None]) > 1 - W1/2)
    return edge.mean(axis=1)   # over theta, for each s
C = np.zeros((len(lam_grid), NS), complex)
for i, lam in enumerate(lam_grid):
    acc = np.zeros(NS, complex)
    for phi in phis:
        acc += P_edge(lam, phi)*np.exp(-2j*np.pi*k1*phi)
    C[i] = acc/NPHI
cbar = C.mean(axis=1)
print('c table done', round(time.time()-t0,1), 's; |cbar| at lam=0.5,1,2,3,5:',
      [round(abs(cbar[np.argmin(abs(lam_grid-x))]),3) for x in [0.5,1,2,3,5]])
# check P_edge(lam) = 1 - lam/4 for lam <= 2 (mean over phi and s of P)
Pm = [np.mean([P_edge(l, p).mean() for p in phis]) for l in [0.5, 1.0, 2.0]]
print('P_edge mean at 0.5,1,2:', [round(x,4) for x in Pm], 'expected', [1-0.5/4, 1-1/4, 1-2/4])
# weights
nmax = int((6*R/2)**(2/3)); lo = max(1, int((0.3*R/2)**(2/3)))
a_full = np.zeros(nmax+1, complex); ap = np.zeros(nmax+1)
def interp_c(lam, s):
    i = np.clip((lam - 0.1)/0.1, 0, len(lam_grid)-1); i0 = int(np.floor(i)); i1 = min(i0+1, len(lam_grid)-1); fi = i - i0
    j = s*NS; j0 = int(np.floor(j)) % NS; j1 = (j0+1) % NS; fj = j - np.floor(j)
    return ((1-fi)*((1-fj)*C[i0,j0] + fj*C[i0,j1]) + fi*((1-fj)*C[i1,j0] + fj*C[i1,j1]))
for q in range(1, int(nmax**0.5)+1):
    for pp in range(q, nmax//q + 1):
        if pp/q >= smax: break
        if gcd(q, pp) != 1: continue
        n = q*pp; lam = 2*n**1.5/R
        s = 0.0 if q == 1 else pow(pp, -1, q)/q
        a_full[n] += interp_c(max(lam, 0.1), s); ap[n] += 1
n = np.arange(nmax+1).astype(float); lam_n = 2*np.maximum(n,1)**1.5/R
cb_n = np.interp(np.maximum(lam_n, 0.1), lam_grid, cbar.real) + 1j*np.interp(np.maximum(lam_n,0.1), lam_grid, cbar.imag)
a_proxy = ap*cb_n
a_rem = a_full - a_proxy
mask = np.zeros(nmax+1, bool); mask[lo:] = True
Nn = int(mask.sum())
ph = np.exp(2j*np.pi*k1*2*R*np.sqrt(np.maximum(n,1)))
out = dict(Y0=Y0, L=L, N=Nn, n_range=[lo, nmax], mean_aprime=float(ap[lo:].mean()))
Wt = np.array([1 - abs(h)/L for h in range(-L+1, L)]); K0 = float(np.sum(Wt**2))
for name, a in [('plain', ap.astype(complex)), ('proxy', a_proxy), ('full', a_full), ('remainder', a_rem)]:
    b = a*ph; b[~mask] = 0
    # smoothed cell sums T_n = sum_{|h|<L} W(h/L) b_{n+h}, over all n (zero-padded)
    T = np.convolve(b, Wt[::-1], mode='same')
    sumT2 = float(np.sum(abs(T)**2)); diag = float(np.sum(abs(b)**2))
    # identity: sum_n |T_n|^2 = sum_g K(g) S(g), K = W*W, S(g) = sum_n b_n conj(b_{n+g})
    K = np.convolve(Wt, Wt, mode='full'); gs = np.arange(-2*L+2, 2*L-1)
    Sg = np.array([np.sum(b[max(0,-g):nmax+1-max(0,g)]*np.conj(b[max(0,g):nmax+1-max(0,-g)])) for g in gs])
    ident = float(np.real(np.sum(K*Sg)))
    hs = np.arange(1, L); Sh = Sg[(gs >= 1) & (gs < L)]
    out[name] = dict(sum_T2=sumT2, K0_diag=K0*diag, ratio_sqrtcancel=sumT2/(K0*diag), trivial_ratio=float(np.sum(Wt))**2/K0,
                     identity_rel_err=abs(sumT2-ident)/sumT2, diag=diag, mean_abs2=diag/Nn,
                     brief_ratio_NLmean=sumT2/(Nn*L*diag/Nn),
                     abs_S_over_sqrtN=[float(abs(x))/np.sqrt(Nn) for x in Sh],
                     mean_abs_S_over_sqrtN_mean_a2=float(np.mean(abs(Sh)))/(np.sqrt(Nn)*diag/Nn),
                     sum_abs_S_over_diag=float(np.sum(abs(Sh)))/diag)
    print(name, {k: (round(v,4) if isinstance(v,float) else v) for k,v in out[name].items() if k != 'abs_S_over_sqrtN'})
# the brief's wrong step: with beta FIXED at its value at the range centre, the twisted short sums
# sum_h W a_{n+h} e(beta h + gamma h^2) have mean square sum_{h,h'} e(beta(h-h')+...) sum_n a_{n+h} conj a_{n+h'}: compute the
# phase variation of e(beta(n) g) over the range to document that beta is not constant.
beta = k1*R/np.sqrt(n[lo:]); out['beta_variation_turns_g1'] = float((beta.max()-beta.min()))
out['f1_prime_range_h1'] = [float(2*k1*R/(4*lo**1.5)), float(2*k1*R/(4*nmax**1.5))]
out['cubic_term_max_turns'] = float(k1*R*L**3/(8*lo**2.5))
out['time_s'] = time.time()-t0
json.dump(out, open(f'meansq_{int(Y0)}_L{L}.json','w'), indent=1)
print('beta variation over range (turns, g=1):', round(out['beta_variation_turns_g1'],1), ' cubic term max (turns):', round(out['cubic_term_max_turns'],3), ' time', round(out['time_s'],1))
