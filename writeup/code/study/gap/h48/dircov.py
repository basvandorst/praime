"""Disc: exact edge indicator E_v per primitive direction v (half-plane), 200 random real r in [R, 1.01R];
covariance structure between directions: same dihedral orbit, Farey neighbours (|det|=1), angular separation."""
import sys, math, json, time
import numpy as np
R = int(sys.argv[1]); nr = int(sys.argv[2]); LAM = float(sys.argv[3]); body = sys.argv[4] if len(sys.argv)>4 else 'disc'
if body == 'disc':
    M = np.eye(2)
else:
    c_, s_ = math.cos(0.3), math.sin(0.3); Rm = np.array([[c_,-s_],[s_,c_]]); M = Rm @ np.diag([1.0, 1/0.36]) @ Rm.T
Minv = np.linalg.inv(M); M11, M12, M22 = M[0,0], M[0,1], M[1,1]
rng = np.random.default_rng(21); rs = rng.uniform(R, 1.01*R, nr)
T = (LAM*1.01*R)**(1/3)
# primitive vectors v=(q,p') with angle in [0,pi): q>0 or (q==0,p'=1)
vs = []
Ti = int(T)+1
for q in range(0, Ti+1):
    for p in range(-Ti, Ti+1):
        if q == 0 and p != 1: continue
        if q > 0 and math.gcd(q, abs(p)) != 1: continue
        if q*q+p*p > T*T or q*q+p*p == 0: continue
        vs.append((q, p))
vs = np.array(vs); nv = len(vs)
def egcd(a, b):
    if b == 0: return (a, 1, 0)
    g, x, y = egcd(b, a % b); return (g, y, x - (a//b)*y)
E = np.zeros((nr, nv), np.int8); t0 = time.time()
for j, (q, p) in enumerate(vs):
    nrm2 = q*q+p*p; w = np.array([p, -q], float); nrm = math.sqrt(w @ Minv @ w)  # support value per unit r
    Avv = M11*q*q + 2*M12*q*p + M22*p*p
    # line p*x - q*y = m ; solution x0,y0: p*x0 - q*y0 = 1
    g, a, b = egcd(p, -q) if q else (1, 1, 0)   # p*a + (-q)*b = g = +-1
    if q == 0: a, b, g = 1, 0, 1  # v=(0,1): line x = m
    a //= g; b //= g
    for i, r in enumerate(rs):
        m = math.floor(r*nrm)
        while True:
            x0, y0 = a*m, b*m          # p*x0 - q*y0 = m
            # points (x0+q k, y0+p k): |.|^2 = nrm2 k^2 + 2(x0 q + y0 p) k + x0^2+y0^2 <= r^2
            B = M11*x0*q + M12*(x0*p + y0*q) + M22*y0*p; C = M11*x0*x0 + 2*M12*x0*y0 + M22*y0*y0 - r*r
            disc = B*B - Avv*C
            if disc >= 0:
                sq = math.sqrt(disc)
                k1 = math.ceil((-B - sq)/Avv); k2 = math.floor((-B + sq)/Avv)
                cnt = k2 - k1 + 1
                if cnt >= 1:
                    E[i, j] = 1 if cnt >= 2 else 0
                    break
            m -= 1
print(f"nv={nv} time={time.time()-t0:.1f}s", flush=True)
Ef = E.astype(float); S = Ef.sum(1)
pv = Ef.mean(0); varsum = np.sum(pv*(1-pv))*nr/(nr-1)
VarS = S.var(ddof=1)

# model P_edge (h42 table) sum for comparison
print(f"sum E mean={S.mean():.1f}  Var(S)={VarS:.1f}  sum p(1-p)={varsum:.1f}  ratio={VarS/varsum:.3f}")
# covariance matrix
Ec = Ef - pv; Cov = Ec.T @ Ec/(nr-1)
# orbit: dihedral images of (q,p): (±q,±p),(±p,±q) -> in half-plane; mark pairs in same orbit
ang = np.arctan2(vs[:,1], vs[:,0]) % np.pi
det = np.abs(np.outer(vs[:,0], vs[:,1]) - np.outer(vs[:,1], vs[:,0]))
sameorb = np.zeros((nv, nv), bool)
if body != 'disc': sameorb = np.zeros((nv, nv), bool)
idx = {(int(q),int(p)): j for j,(q,p) in enumerate(vs)}
for j,(q,p) in (enumerate(vs) if body=='disc' else []):
    for (u,w) in [(q,p),(-q,-p),(q,-p),(-q,p),(p,q),(-p,-q),(p,-q),(-p,q)]:
        if u < 0 or (u == 0 and w != 1): u, w = -u, -w
        if (int(u),int(w)) in idx: sameorb[j, idx[(int(u),int(w))]] = True
off = ~np.eye(nv, dtype=bool)
tot_cov = Cov[off].sum()
orb_cov = Cov[off & sameorb].sum()
far1 = Cov[off & ~sameorb & (det == 1)].sum()
rest = Cov[off & ~sameorb & (det > 1)].sum()
print(f"off-diag cov total={tot_cov:.1f}: same-orbit={orb_cov:.1f}, Farey(det=1) other-orbit={far1:.1f}, det>1={rest:.1f}; diag={np.trace(Cov):.1f}")
# correlation of Farey pairs by lambda class
sd = np.sqrt(np.diag(Cov)); ok = sd > 0
Cor = Cov/np.outer(sd, sd); Cor[~np.outer(ok, ok)] = np.nan
m1 = off & ~sameorb & (det == 1)
print(f"mean corr Farey pairs={np.nanmean(Cor[m1]):.4f} (n={m1.sum()}), det=2: {np.nanmean(Cor[off&~sameorb&(det==2)]):.4f}, det 3-5: {np.nanmean(Cor[off&~sameorb&(det>=3)&(det<=5)]):.4f}, det>5: {np.nanmean(Cor[off&~sameorb&(det>5)]):.5f}")
dang = np.abs(ang[:,None]-ang[None,:]); dang = np.minimum(dang, np.pi-dang)
nrm2s = vs[:,0]**2+vs[:,1]**2; samen = (nrm2s[:,None] == nrm2s[None,:])
mfar = off & ~sameorb & (dang >= 0.3)
print(f"far pairs: same-norm n={(mfar&samen).sum()} sum cov={Cov[mfar&samen].sum():.1f} mean corr={np.nanmean(Cor[mfar&samen]):.4f}; diff-norm n={(mfar&~samen).sum()} sum cov={Cov[mfar&~samen].sum():.1f} mean corr={np.nanmean(Cor[mfar&~samen]):.5f}")
# Farey conditional probabilities
ii, jj = np.where(m1)
E1 = Ef[:, ii]; E2 = Ef[:, jj]
p11 = (E1*E2).mean(); p1 = E1.mean(); p2 = E2.mean()
print(f"Farey pairs: P(E'=1|E=1)={p11/p1:.4f}  P(E'=1|E=0)={((1-E1)*E2).mean()/(1-p1):.4f}  P(E')={p2:.4f}")
# by angular separation bins (other orbits)
dang = np.abs(ang[:,None]-ang[None,:]); dang = np.minimum(dang, np.pi-dang)
for lo, hi in [(0,0.01),(0.01,0.03),(0.03,0.1),(0.1,0.3),(0.3,1.6)]:
    mm = off & ~sameorb & (dang>=lo) & (dang<hi)
    print(f"  dang [{lo},{hi}): n={mm.sum()} sum cov={Cov[mm].sum():.1f} mean corr={np.nanmean(Cor[mm]):.5f}")
json.dump(dict(R=R, nr=nr, LAM=LAM, nv=nv, meanS=S.mean(), VarS=VarS, varsum=varsum, tot_cov=tot_cov, orb_cov=orb_cov, farey_cov=far1, rest_cov=rest), open(f'dircov_{body}_{R}.json','w'), indent=1)
