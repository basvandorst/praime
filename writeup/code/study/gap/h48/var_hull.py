"""Variance over real r of f_0(rK): disc and rotated ellipse. Hull via column extremes + monotone chain (h47 method)."""
import sys, json, math, time
import numpy as np
from scipy.stats import skew, kurtosis

SHIFT = {'disc': (0.0, 0.0), 'ellipse': (0.0, 0.0), 'shifted': (0.3, 0.7)}
def make_M(body):
    if body == 'disc':
        return np.eye(2)
    A, B, AL = 1.0, 0.6, 0.3
    c, s = math.cos(AL), math.sin(AL)
    Rm = np.array([[c, -s], [s, c]])
    return Rm @ np.diag([1/A**2, 1/B**2]) @ Rm.T

def column_extremes(r, M, t=(0.0, 0.0)):
    M11, M12, M22 = M[0,0], M[0,1], M[1,1]
    xmax = int(math.floor(r*math.sqrt(M22/(M11*M22-M12**2))))
    xi_all = np.arange(-xmax-1, xmax+2, dtype=np.int64)
    x = xi_all.astype(np.float64) - t[0]
    disc = M12**2*x**2 - M22*(M11*x**2 - r*r)
    ok = disc >= 0; x, disc = x[ok], disc[ok]
    sq = np.sqrt(disc)
    ylo = (-M12*x - sq)/M22 + t[1]; yhi = (-M12*x + sq)/M22 + t[1]
    ylo_i = np.ceil(ylo-1e-9).astype(np.int64); yhi_i = np.floor(yhi+1e-9).astype(np.int64)
    xi = xi_all[ok]
    for arr, step in ((ylo_i, 1), (yhi_i, -1)):
        yy = arr - t[1]
        q = M11*x**2 + 2*M12*x*yy + M22*yy**2
        arr[q > r*r*(1+1e-13)] += step
    keep = ylo_i <= yhi_i
    return xi[keep], ylo_i[keep], yhi_i[keep]

def cross(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])

def hull_vertices(xi, ylo, yhi):
    ps = sorted(set(zip(xi.tolist(), ylo.tolist())) | set(zip(xi.tolist(), yhi.tolist())))
    lo = []
    for p in ps:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0: lo.pop()
        lo.append(p)
    up = []
    for p in reversed(ps):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0: up.pop()
        up.append(p)
    return len(lo)-1 + len(up)-1

def main():
    body = sys.argv[1]; R = int(sys.argv[2]); nr = int(sys.argv[3]); seed = int(sys.argv[4])
    M = make_M(body); Om = 2*math.pi if body == 'disc' else 2*math.pi*0.6**(1/3)
    GAM = {'disc': 8, 'ellipse': 2, 'shifted': 1}[body]
    rng = np.random.default_rng(seed); rs = rng.uniform(R, 1.01*R, nr)
    t0 = time.time(); f0s = []
    for r in rs:
        f0s.append(hull_vertices(*column_extremes(r, M, SHIFT[body])))
    f0s = np.array(f0s, float); vals = f0s * rs**(-2/3)
    Cv, Cvar = 0.54967, 0.19210
    rbar = rs.mean()
    Vhat = vals.var(ddof=1) * rbar**(4/3)
    Vpred = Cvar*Om*rbar**(2/3)
    z = (vals - vals.mean())/vals.std(ddof=1)
    res = dict(body=body, R=R, n=nr, mean=float(vals.mean()), se=float(vals.std(ddof=1)/math.sqrt(nr)),
               pred_mean=Cv*Om, Vhat=float(Vhat), Vpred=float(Vpred), ratio=float(Vhat/Vpred), gamma=GAM, ratio_per_orbit=float(Vhat/Vpred/GAM),
               ratio_se=float(Vhat/Vpred*math.sqrt(2/(nr-1))),
               relsd=float(vals.std(ddof=1)/vals.mean()), relsd_pred=float(math.sqrt(Vpred)/(Cv*Om*rbar**(2/3))),
               skew=float(skew(z)), kurt=float(kurtosis(z, fisher=False)), seconds=time.time()-t0)
    print(json.dumps(res))
    json.dump(dict(res, f0=f0s.tolist(), rs=rs.tolist()), open(f"var_{body}_{R}.json", "w"))

if __name__ == "__main__":
    main()
