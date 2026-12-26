#!/usr/bin/env python3
"""h221: the run law and the three candidates (a) between runs, (b) inside a run, (c) boundary."""
import sys, json, math
import numpy as np

def boot_Y(owner, nY, f, B=2000, seed=11):
    """Cluster bootstrap over Y: f(mask_of_runs, idxY) -> scalar."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(B):
        pick = rng.integers(0, nY, nY)
        sel = np.concatenate([np.flatnonzero(owner == i) for i in pick])
        out.append(f(sel, pick))
    return float(np.mean(out)), float(np.std(out, ddof=1))

def main():
    res = {}
    for tag in sys.argv[1:]:
        d = np.load(tag)
        Yc, X, nY, K0, lnK0, Y13, seed = d['meta']
        nY = int(nY)
        own = d['r_owner'].astype(int)
        Br, ell, npass = d['r_Br'], d['r_ell'], d['r_npass']
        A_in, Q_in, law_in = d['r_A_in'], d['r_Q_in'], d['r_law_in']
        BL, BR, BLm, BRm = d['r_BL'], d['r_BR'], d['r_BLm'], d['r_BRm']
        pf, pl = d['r_pf'], d['r_pl']
        V, Cnar, NR, NN = d['V'], d['Cnar'], d['NR'], d['NN']
        absB = np.abs(Br)

        # ---- (a) between runs
        Qr_Y = np.array([ (Br[own==i]**2).sum() for i in range(nY) ])
        R_run = math.sqrt((Cnar**2).mean() / Qr_Y.mean())
        rng = np.random.default_rng(7)
        flip = np.array([ abs((Br[own==i]*rng.choice([-1.0,1.0],size=(own==i).sum())).sum()) for i in range(nY) ])
        R_flip = math.sqrt((flip**2).mean()/Qr_Y.mean())
        l1l2 = np.array([ np.abs(Br[own==i]).sum()/math.sqrt((Br[own==i]**2).sum()) for i in range(nY) ])
        top3 = np.array([ np.sort(np.abs(Br[own==i]))[-3:].sum()/np.abs(Br[own==i]).sum() for i in range(nY) ])
        def _rrun(sel, p):
            num = np.mean([Cnar[i] ** 2 for i in p])
            den = np.mean([Qr_Y[i] for i in p])
            return math.sqrt(num / den)
        mR, sR = boot_Y(own, nY, _rrun)

        # ---- (b) inside a run
        R_in = math.sqrt((Br**2).sum()/Q_in.sum())
        R_in_b = boot_Y(own, nY, lambda sel,p: math.sqrt((Br[sel]**2).sum()/Q_in[sel].sum()))
        rw = absB/(0.289*np.sqrt(ell))
        rw_mass = absB.sum()/ (0.289*np.sqrt(ell)).sum()

        # ---- (c) boundary: random interior cut
        c_rand = float(np.corrcoef(BL, BR)[0,1])
        c_mid  = float(np.corrcoef(BLm, BRm)[0,1])
        half = 0.5*(np.abs(BL).mean()+np.abs(BR).mean())/absB.mean()
        halfm = 0.5*(np.abs(BLm).mean()+np.abs(BRm).mean())/absB.mean()
        c_rand_b = boot_Y(own, nY, lambda sel,p: float(np.corrcoef(BL[sel], BR[sel])[0,1]))
        # endpoint predictor
        c_end = float(np.corrcoef(absB, np.abs(pf-pl))[0,1])
        c_endsum = float(np.corrcoef(Br, pf-pl)[0,1])

        # ---- P4: predictors of log|B_run|
        y = np.log(np.maximum(absB, 1e-12))
        preds = dict(log_ell=np.log(ell), log_npass=np.log(np.maximum(npass,1)),
                     log_sqrtQin=0.5*np.log(np.maximum(Q_in,1e-12)),
                     log_law=np.log(np.maximum(law_in,1e-12)),
                     log_kmax=np.log(np.maximum(d['r_kmax'],1)),
                     log_absend=np.log(np.maximum(np.abs(pf-pl),1e-6)))
        r2 = {k: float(np.corrcoef(v,y)[0,1]**2) for k,v in preds.items()}
        # exponent of |B| in ell
        A = np.vstack([np.log(ell), np.ones_like(ell)]).T
        coef = np.linalg.lstsq(A, y, rcond=None)[0]
        resid = y - A@coef
        res[tag] = dict(
            Y=float(Yc), nY=nY, K0=float(K0), lnK0=float(lnK0), NR=float(NR.mean()),
            ell_mean=float(ell.mean()), ell_med=float(np.median(ell)),
            Ar_over_mu=float((np.array([np.abs(Br[own==i]).sum() for i in range(nY)])/V).mean()),
            mass_per_run=float(absB.mean()), mass_per_run_over_lnK0=float(absB.mean()/lnK0),
            # (a)
            R_run=round(R_run,4), R_run_boot=[round(mR,4),round(sR,4)], R_flip=round(R_flip,4),
            l1_over_l2=[round(float(l1l2.mean()),3), round(float(l1l2.std(ddof=1)/math.sqrt(nY)),3)],
            sqrt_NR=round(float(math.sqrt(NR.mean())),3),
            top3_share=[round(float(top3.mean()),4), round(float(top3.std(ddof=1)/math.sqrt(nY)),4)],
            # (b)
            R_in=round(R_in,4), R_in_boot=[round(R_in_b[0],4),round(R_in_b[1],4)],
            absB_over_sqrt_ell=[round(float(rw.mean()),4), round(rw_mass,4)],
            # (c)
            corr_LR_rand=[round(c_rand,4), round(c_rand_b[1],4)], corr_LR_mid=round(c_mid,4),
            half_over_whole=round(float(half),4), half_over_whole_mid=round(float(halfm),4),
            corr_absB_endpoints=round(c_end,4), corr_B_enddiff=round(c_endsum,4),
            # P4
            ell_exponent=round(float(coef[0]),4), resid_sd=round(float(resid.std()),4),
            r2={k: round(v,4) for k,v in r2.items()},
        )
    json.dump(res, open('ana.json','w'), indent=1)
    print(json.dumps(res, indent=1))

main()
