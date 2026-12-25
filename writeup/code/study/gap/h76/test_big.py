import numpy as np, sys, time
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h42')
from pedge_exact import pedge_given
from exact_s import pedge_phi, arcs
for lam, phi in [(100.0, 0.1), (300.0, 0.9), (1000.0, 0.4), (1000.0, 0.95), (2000.0, 0.5)]:
    t = time.time(); v, K = pedge_phi(lam, phi, True); dt = time.time() - t
    m1, LB, W = arcs(lam, phi)
    # reference: grid of 2e6 points on the support window [0, r] (times 2), plus check zero outside at 1e5 points
    r = min(0.5, (LB + 1 - W[m1-1]) / 2)
    Ns = 2000000; sg = r * (np.arange(Ns) + 0.5) / Ns
    acc = 0.0
    for i in range(0, Ns, 20000):
        acc += pedge_given(lam, phi, sg[i:i+20000]).sum()
    ref = 2 * r * acc / Ns
    so = r + (0.5 - r) * (np.arange(100000) + 0.5) / 100000
    outside = max(pedge_given(lam, phi, so[i:i+20000]).max() for i in range(0, 100000, 20000))
    print(f"lam={lam} phi={phi} m1={m1} exact={v:.12e} grid2e6={ref:.12e} rel={(v-ref)/ref:.2e} K={K} t={dt:.2f}s maxP_outside={outside:.1e}", flush=True)
