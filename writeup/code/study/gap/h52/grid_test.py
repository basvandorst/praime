import numpy as np, math
import deficit_model as dm
R, H = 20000, 6000
D = dm.directions((60*R)**(1/3), math.sqrt(2*(R+H))+3); q, p, n, N = D.T; t = np.sqrt(n.astype(float)); s = N/n
rwin = np.linspace(R, R+H-1, dm.NC_WIN); wwin = rwin**(-2/3)
rng0 = np.random.default_rng(0); idx = rng0.choice(len(n), 1500, replace=False)
u48 = u96 = u144 = 0.0; rnd = {}
for seed in (7, 8, 9):
    rng = np.random.default_rng(seed); S = rng.integers(16*R*R, 16*(R+H)**2, size=H); rr = np.sqrt(S.astype(float))/4; wr = rr**(-2/3)
    rnd[seed] = (rr, wr)
tot = {7: 0.0, 8: 0.0, 9: 0.0}
for i in idx:
    lams = t[i]**3/rwin
    u48 += dm.P_unif_win(lams, s[i], wwin, 48); u96 += dm.P_unif_win(lams, s[i], wwin, 96); u144 += dm.P_unif_win(lams, s[i], wwin, 144)
    for seed, (rr, wr) in rnd.items():
        tot[seed] += (dm.E_actual(rr, int(n[i]), int(N[i]), s[i])*wr).mean()
print("1500 directions: unif grid48 %.5f grid96 %.5f grid144 %.5f ; rnd seeds %s" % (u48, u96, u144, {k: round(v, 5) for k, v in tot.items()}))
