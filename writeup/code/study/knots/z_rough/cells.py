# Conditional means by sign cell for primes and sieved integers; the cross term as a conditional-mean sum. argv: tag
import numpy as np, sys, itertools
tag = sys.argv[1]
d = np.load(f"data_{tag}.npz"); di = np.load(f"int_{tag}.npz")
ks = d["ks"]; S = d["S"].astype(float); Ssm = d["S_sm7"].astype(float); Sro = S - Ssm; sym = d["sym"]; P = len(d["primes"]); K = len(ks)
Si = di["Sint"].astype(float); Sismo = di["Ssm"].astype(float); Siro = Si - Sismo; Nsm = di["Nsm"].astype(float); J = int(di["J"])
X7 = (2 * d["X"][0] + 2 * sym[0] * d["X"][1] + 2 * sym[1] * d["X"][2] + 2 * d["X"][3] + 2 * sym[2] * d["X"][4] + 2 * sym[0] * sym[1] * d["X"][5] + 2 * sym[3] * d["X"][6]) / np.sqrt(ks.astype(float))
cop = np.all(sym[:4] != 0, axis=0)
delta = P / J
print(f"[{tag}] P={P} J={J} delta=P/J={delta:.4f}  K={K} coprime {cop.sum()}")
print(f"primes:   own_sm={(Ssm**2).mean()/P:.4f} cross={2*(Ssm*Sro).mean()/P:.4f} (coprime k: {2*(Ssm[cop]*Sro[cop]).mean()/P:.4f})")
print(f"integers: own_sm/J={(Sismo**2).mean()/J:.4f} cross/J={2*(Sismo*Siro).mean()/J:.4f} (coprime: {2*(Sismo[cop]*Siro[cop]).mean()/J:.4f}); V^int={((Si**2).mean()-J)/J:.4f}")
print("cell (s2,s3,s5,s7)   n   | primes: E[sm] E[ro]  ro/sm | integers: E[sm] E[ro] ro/sm  E[S^int] | delta*E[sm_int] delta*E[ro_int] | E[D7]")
tot_p = tot_i = tot_mix = 0.0; rows = []
for e in itertools.product([1, -1], repeat=4):
    m = cop.copy()
    for a in range(4): m &= sym[a] == e[a]
    n = m.sum(); pr = n / cop.sum()
    a1, b1 = Ssm[m].mean(), Sro[m].mean(); a2, b2 = Sismo[m].mean(), Siro[m].mean()
    tot_p += pr * a1 * b1; tot_i += pr * a2 * b2; tot_mix += pr * a1 * (delta * b2)
    rows.append((e, n, a1, b1, a2, b2, Si[m].mean(), X7[m].mean()))
    print(f"{str(e):20s}{n:5d} | {a1:8.1f} {b1:8.1f} {b1/a1 if abs(a1)>5 else float('nan'):6.2f} | {a2:8.1f} {b2:8.1f} {b2/a2 if abs(a2)>5 else float('nan'):6.2f} {Si[m].mean():8.1f} | {delta*a2:8.1f} {delta*b2:8.1f} | {X7[m].mean():6.1f}")
print(f"cross(primes, coprime) from cells: {2*tot_p/P:.4f}; integers: {2*tot_i/J:.4f}; mixed (prime sm x delta*int ro): {2*tot_mix/P:.4f}")
# all-plus cell share
e0 = rows[0]; pr0 = e0[1] / cop.sum()
print(f"all-plus cell share of the prime cross term: {2*pr0*e0[2]*e0[3]/P/(2*tot_p/P):.3f}")
# per-k regression: is S_ro ~ -alpha S_sm within cells? pooled
alpha = -(Ssm[cop] * Sro[cop]).sum() / (Ssm[cop] ** 2).sum()
alpha_i = -(Sismo[cop] * Siro[cop]).sum() / (Sismo[cop] ** 2).sum()
print(f"pooled regression slope -S_ro/S_sm: primes {alpha:.3f}, integers {alpha_i:.3f}")
np.save(f"cells_{tag}.npy", np.array([(r[1], r[2], r[3], r[4], r[5], r[6], r[7]) for r in rows]))
