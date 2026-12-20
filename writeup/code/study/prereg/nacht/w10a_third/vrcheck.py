from cum import load_obs, summary
A = [1, 2.0, 4.0, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063]
from fam import irr
def vr(D, j):
    k = D + j
    Ip = irr(k) - (1 if j == 0 else 0)
    Phi = 2 ** D - 1
    if j <= 2: return 1 - Ip / Phi
    return 1 - Ip / Phi + irr(k) / 2 ** k * (2 ** j - A[j])
for D in (12, 13, 14):
    _, res = summary(load_obs(f'tr_{D}.txt'))
    print(D, ' '.join(f"j{j}: law {vr(D,j):.4f} totobs {res[D+j][5]/res[D+j][4]:.4f} single {res[D+j][2]/res[D+j][1]:.4f} within {res[D+j][8]/res[D+j][7]:.4f}" for j in range(2, 8)))
