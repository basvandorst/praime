import math
exec(open('tab4.py').read().split('print()')[0].replace('print(f"{k} kap','pass #'))
print("| log2 x | kappa (data) | T3 HL | T4 HL | M0 = 1+T3+T4 | kappa - M0 | W1/D | c_eff = (kappa-M0)/(W1/D) | MC se |")
print("|---|---|---|---|---|---|---|---|---|")
for k,kap,kh,res,se,w1d,dd in rows:
    e=rd(f"train/e{k}.txt"); D=e['diag']
    h=rd(f"train/h{k}.txt") if k<18 else rd(f"train/hs{k}.txt")
    t3=h['n3x2_hl']/D; t4=(h.get('d4_exact',h.get('d4_est')))/D
    print(f"| {k} | {kap:.5f} | {t3:.5f} | {t4:.5f} | {kh:.5f} | {res:+.5f} | {w1d:.5f} | {res/w1d:.3f} | {se:.4f} |")
