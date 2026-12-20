import math
exec(open('tab.py').read().split('for k in')[0])
for k in range(10,17):
    e=rd(f"train/e{k}.txt"); h=rd(f"train/h{k}.txt")
    D=e['diag']; x=2**k
    kh=1+h['n3x2_hl']/D+h['d4_exact']/D
    res=e['kappa']-kh
    q4=h['sumS2W2']+h['d4_exact']
    fs=6/x*q4/D
    L=math.log(x)
    print(k, f"res={res:.5f} fs6/x={fs:.5f} ratio={res/fs:.4f} S2W/D={h['sumS2W']/D:.3e} res*L={res*L:.3f} diag/(xL)^2={D/(x*L)**2:.4f}")
