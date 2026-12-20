import math,json
exec(open('tab15.py').read())
for x in [140000000,180000000]:
    o=rd(f'../x18_cfinite/hl/hl{x}.txt');P=json.load(open(f'PRED_{x}.json'));D=diag_th(x)
    t4o=o['d4_est']/D;so=o['d4_se']/D
    print(f"{x} T4_hl7={t4o:+.5f}+-{so:.5f} T4_hl17={P['t4']:+.5f}+-{P['smc']:.5f} diff={t4o-P['t4']:+.5f} z={(t4o-P['t4'])/math.hypot(so,P['smc']):+.2f} T3_same={abs(o['n3x2_hl']/D-P['t3'])<1e-12} W1_same={abs(2*o['sumS2W']/D-P['w1'])<1e-12}")
