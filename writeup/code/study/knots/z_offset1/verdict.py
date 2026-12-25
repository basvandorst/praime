import json
s=json.load(open('pairsum_G_sq.json')); a=json.load(open('pairsum_G_all.json')); m=json.load(open('meas_G.json'))
I=P=S=0; nI=nP=nS=0
for key in s:
    z=m[key]['own_sm'][1]; zp=m[key]['own_sm_prime']; se=m[key]['own_sm_prime_se']
    dI=s[key]['own_sm'][0]/z-1; dIa=a[key]['own_sm'][0]/z-1; dP=s[key]['own_sm_prime']/zp-1; dPa=a[key]['own_sm_prime']/zp-1
    okI=abs(dI)<=0.005; okP=abs(dP)<=max(0.005,se/zp); nI+=1;nP+=1;I+=okI;P+=okP
    if key.endswith('|1'): nS+=1; S+= abs(dI)<abs(dIa)
    print(f"{key}: z31 meas {z:.4f} nosq {s[key]['own_sm'][0]:.4f} ({100*dI:+.2f}%) all ({100*dIa:+.2f}%) {'PASS' if okI else 'FAIL'} | prime meas {zp:.4f} se {se:.4f} nosq ({100*dP:+.2f}%) all ({100*dPa:+.2f}%) {'PASS' if okP else 'FAIL'}")
print(f"clause I {I}/{nI}  clause P {P}/{nP}  clause S {S}/{nS}")
