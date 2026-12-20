exec(open('ref27.py').read().split('print("\\nblind rows')[0])
Kf=1.8246993251660262
for sd in [0.001776010289256257,0.001776010289256257*math.sqrt(27.0/16)]:
    c3=0
    for r in rows:
        kc=r['k']-(r['V']-Kf*r['q'])
        s=math.sqrt(r['s']**2-0.001776010289256257**2+sd**2)
        c3+=((kc-r['m0']-3*r['w1'])/s)**2
    print(f"sig_dev {sd:.5f}: chi2_const {c3:.2f}")
print("X15+X23 blind pooled (post hoc, 10 x): chi2_const", round(30.59+3.09,2), "limit 23.21; M_ab2", round(3.78+4.38,2))
