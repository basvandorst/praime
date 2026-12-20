import modelZ as M, base4, zpred, tab, math
S2={26:280321221.9302313331,27:560642884.0465403716,28:M.SUMS2_28}
win={28:(2.6847,2.7215),27:(2.6137,2.6532),26:(2.6173,2.6599)}
Zreg={28:2.70307,27:2.63346,26:2.63864}
out=[]
for n in (26,27,28):
    g=base4.ing(f'test/ing_{n}.txt')[n]; k=g['kappa']
    a=M.k4(n,S2[n],2.0); d=M.d3N(n,S2[n]); v=M.dev(n); Z=a+d+v; B3=a+198.8/n**2
    akr=M.k4(n,S2[n],g['kappa_sr']); bias=k-akr
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); base=I*I/q; w=2*base*S2[n]/(q*(N-1))
    dd=tab.parse(f'test/dec_{n}.txt'); T=n//2-1
    lin=sum(dd['deg'][D][1] for D in dd['deg'] if D<=T); cr=sum(dd['deg'][D][2] for D in dd['deg'] if D<=T); cu=sum(dd['deg'][D][3] for D in dd['deg'] if D<=T)
    lz=M.linZ(n)
    inwin=win[n][0]<=k<=win[n][1]
    out.append(f"n {n} kappa {k:.6f} Z {Z:.6f} (reg {Zreg[n]}) kappa-Z {k-Z:+.6f} ({(k-Z)*n*n:+.2f}/n2) window {'IN' if inwin else 'OUT'} | B4 {a:.5f} ({k-a:+.5f}) B4+d3N {a+d:.5f} ({k-a-d:+.5f}) B3 {B3:.5f} ({k-B3:+.5f})")
    out.append(f"   bias(4pt, measured ksr {g['kappa_sr']:.6f}) {bias:.6f} = {bias*n*n:.1f}/n2 ; predicted d3N+dev+w(ksr-2) = {d+v+w*(g['kappa_sr']-2):.6f} ; fraction explained {(d+v+w*(g['kappa_sr']-2))/bias*100:.1f}% (d3N {d/bias*100:.1f}%, dev {v/bias*100:+.1f}%, sumrule {w*(g['kappa_sr']-2)/bias*100:+.1f}%) ; (Z-B4)/(kappa-B4) {(Z-a)/(k-a)*100:.1f}%")
    out.append(f"   D1 lin data {lin:.8f} zero {lz:.8f} rel {lin/lz-1:+.2e} | D2 cross {cr:+.5f} | D3 cross-cubic {cr-cu:+.5f} | rest {k-lin-cr:.5f}")
open('verdicts.txt','w').write('\n'.join(out)+'\n'); print('\n'.join(out))
