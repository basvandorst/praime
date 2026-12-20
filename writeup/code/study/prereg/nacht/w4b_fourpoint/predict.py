import modelZ as M, zpred
S2={26:280321221.9302313331,27:560642884.0465403716,28:M.SUMS2_28}
for n in (26,27,28):
    a=M.k4(n,S2[n],2.0); d=M.d3N(n,S2[n]); v=M.dev(n); lz=M.linZ(n)
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); base=I*I/q; w=2*base*S2[n]/(q*(N-1))
    print(f"n {n} Z {a+d+v:.5f} B4 {a:.5f} B4+d3N {a+d:.5f} d3N {d:.5f} ({d*n*n:.1f}/n2) dev {v:+.5f} ({v*n*n:+.1f}/n2) linZ(T*={n//2-1}) {lz:.5f} restpred {a+d+v-lz:.5f} w {w:.5f} tol {3*4.81/n/n:.4f} Dqn {M.Dqn(n,S2[n]):.4f}")
