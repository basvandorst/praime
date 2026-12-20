import modelZ as M, base4, zpred, diag, tab, math
rows=diag.rows
print("n   dev*n2  2w*dksr*n2  resid(Z)*n2  resid(Zsr=k4+d3N+2w(ksr-2))*n2")
s1=s2=0;c=0
for n in range(17,29):
    fn = f'train/ing.txt' if n<26 else f'test/ing_{n}.txt'
    g=base4.ing(fn)[n]; S2=g['sumS2']
    I=zpred.Icount(n); q=2.0**n; N=2**(n-2); base=I*I/q; w=2*base*S2/(q*(N-1))
    a=M.k4(n,S2,2.0); d3=M.d3N(n,S2); dv=M.dev(n)
    r1=(g['kappa']-a-d3-dv)*n*n; r2=(g['kappa']-a-d3-2*w*(g['kappa_sr']-2))*n*n
    s1+=r1*r1; s2+=r2*r2; c+=1
    print(n,"%7.1f %7.1f %7.1f %7.1f"%(dv*n*n,2*w*(g['kappa_sr']-2)*n*n,r1,r2))
print("rms Z %.2f  Zsr %.2f"%(math.sqrt(s1/c),math.sqrt(s2/c)))
