from mpmath import mp, quad, log, mpf
mp.dps=30
acc={2:8,3:36,4:240,5:1646,6:11184,7:81658,8:617236,9:4809260,10:38428640,11:313318870,12:2608090124,13:22097622486,14:189728535158}
# per-digit counts
per={2:8,3:28,4:204,5:1406,6:9538,7:70474,8:535578,9:4192024,10:33619380,11:274890230,12:2294771254,13:19489532362,14:167630912672}
C=mpf(11)/6
def li2(a,b): return quad(lambda t:1/log(t)**2,[a,b])
print("n  accum  C*Li2(10^n)  ratio   | per-digit  C*Li2(decade) ratio")
for n in range(2,15):
    L=li2(2,mpf(10)**n); Ld=li2(mpf(10)**(n-1),mpf(10)**n)
    print(n, acc[n], mp.nstr(C*L,8), mp.nstr(acc[n]/(C*L),6), "|", per[n], mp.nstr(C*Ld,8), mp.nstr(per[n]/(C*Ld),6))
# compare with Rivera ratio accum/(x/ln^2 x)
for n in (10,11,12,13,14):
    x=mpf(10)**n
    print(n, "accum/(x/ln^2x)=", mp.nstr(acc[n]/(x/log(x)**2),6), " C*Li2/(x/ln^2 x)=", mp.nstr(C*li2(2,x)/(x/log(x)**2),6))
