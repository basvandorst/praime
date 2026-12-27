from sympy import *

print("=== C1. K' => K'' , exact ===")
eps, M, Y = symbols('varepsilon M Y', positive=True)
# |T_m| << Y^(1/4+eps) on an octave of M terms, |N| = c*Y^(1/2)
# sum_{m~M} |T_m|^2 << M * Y^(1/2+2eps) = M*|N|*Y^(2eps)/c
lhs_exp = Rational(1,2) + 2*eps           # exponent of Y in M^-1 * sum |T|^2
rhs_exp = Rational(1,2) + 2*eps
print("  K' with eps gives K'' with Y-exponent 2eps:", simplify(lhs_exp-rhs_exp)==0, " => K'' exponent =", 2*eps)

print()
print("=== C2. K'' => Theorem N : the threshold on K'''s own epsilon ===")
# per octave: sum_{m~M}|T_m|/(pi m) <= (1/(pi M)) * sqrt(M * sum|T_m|^2)
#            <= (1/(pi M)) * sqrt(M * C*M*|N|*Y^eps) = (sqrt C/pi) sqrt(|N| Y^eps)
# |N| ~ Y^(1/2):  = Y^(1/4 + eps/2) ; times ~log Y octaves
e_oct = Rational(1,4) + eps/2
need  = Rational(1,3)
sol = solve(Eq(e_oct, need), eps)
print("  per-octave exponent:", e_oct, "   equals 1/3 at eps =", sol)
print("  so K'' needs eps < 1/6 =", Rational(1,6), "=", float(Rational(1,6)))
print("  K'  needs eps < 1/12 =", Rational(1,12), "=", float(Rational(1,12)))
print("  ratio of the two thresholds:", Rational(1,6)/Rational(1,12))

print()
print("=== C3. the (1/2,1/2) / second-derivative bound on the interval ===")
m = symbols('m', positive=True)
X    = Y**Rational(1,2)                 # interval length
lam  = m*Y**Rational(-1,2)              # |f''|
b1 = simplify(X*sqrt(lam)); b2 = simplify(1/sqrt(lam))
print("  X*sqrt(|f''|)  =", b1, "=", simplify(b1/(Y**Rational(1,4))), "* Y^(1/4)")
print("  |f''|^(-1/2)   =", b2, "=", simplify(b2/(Y**Rational(1,4))), "* Y^(1/4)")
print("  total          = (sqrt m + 1/sqrt m) Y^(1/4)  : confirmed")
print("  this is Y^(1/4+eps) iff sqrt m <= Y^eps, i.e. m <= Y^(2 eps)  -> m must be Y^(o(1))")

print()
print("=== C4. horn (a): per-passage vs summed, and the two thresholds ===")
P_c, ell_c = Rational(447,1000), Rational(206,100)      # P = 0.447 Y^(1/3), ell = 2.06 Y^(1/6)
# per passage: sqrt(2m) Y^(-1/4) * ell + Y^(1/4)/sqrt(2m)
per1_c = ell_c*sqrt(2); per1_e = Rational(-1,4)+Rational(1,6)
per2_c = 1/sqrt(2);     per2_e = Rational(1,4)
print("  per-passage term 1 : %s * sqrt(m) * Y^(%s)   [num %.4f]" % (per1_c, per1_e, float(per1_c)))
print("  per-passage term 2 : %s / sqrt(m) * Y^(%s)   [num %.4f]" % (per2_c, per2_e, float(per2_c)))
s1_c = P_c*per1_c; s1_e = Rational(1,3)+per1_e
s2_c = P_c*per2_c; s2_e = Rational(1,3)+per2_e
print("  SUMMED  term 1     : %.4f * sqrt(m) * Y^(%s)" % (float(s1_c), s1_e))
print("  SUMMED  term 2     : %.4f / sqrt(m) * Y^(%s)" % (float(s2_c), s2_e))
print("  -> 350's display pairs the UNsummed term 1 (2.9134 sqrt m Y^(-1/12))")
print("     with the SUMMED term 2 (0.3161 Y^(7/12)/sqrt m).  Summed term 1 is %.4f sqrt(m) Y^(1/4)." % float(s1_c))
# threshold where endpoint term exceeds trivial |N| = Y^(1/2)
mm = symbols('mm', positive=True)
thr = solve(Eq(s2_c*Y**s2_e/sqrt(mm), Y**Rational(1,2)), mm)[0]
print("  endpoint term > trivial Y^(1/2)  iff  m <", simplify(thr), "=", nsimplify(s2_c**2), "* Y^(1/6)")
print("     numerically  m < %.4f Y^(1/6)   (350 says 'for all m < Y^(1/6)')" % float(s2_c**2))
thr2 = solve(Eq(s2_c*Y**s2_e/sqrt(mm), Y**Rational(1,4)), mm)[0]
print("  endpoint term reaches Y^(1/4)    iff  m =", simplify(thr2), " i.e. %.4f Y^(2/3)" % float(s2_c**2))
# where does summed term 1 overtake summed term 2
cross = solve(Eq(s1_c*sqrt(mm)*Y**s1_e, s2_c*Y**s2_e/sqrt(mm)), mm)[0]
print("  summed term 2 dominates for m <", simplify(cross), " i.e. %.4f Y^(1/3)" % float(s2_c/s1_c))

print()
print("=== C5. large-sieve threshold from the measured delta ===")
print("  measured delta^-1/|N|^2 = 2.218, 2.147, 0.399, 0.794  -> delta^-1 asymp |N|^2 asymp Y")
print("  Montgomery useful for M >> delta^-1, so the threshold is M >> Y^(1-o(1)), NOT Y^(5/6).")
for Yv,r in ((10**8,2.218),(10**9,2.147),(10**10,0.399),(10**12,0.794)):
    print("     Y=1e%-2d : delta^-1 = %.3f * Y ;  Y^(5/6)/Y = %.3e" % (len(str(Yv))-1, r, Yv**Rational(5,6)/Yv))

print()
print("=== C6. the Rayleigh/1-over-ln2 link, both directions ===")
N, sig = symbols('N sigma', positive=True)
# Rayleigh(sigma): E r^2 = 2 sigma^2 ; median = sigma sqrt(2 ln 2)
med_if_meansq_N = sqrt(N/2)*sqrt(2*log(2))
print("  E|T|^2 = N  =>  median =", simplify(med_if_meansq_N/sqrt(N)), "* sqrt(N) =", float(sqrt(log(2))))
sig_sol = solve(Eq(sig*sqrt(2*log(2)), sqrt(N)), sig)[0]
print("  median = sqrt(N) =>  E|T|^2 =", simplify(2*sig_sol**2), "=", float(1/log(2)), "* N")
print("  1/ln2 =", float(1/log(2)))

print()
print("=== C7. octave shares sum, and the share above m* ===")
sh = [0.26,0.67,6.70,10.75,8.52,10.12,14.67,11.39,12.18,12.70,12.06]
print("  shares sum to %.2f %%" % sum(sh))
print("  share at m>3 (octaves m=1 and m=2-3 removed): %.2f %%" % (sum(sh)-sh[0]-sh[1]))
print("  share at m>7 : %.2f %%" % (sum(sh)-sh[0]-sh[1]-sh[2]))
print("  -> '94-99 % of the weight at m > m*' for m* = 2-4 : consistent")
