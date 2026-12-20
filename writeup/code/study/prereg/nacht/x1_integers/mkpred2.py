import math,datetime
SIG_DEV=0.0068; SIGC=math.sqrt((0.418**2+0.372**2+0.214**2+0.411**2)/4)
def rdc(f):
    d={};c={}
    for l in open(f):
        a=l.split()
        if a[0]=='class': c[int(a[1])]=list(map(float,a[2:]))
        elif len(a)==2:
            try: d[a[0]]=float(a[1])
            except: pass
    return d,c
def diag_th(x):
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x))
    s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
xs=[10000000,20000000,30000000]
out=["# X1b predictions: second blind set (non-dyadic x) and the per-class form test (registered "+datetime.datetime.utcnow().strftime("%Y-%m-%d %H:%M UTC")+")\n\n"]
out.append("""Written after PREDICTIONS_x1.md (registered 08:38:32, verdicts P1/P2/P3 all PASS at 2^23..2^25). Model Z_int is
unchanged (c = 3, no refit; the first blind set is not used for anything here). New: three non-dyadic x and a test of
the per-tuple FORM of the excess by splitting the shifts into four classes by (3 | h, 5 | h).

No prime data at x = 10^7, 2*10^7, 3*10^7 has been computed. The engine now pads the FFT to the next power of two
(checked against direct Python at x = 6000: kappa, sum R^2, 2N3 agree to all printed digits). The theory side
(blind2/hl*.txt) was computed before this file.

## Class definitions and training (x <= 2^22, trainc/)

class 0: 3 does not divide h, 5 does not; 1: 5 | h only; 2: 3 | h only; 3: 15 | h. For class C:
res_C = sum_{h in C} E^2 - D_C - 2N3_HL,C - D4_HL,C (D_C the data diagonal of the class, D4 by the same sampling,
per-class ratio estimator), W1_C = 2 sum_{h in C} S(h)^2 (x-h), c_C = res_C / W1_C.
Z_int says c_C = 3 in every class. A diagonal-like excess (res proportional to D_C) would instead give equal res_C/D_C.

Training per class (c_C with MC s.e., and res_C/D_C):

""")
out.append("```\n"+open('trainc/classes.txt').read()+"```\n")
out.append(f"""
rms(c_C - 3) over 2^18..2^22: 0.418, 0.372, 0.214, 0.411 (classes 0..3); pooled sigma_C = {SIGC:.3f} (contains MC error,
zero noise and any trend; used as the per-class sigma). (res/D)_3 / (res/D)_0 in training: 2.4 to 3.3.

## Predictions (BLIND)

""")
out.append("| x | M0 (HL only) | **Z_int** | W1/D_th | sigma | window Z +- 3 sigma | per-class Z: c_C = 3, window |\n|---|---|---|---|---|---|---|\n")
scl=[]
for x in xs:
    h,ch=rdc(f"blind2/hl{x}.txt"); D=diag_th(x); L=math.log(x)
    t3=h['n3x2_hl']/D; t4=h['d4_est']/D; w1=2*h['sumS2W']/D
    m0=1+t3+t4; z=m0+3*w1
    smc=h['d4_se']/D; spp=6.5/math.sqrt(x); s=math.sqrt(SIG_DEV**2+smc**2+spp**2+(0.75*5e-4)**2)
    scl.append(s/w1)
    out.append(f"| {x:.0e} | {m0:.5f} | **{z:.5f}** | {w1:.5f} | {s:.5f} | [{z-3*s:.5f}, {z+3*s:.5f}] | [{3-3*SIGC:.2f}, {3+3*SIGC:.2f}] |\n")
smean=math.sqrt(sum(v*v for v in scl))/3
out.append(f"""
## Verdict rules

* Q1: kappa inside the Z_int window at all three x.
* Q2: all 12 per-class c_C inside [{3-3*SIGC:.2f}, {3+3*SIGC:.2f}].
* Q3 (form): (res/D)_3 / (res/D)_0 > 1.73 at all three x (sqrt(3): the geometric midpoint between the diagonal-form
  value 1 and the W1-form value of about 3 seen in training).
* Q4: mean over the three x of c = (kappa - M0)/(W1/D_th) inside 3 +- 3 x {smean:.3f}.
* Gates: sum R = (psi_odd^2 - sum f^2)/2; T3(data) - T3(HL) within 2/sqrt(x).
""")
open("PREDICTIONS_x1b.md","w").write("".join(out))
print("".join(out))
