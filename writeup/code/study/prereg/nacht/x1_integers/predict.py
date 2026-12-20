import math,sys
def rd(f):
    d={}
    for l in open(f):
        a=l.split()
        if len(a)==2:
            try: d[a[0]]=float(a[1])
            except: pass
    return d
def diag_th(x):
    L=math.log(x)
    s2=x*L-x-math.log(2)**2*math.floor(math.log2(x))
    s4=x*(L**3-3*L**2+6*L-6)
    return (s2*s2-s4)/2
B=42.980417774417866
A3=232.3341871055915
C0=3.2809876482687743
SIG_DEV=0.0068
for k in map(int,sys.argv[1:]):
    h=rd(f"blind/hl{k}.txt"); x=2**k; L=math.log(x); D=diag_th(x)
    t3=h['n3x2_hl']/D; t4=h['d4_est']/D; w1=2*h['sumS2W']/D
    m0=1+t3+t4
    sig_mc=h['d4_se']/D; sig_pp=6.5/math.sqrt(x); sig_diag=0.75*5e-4
    sig=math.sqrt(SIG_DEV**2+sig_mc**2+sig_pp**2+sig_diag**2)
    print(f"{k} T3={t3:.5f} T4={t4:.5f} W1/D={w1:.5f} w1est/D={h['w1_est']/D:.5f} M0={m0:.5f} MA={m0+3*w1:.5f} MB={m0+C0*w1:.5f} MC={m0+B/L*w1:.5f} MD={m0+A3/L**3:.5f} sig_mc={sig_mc:.5f} sig_pp={sig_pp:.5f} sig={sig:.5f} tol={3*sig:.5f}")
