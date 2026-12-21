import numpy as np, math
from sympy import primepi
Z1=np.load("z5_complex.npy"); Z2=np.load("z5_real.npy")
PSI={1:1,3:-1j,7:1j,9:-1}        # psi(2) = i on residues mod 5: digit 1 -> 1, 7 -> 2, 9 -> 4, 3 -> 3
PSI2={1:1,3:-1,7:-1,9:1}
R={1:2,9:2,3:0,7:0}               # number of square roots mod 5
DIG=(1,3,7,9)
def li_terms(L,g,K=5):
    """sum over the zeros rho = 1/2 + i g of li(x^rho) ~ x^rho/(rho L) * sum k!/(rho L)^k, without the factor sqrt(x)/L"""
    rho=0.5+1j*g; z=rho*L; s=np.ones_like(z); t=np.ones_like(z)
    for k in range(1,K+1): t=t*k/z; s=s+t
    return (np.exp(1j*g*L)/rho*s).sum()
def li_real(y):
    from mpmath import li
    return float(li(y))
def deviations(x):
    """predicted pi(x;10,a) - pi(x)/4 for a = 1,3,7,9 (up to a common constant)"""
    L=math.log(x); sx=math.sqrt(x)
    S1=li_terms(L,Z1)*sx/L                 # sum over all zeros of L(s,psi) of li(x^rho)
    S2=2*np.real(li_terms(L,Z2))*sx/L      # real character: zeros come in +- pairs
    sq=li_real(sx)                         # pi(sqrt x)
    out={}
    for a in DIG:
        osc=-(2*np.real(np.conj(PSI[a])*S1)+PSI2[a]*S2)/4
        out[a]=osc-R[a]*sq/8
    m=sum(out.values())/4
    return {a:out[a]-m for a in DIG}
if __name__=="__main__":
    rows=[(6263539,107350,107457,107432,107458),(45845791,691626,691618,691625,691419),(45853453,691733,691730,691729,691532),(646488749,8404882,8404863,8405723,8404864),
          (716407555481,6821352349,6821352348,6821338021,6821340492),(5140571155981,45524194118,45524206173,45524194117,45524209220),(5150660154191,45610372205,45610372204,45610365360,45610385683)]
    for x,*c in rows:
        mean=sum(c)/4; obs={a:c[i]-mean for i,a in enumerate(DIG)}; pr=deviations(x)
        sc=math.sqrt(x)/math.log(x)
        print(f"x = {x:>14d}  observed deviation from the mean (1,3,7,9): "+" ".join(f"{obs[a]:9.1f}" for a in DIG)+"  | formula: "+" ".join(f"{pr[a]:9.1f}" for a in DIG)+f"  | largest error {max(abs(obs[a]-pr[a]) for a in DIG):7.1f} = {max(abs(obs[a]-pr[a]) for a in DIG)/sc:.3f} sqrt(x)/ln x")
