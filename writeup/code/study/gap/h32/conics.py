# Hull vertex counts for three conic regions vs y^(1/3) and vs the affine perimeter int g''^(1/3).
import numpy as np, math, sys
def lower_hull(xs, ys):
    # monotone chain lower hull of points sorted by x (xs increasing, integer)
    H=[]
    for x,y in zip(xs,ys):
        while len(H)>=2:
            (x1,y1),(x2,y2)=H[-2],H[-1]
            # cross of (p2-p1) x (p-p1) ; keep strictly convex (remove collinear too)
            if (x2-x1)*(y-y1)-(y2-y1)*(x-x1) <= 0: H.pop()
            else: break
        H.append((x,y))
    return len(H)
def isqrt_ceil(v):
    r=math.isqrt(v); return r if r*r==v else r+1
def hyperbola(y):
    z=int(y**0.41); A=math.isqrt(y)
    a=np.arange(z+1,A+1,dtype=np.int64)
    b=-( (-y)//a )  # ceil(y/a)
    V=lower_hull(a.tolist(),b.tolist())
    # affine perimeter: int_z^A (2y/a^3)^(1/3) da = (2y)^(1/3) ln(A/z)
    return V,(2*y)**(1/3)*math.log(A/z)
def circle(y):
    A=math.isqrt(y)
    a=np.arange(0,A+1,dtype=np.int64)
    b=np.array([math.isqrt(int(y-int(t)*int(t))) for t in a],dtype=np.int64)
    # upper hull of points inside: use lower hull of negated
    V=lower_hull(a.tolist(),(-b).tolist())
    # affine perimeter of quarter circle radius sqrt(y): kappa^(1/3)*length = y^(-1/6)*(pi/2)sqrt(y)= (pi/2) y^(1/3)
    return V,(math.pi/2)*y**(1/3)
def pell(y):
    B=math.isqrt(y)
    b=np.arange(0,B+1,dtype=np.int64)
    a=np.array([isqrt_ceil(y+2*int(t)*int(t)) for t in b],dtype=np.int64)
    V=lower_hull(b.tolist(),a.tolist())
    # g(b)=sqrt(y+2b^2), g''=2y/(y+2b^2)^(3/2); int g''^(1/3) db numerically
    bb=np.linspace(0,B,200001); g2=2*y/(y+2*bb**2)**1.5
    P=np.trapezoid(g2**(1/3),bb)
    return V,P
for y in [10**6,10**8,10**10]:
    for name,f in [("hyperbola band",hyperbola),("quarter circle",circle),("pell a^2-2b^2",pell)]:
        V,P=f(y)
        print(f"y={y:.0e} {name:16s} vertices={V:7d}  V/y^(1/3)={V/y**(1/3):6.3f}  affper={P:9.1f}  V/affper={V/P:6.3f}")
