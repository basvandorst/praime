# Does the transpose ever contract on the band? Dual length = range of f over the piece.
import json
out=[]
for Yv in (10**10,10**12):
    for e in (0.40,0.45,0.50,0.55):
        x0=int(Yv**e); l=max(2,int((x0**4/Yv)**(1/3.)))
        a,qq=Yv,x0**3; b=-Yv*x0; c=Yv*x0*x0
        f=lambda t:(a*t*t+b*t+c)/qq
        V=abs(f(l-1)-f(0))                      # range of the quadratic piece
        beta=Yv/x0**2; alph=Yv/x0**3
        out.append(dict(Y=f"{Yv:.0e}",expo=e,x0=x0,l=l,
                        range_over_l=round(V/l,4), beta=round(beta,4),
                        beta_plus_alpha_l=round(beta+alph*l,4),
                        contracts=bool(V<l)))
print(json.dumps(out,indent=1))
json.dump(out,open('band.json','w'),indent=1)
