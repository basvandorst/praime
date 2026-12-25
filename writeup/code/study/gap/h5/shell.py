# Shell points (a<b, ab in W) after a prime p, split by a<=z / a>z / a>z with n z-rough; z = x^(5/12), h = round(ln x).
import random, math, json
from sympy import nextprime, divisors, factorint
random.seed(7); out = {}
for x in (1e8, 1e9, 1e10):
    x = int(x); z = int(round(x**(5/12))); h = int(round(math.log(x))); u = math.log(x)/math.log(z)
    tot = small = large = rough = roughn = 0; K = 300
    for _ in range(K):
        p = nextprime(random.randint(x, 2*x))
        for n in range(p+1, p+h+1):
            f = factorint(n); isrough = min(f) > z
            if isrough and len(f) > 1 or (isrough and sum(f.values()) > 1): roughn += 1
            for a in divisors(n):
                if a*a < n:
                    tot += 1
                    if a <= z: small += 1
                    else:
                        large += 1
                        if isrough: rough += 1
    om = (1 + math.log(u-1))/u  # Buchstab omega(u), 2<=u<=3
    pred = dict(total=h*math.log(x)/2, small=h*math.log(z), large=h*(math.log(x)/2-math.log(z)),
                rough=h*(u*om-1)/math.log(x), frac_small=2*math.log(z)/math.log(x))
    meas = dict(total=tot/K, small=small/K, large=large/K, rough=rough/K, rough_composites=roughn/K, frac_small=small/tot)
    out[str(x)] = dict(z=z, h=h, u=u, windows=K, predicted=pred, measured=meas)
    print("x=%g z=%d h=%d  per window: total %.2f (pred %.2f) a<=z %.2f (pred %.2f) a>z %.2f (pred %.2f) rough %.3f (pred %.3f) rough composites %.3f; fraction a<=z %.3f (pred %.3f)" %
          (x, z, h, meas['total'], pred['total'], meas['small'], pred['small'], meas['large'], pred['large'], meas['rough'], pred['rough'], meas['rough_composites'], meas['frac_small'], pred['frac_small']))
json.dump(out, open('shell.json','w'), indent=1)
