import json
import math
import cmath
from lfun import characters, primitive_data
from predict import match_primitive, li

prims = primitive_data(60)
lowz = json.load(open('c4_zeros.json'))
XS = [round(10 ** (6 + k / 100)) for k in range(601)]


def g(z):
    return 1 + 1 / z + 2 / z ** 2


def predictions(d):
    co = [r for r in range(d) if math.gcd(r, d) == 1]
    phi = len(co)
    rs = [0.0] * phi
    zz = [0j] * phi
    cbar = sum(math.log(x) * li(math.sqrt(x)) / (2 * math.sqrt(x)) for x in XS) / len(XS)
    for row in characters(d):
        if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
            continue
        p = match_primitive(row, d, prims)
        if p['real']:
            for i, r in enumerate(co):
                rs[i] -= row[r].real * cbar / phi
        avg = 0j
        for gam in lowz.get(f"{p['q']}_{p['idx']}", []):
            rho = 0.5 + 1j * gam
            avg += sum(cmath.exp(1j * gam * math.log(x)) * g(rho * math.log(x)) / rho for x in XS) / len(XS)
        for i, r in enumerate(co):
            zz[i] -= row[r].conjugate() * avg / phi
    return co, rs, [a + b.real for a, b in zip(rs, zz)], max(abs(b.imag) for b in zz)


def low_moduli(th=0.15):
    out = []
    for d in range(3, 61):
        for row in characters(d):
            if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
                continue
            p = match_primitive(row, d, prims)
            if any(abs(z) < th for z in lowz.get(f"{p['q']}_{p['idx']}", [])):
                out.append(d)
                break
    return out


if __name__ == '__main__':
    print('moduli with a character zero |gamma| < 0.15:', low_moduli())
    co, rs, zp, im = predictions(53)
    print('d=53 RS-only bias', [round(v, 3) for v in rs][:8], 'with near-central zeros', [round(v, 3) for v in zp][:8], 'imag residue', im)
