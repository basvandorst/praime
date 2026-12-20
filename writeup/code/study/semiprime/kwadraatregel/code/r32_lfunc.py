"""Hulpmodule ronde 32, agent D: zeef (bytearray), von Mangoldt, Hurwitz-zeta via Euler–Maclaurin,
complexe log-gamma (Stirling), Dirichlet-karakters en Gauss-sommen. Zuivere Python."""
import math, cmath
GAMMA = 0.5772156649015329
def zeef(N):
    """bytearray z met z[n] = 1 als n priem (n <= N)."""
    z = bytearray([1]) * (N + 1); z[0] = z[1] = 0
    for i in range(2, int(N ** 0.5) + 1):
        if z[i]: z[i * i::i] = bytearray(len(range(i * i, N + 1, i)))
    return z
def mangoldt(N, z=None):
    """Lijst Lam[n] = Λ(n) voor n <= N."""
    if z is None: z = zeef(N)
    Lam = [0.0] * (N + 1)
    for p in range(2, N + 1):
        if z[p]:
            lp = math.log(p); q = p
            while q <= N: Lam[q] = lp; q *= p
    return Lam
def T_triv(y):
    """T(y) = Σ_k y^{-2k}/(2k(2k+1)) (triviale nulpunten van zeta), y >= 1."""
    if y < 1.0000001: return 1 - math.log(2)
    s = 0.0; u = 1.0 / (y * y); t = u; k = 1
    while k < 400:
        d = t / (2 * k * (2 * k + 1)); s += d
        if d < 1e-17: break
        t *= u; k += 1
    return s
def T_odd(y):
    """T_odd(y) = Σ_{n oneven} y^{-n}/(n(n+1)) (triviale nulpunten van een oneven L-functie)."""
    if y < 1.0000001: return math.log(2)
    s = 0.0; u = 1.0 / y; t = u; n = 1
    while n < 800:
        d = t / (n * (n + 1)); s += d
        if d < 1e-17: break
        t *= u * u; n += 2
    return s
# Bernoulli-getallen B_2k, k = 1..8
B2K = [1 / 6, -1 / 30, 1 / 42, -1 / 30, 5 / 66, -691 / 2730, 7 / 6, -3617 / 510]
def hurwitz(s, a, N=24, K=6):
    """ζ(s, a) = Σ_{n>=0} (n+a)^{-s} via Euler–Maclaurin met N directe termen en Bernoulli-correcties tot B_{2K}.
    Goed tot ~1e-9 voor |Im s| <= 40, 0 < a <= 1."""
    tot = 0j
    for n in range(N): tot += (n + a) ** (-s)
    M = N + a
    tot += M ** (1 - s) / (s - 1) + 0.5 * M ** (-s)
    fac = 1.0; prod = s; Mp = M ** (-s - 1)
    for k in range(1, K + 1):
        # term B_2k/(2k)! * s(s+1)...(s+2k-2) * M^{-s-2k+1}
        fac *= (2 * k - 1) * (2 * k)
        tot += B2K[k - 1] / fac * prod * Mp
        prod *= (s + 2 * k - 1) * (s + 2 * k); Mp /= (M * M)
    return tot
def lgamma_c(z):
    """log Γ(z) voor complexe z (Stirling na verschuiving naar Re z >= 12); hoofdtak-continu langs de verschuiving."""
    shift = 0j; n = 0
    while z.real < 12:
        shift += cmath.log(z); z += 1; n += 1
    # Stirling
    s = (z - 0.5) * cmath.log(z) - z + 0.5 * math.log(2 * math.pi)
    zi = 1 / z; z2 = zi * zi
    coef = [1 / 12, -1 / 360, 1 / 1260, -1 / 1680, 1 / 1188, -691 / 360360, 1 / 156]
    t = zi
    for c in coef: s += c * t; t *= z2
    return s - shift
def eenheidsgroep(q):
    """Generatoren van (Z/q)^* via CRT: lijst van (modulus p^k, generator g, orde) per priemmachtdeler; voor 2^k (k>=3) twee generatoren."""
    comps = []; m = q; p = 2
    while m > 1:
        if m % p == 0:
            pk = 1
            while m % p == 0: m //= p; pk *= p
            comps.append((p, pk))
        p += 1
    gens = []
    for p, pk in comps:
        if p == 2:
            if pk == 2: continue
            if pk == 4: gens.append((pk, 3, 2)); continue
            gens.append((pk, pk - 1, 2)); gens.append((pk, 5, pk // 4))
        else:
            phi = pk - pk // p
            # primitieve wortel mod p^k
            fac = []; m2 = phi; r = 2
            while r * r <= m2:
                if m2 % r == 0:
                    fac.append(r)
                    while m2 % r == 0: m2 //= r
                r += 1
            if m2 > 1: fac.append(m2)
            for g in range(2, pk):
                if math.gcd(g, pk) == 1 and all(pow(g, phi // f, pk) != 1 for f in fac): break
            gens.append((pk, g, phi))
    return gens
def karakters(q):
    """Alle Dirichlet-karakters mod q als lijst van (waarden[0..q-1] complex, is_primitief, is_even, label).
    Karakter = keuze van exponent e_j per generator (0 <= e_j < orde_j)."""
    gens = eenheidsgroep(q)
    # discrete log van elke a coprime met q t.o.v. de generatoren (per component)
    # bouw voor elke generator-exponentvector ks het groepselement x mod q.
    # Meerdere generatoren kunnen dezelfde modulus pk delen (bijv. 2^k>=8 met -1 en 5);
    # die worden eerst mod pk vermenigvuldigd, daarna CRT over de verschillende pk.
    import itertools
    orders = [o for (_, _, o) in gens]
    elem = {}
    for ks in itertools.product(*[range(o) for o in orders]):
        res = {}  # pk -> residu mod pk
        for (pk, g, o), k in zip(gens, ks):
            res[pk] = (res.get(pk, 1) * pow(g, k, pk)) % pk
        x = 1  # CRT over de distinct moduli pk (paarsgewijs coprime)
        for pk, val in res.items():
            x = _crt(x, q, val, pk)
        elem.setdefault(x % q, ks)
    out = []
    for es in itertools.product(*[range(o) for o in orders]):
        chi = [0j] * q
        for a in range(1, q + 1):
            if math.gcd(a, q) != 1: continue
            ks = elem[a % q]
            ph = sum(e * k / o for e, k, o in zip(es, ks, orders))
            chi[a % q] = cmath.exp(2j * math.pi * ph)
        even = abs(chi[(q - 1) % q] - 1) < 1e-9 if q > 1 else True
        prim = _primitief(chi, q)
        out.append((chi, prim, even, es))
    return out
def _crt(x, q, val, pk):
    """Los y ≡ x (mod q/pk-deel ... ) op: pas x aan zodat y ≡ val mod pk en y ≡ x mod (q/pk), waarbij x al gegeven mod q."""
    m = q // pk
    # zoek y = x + t*m met y ≡ val mod pk
    inv = pow(m % pk, -1, pk) if pk > 1 else 0
    t = ((val - x) * inv) % pk
    return (x + t * m) % q
def _primitief(chi, q):
    for d in range(1, q):
        if q % d == 0:
            # chi geïnduceerd door karakter mod d ⇔ chi(a) = 1 voor alle a ≡ 1 mod d met gcd(a,q)=1
            if all(abs(chi[a] - 1) < 1e-9 for a in range(1, q + 1) if a % d == 1 % d and math.gcd(a, q) == 1):
                return False
    return True
def gauss_som(chi, q):
    return sum(chi[a] * cmath.exp(2j * math.pi * a / q) for a in range(1, q + 1) if abs(chi[a % q]) > 0.5)
def L_chi(s, chi, q, N=24, K=6):
    """L(s, χ) = q^{-s} Σ_a χ(a) ζ(s, a/q)."""
    return q ** (-s) * sum(chi[a] * hurwitz(s, a / q, N, K) for a in range(1, q + 1) if abs(chi[a % q]) > 0.5)
def Z_chi_maker(chi, q, N=24, K=6):
    """Reële Hardy-achtige functie Z_χ(t) = ε^{-1/2} (q/π)^{s/2} Γ((s+a)/2) L(s,χ), s = ½+it; voorberekende Hurwitz-waarden per t mogelijk via hw."""
    a = 0 if abs(chi[(q - 1) % q] - 1) < 1e-9 else 1
    eps = gauss_som(chi, q) / ((1j) ** a * math.sqrt(q))
    fase = cmath.exp(-0.5j * cmath.phase(eps))
    def Z(t, hw=None):
        s = 0.5 + 1j * t
        L = q ** (-s) * (sum(chi[b] * hw[b] for b in range(1, q + 1) if abs(chi[b % q]) > 0.5) if hw is not None else
                          sum(chi[b] * hurwitz(s, b / q, N, K) for b in range(1, q + 1) if abs(chi[b % q]) > 0.5))
        g = cmath.exp(lgamma_c((s + a) / 2)) * (q / math.pi) ** (s / 2)
        return (fase * g * L).real, (fase * g * L).imag
    return Z, a, eps
if __name__ == '__main__':
    import time
    t = time.time(); z = zeef(10 ** 6); print('zeef 1e6', round(time.time() - t, 2), sum(z))
    # Hurwitz-check: ζ(2,1) = π²/6, ζ(s,1/2) = (2^s - 1) ζ(s)
    print(hurwitz(2 + 0j, 1.0), math.pi ** 2 / 6)
    print(hurwitz(0.5 + 30j, 0.5, 24, 6), (2 ** (0.5 + 30j) - 1) * hurwitz(0.5 + 30j, 1.0, 24, 6))
    print(hurwitz(0.5 + 30j, 0.5, 60, 8))
    print('lgamma', lgamma_c(0.5 + 3j), cmath.log(math.gamma(4.5)), lgamma_c(4.5 + 0j))
    for q in (3, 4, 5, 7, 8, 12, 16):
        ks = karakters(q); print(q, len(ks), 'prim', sum(k[1] for k in ks), 'even prim', sum(k[1] and k[2] for k in ks))
    # Z_chi4 nulpunt test: eerste nulpunt L(s,χ₋₄) bij t = 6.0209489
    ks = karakters(4); chi = [k for k in ks if k[1]][0][0]
    Z, a, eps = Z_chi_maker(chi, 4); print('eps', eps, 'a', a)
    for t in (5.9, 6.0, 6.02, 6.03, 6.1): print(t, Z(t))
    ks = karakters(3); chi = [k for k in ks if k[1]][0][0]; Z, a, eps = Z_chi_maker(chi, 3)
    for t in (7.9, 8.0, 8.04, 8.1): print(t, Z(t))
