"""Ronde 18, idee 8: Fermat-wiel in het kwadraatrooster (bekende techniek: Fermat-zeef met kwadraatresten).
Op de rechte y = x + m moeten x = b^2 en y = a^2 beide kwadraten zijn. Per modulus l: fractie van de x-restklassen waarvoor
x en x + m beide kwadraatresten (incl. 0) zijn, gegeven m mod l; gemiddeld over m mod l (m niet deelbaar door l).
Overlevingsfractie = product; vergelijking met prod (l+1)/(2l) en met meting op echte semipriemen."""
import math, random, time
t0 = time.time()
def primes(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(2, n + 1) if s[i]]
def frac_mod(l, m):
    qr = {(x * x) % l for x in range(l)}
    return sum(1 for x in range(l) if x in qr and (x + m) % l in qr) / l
out = ['Ronde 18, idee 8: Fermat-wiel / kwadraatresten-zeef op y = x + m (x = b^2, y = a^2). Bekende techniek (Fermat-zeef), hier gemeten.',
       f'{"modulus":>8} {"gem. fractie toegestane x (m mod l != 0)":>42} {"(l+1)/(2l)":>11} {"min":>6} {"max":>6}']
mods = [16] + [p for p in primes(50) if p > 2]
S_theorie = 1.0; S_formule = 1.0
per = {}
for l in mods:
    ms = [m for m in range(1, l) if (l == 16 and m % 2 == 1) or (l != 16 and m % l != 0)]
    fr = [frac_mod(l, m) for m in ms]
    gem = sum(fr) / len(fr); per[l] = gem
    f2 = (l + 1) / (2 * l) if l != 16 else float('nan')
    S_theorie *= gem
    if l != 16: S_formule *= f2
    out.append(f'{l:>8} {gem:>42.4f} {f2:>11.4f} {min(fr):>6.3f} {max(fr):>6.3f}')
S_juist = per[16] * math.prod((l + 1) / (4 * l) for l in mods if l != 16)
out.append(f'product over 16 en priemen 3..47: overlevingsfractie {S_theorie:.3e} (winstfactor {1/S_theorie:.3g}); de planformule prod (l+1)/(2l) geldt voor EEN kwadraatrest-eis en geeft {S_formule:.3e}; voor twee eisen (x en x+m) is de juiste gemiddelde fractie (l+1)/(4l): product {S_juist:.3e} = exact de gemeten waarde.')
# meting op echte semipriemen: voor 200 willekeurige m = p q (p,q < 1000), tel x in [0, 16*3*5*7*11*13) (= 240240) die alle toetsen mod 16,3,5,7,11,13 doorstaan
P = [p for p in primes(1000) if p > 2]
random.seed(18)
small = [16, 3, 5, 7, 11, 13]
M = 16 * 3 * 5 * 7 * 11 * 13
QR = {l: {(x * x) % l for x in range(l)} for l in small}
gem_meet = []
for _ in range(60):
    p, q = sorted(random.sample(P, 2)); m = p * q
    # per modulus fractie (CRT: product), exact
    f = 1.0
    for l in small: f *= sum(1 for x in range(l) if x in QR[l] and (x + m) % l in QR[l]) / l
    gem_meet.append(f)
theo_small = 1.0
for l in small: theo_small *= per[l]
out.append(f'meting op 60 echte semipriemen (moduli 16,3,5,7,11,13): gemiddelde overlevingsfractie {sum(gem_meet)/len(gem_meet):.4e} (spreiding {min(gem_meet):.2e} .. {max(gem_meet):.2e}); theorie {theo_small:.4e}; prod (l+1)/(2l) over 3..13 maal 16-factor: {per[16]*math.prod((l+1)/(2*l) for l in (3,5,7,11,13)):.4e}')
# puzzelrijen: hoeveel x = b^2-kandidaten blijven over op y = x + m tussen Fermat-start en ware a?
out.append('puzzelrijen: aantal a-kandidaten van ceil(sqrt m) t/m ware a, en hoeveel daarvan de zeef mod 16,3,5,7 doorstaan (de ware altijd):')
for m, p, q in [(15,3,5),(21,3,7),(39,3,13),(65,5,13),(91,7,13),(115,5,23),(209,11,19)]:
    a_true = (p+q)//2; lo = math.isqrt(m-1)+1
    ok = [a for a in range(lo, a_true+1) if all((a*a - m) % l in QR[l] for l in (16,3,5,7))]
    out.append(f'  m={m}: {a_true-lo+1} kandidaten, {len(ok)} door de zeef')
# toepassing RSA-100
d = 10 ** 46.16
S_all = S_theorie
out.append(f'RSA-100: d = 10^46.16 hyperboolstappen; met zeef over 16 en priemen tot 47 blijft 1 op {1/S_all:.0f} kandidaten over: 10^{math.log10(d*S_all):.2f} toetsen (elk toetsen is dan een kwadraattest op een getal van 100 cijfers).')
# hoe groeit de winst met meer priemen? product (l+1)/(2l) tot L
out.append('Wiel met periode W = 16*prod(l): kosten ~ S*d (doorlopen) + S*W (wielresiduen vooraf berekenen); optimaal bij W ~ d, daarna helpt een extra priem niet meer.')
for L in (13, 23, 50, 100, 110, 150):
    pl = [l for l in primes(L) if l > 2]
    ls = sum(math.log10((l + 1) / (4 * l)) for l in pl) + math.log10(per[16])
    lW = math.log10(16) + sum(math.log10(l) for l in pl)
    out.append(f'  zeef tot {L} ({len(pl)} oneven priemen): overleving 10^{ls:.1f}, wielperiode W = 10^{lW:.1f}, wielresiduen S*W = 10^{ls+lW:.1f}, RSA-100 resterend S*d = 10^{46.16+ls:.1f} toetsen' + ('  <- W > d: niet meer zinvol' if lW > 46.16 else ''))
out.append('Conclusie: het theoretische optimum (W ~ d, priemen tot ~110) wint ~10^17 en laat 10^29 toetsen over; praktisch (W <= 10^9, priemen tot 23) wint ~10^6 en laat 10^40 over. De zeef verandert de exponent niet.')
out.append(f'rekentijd {time.time()-t0:.1f} s')
open('results/r18_08.txt', 'w').write('\n'.join(out)); print('\n'.join(out))
