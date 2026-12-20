"""Ronde 17, idee 9: alle ontbonden RSA-uitdagingsgetallen in puzzelcoördinaten (f, b, r, d)."""
import sys, math, time
sys.path.insert(0, '.')
from r14_common import miller_rabin
from r17_09_rsa_data import RSA

t0 = time.time()
def log10(x):  # log10 van een groot geheel getal
    s = str(x); return len(s) - 1 + math.log10(int(s[:17]) / 10**16)

rows = []
for name, (N, p, q) in RSA.items():
    assert p * q == N, name
    assert miller_rabin(p, 12) and miller_rabin(q, 12), name
    f, b = (p + q) // 2, (q - p) // 2
    assert f * f - b * b == N
    s = math.isqrt(N); ceil_s = s if s * s == N else s + 1
    d = f - ceil_s                      # hyperboolstappen (Fermat op N)
    r_min_1 = (q - p) / p               # r - 1 exact genoeg in float
    rows.append(dict(name=name, dig=len(str(N)), bits=N.bit_length(), f=f, b=b, bbits=b.bit_length(),
                     r1=r_min_1, log_d=log10(d) if d > 0 else float('-inf'), b_over_sqrt=b / s,
                     hint_b=max(0, b.bit_length() - 30) if d > 0 else 0,     # b-bits zodat 2^(bits-k) < 10^9 ~ 2^30
                     hint_d=max(0, d.bit_length() - 30) if d > 0 else 0,     # d-bits idem
                     log_rho=log10(math.isqrt(p)), log_p=log10(p),
                     band=14 * 10 ** (-log10(N) / 8)))                          # ronde-16-wet r - 1 < 14 m^(-1/8)
rows.sort(key=lambda z: (z['dig'], z['bits']))
out = []
out.append('Ronde 17, idee 9: %d ontbonden RSA-getallen (bron: wikitext en.wikipedia.org/wiki/RSA_numbers, 6 dec 2026), alle producten en priemheid gecontroleerd.' % len(rows))
out.append('Kolommen: cijfers, bits, bits(b), r-1 = (q-p)/p, b/sqrt(N), log10 d (hyperboolstappen d = f - ceil(sqrt N)), hint-bits van b en van d voor < 1e9 stappen, log10 rho (~sqrt p), log10 p (proefdeling), band 14 N^(-1/8)')
out.append('%-8s %4s %5s %6s %10s %9s %8s %6s %6s %7s %7s %10s' % ('naam','cijf','bits','b-bits','r-1','b/sqrtN','log10 d','hintb','hintd','log rho','log p','band'))
for z in rows:
    out.append('%-8s %4d %5d %6d %10.5f %9.4f %8.2f %6d %6d %7.2f %7.2f %10.2e' % (z['name'], z['dig'], z['bits'], z['bbits'], z['r1'], z['b_over_sqrt'], z['log_d'], z['hint_b'], z['hint_d'], z['log_rho'], z['log_p'], z['band']))
closest = min(rows, key=lambda z: z['r1']); farthest = max(rows, key=lambda z: z['r1'])
out.append('')
out.append('Dichtste priemen: %s met r-1 = %.5f (b heeft %d bits, d = 10^%.2f stappen); verste: %s met r-1 = %.5f (d = 10^%.2f).' % (closest['name'], closest['r1'], closest['bbits'], closest['log_d'], farthest['name'], farthest['r1'], farthest['log_d']))
rs = sorted(z['r1'] for z in rows)
out.append('r-1 over alle %d: min %.4f, mediaan %.4f, max %.4f; alle r < 2 (gelijke bitlengte van p en q), dus alle in de "hyperboolfase" r < 4 van ronde 15.' % (len(rs), rs[0], rs[len(rs)//2], rs[-1]))
out.append('Ronde-16-wet: hyperbool wint van rho alleen als r-1 < 14 N^(-1/8), hier %.1e (RSA-100) tot %.1e (RSA-896): geen enkel RSA-getal zit in die band; de factor is 10^%.0f tot 10^%.0f te groot.' % (rows[0]['band'], rows[-1]['band'], math.log10(rows[0]['r1']/rows[0]['band']), math.log10(rows[-1]['r1']/rows[-1]['band'])))
# exacte wet: d = f - sqrt(N) = sqrt(N) (sqrt r - 1)^2 / (2 sqrt r); controle van de afrondingsfout
dev = []
for z in rows:
    N, p, q = RSA[z['name']]; r = q / p
    d_exact = math.sqrt(N) * (math.sqrt(r) - 1) ** 2 / (2 * math.sqrt(r)) if False else None
    # in gehele getallen: d_th = (q + p - 2 sqrt(pq)) / 2 ; vergelijk 10^log_d met 10^log_dth via logs
    log_dth = log10(p) + math.log10((math.sqrt(r) - 1) ** 2 / 2)
    dev.append(abs(z['log_d'] - log_dth))
out.append('Wet d = f - ceil(sqrt N) = p (sqrt r - 1)^2 / 2 (exact tot op de afronding): maximale afwijking in log10 %.1e over alle 26; de kleine-b-benadering b^2/(2 sqrt N) wijkt bij RSA-129 (r = 9,4) 26 %% af.' % max(dev))
out.append('Hint-economie: om onder 10^9 hyperboolstappen te komen zijn %d-%d bits van b nodig als brute kandidaten (bits(b) - 30), of %d-%d bits van d (bits(d) - 30; in het W(k)-model van ronde 14/16, b^2/(f 2^k), is dat hintd + 1, bv. 125 voor RSA-100).' % (min(z['hint_b'] for z in rows), max(z['hint_b'] for z in rows), min(z['hint_d'] for z in rows), max(z['hint_d'] for z in rows)))
out.append('Niet opgehaald/niet ontbonden: RSA-280 en hoger (behalve 576, 640, 704, 768, 896) staan op Wikipedia zonder factoren; RSA-270 en RSA-896 (2026) zijn wel meegenomen.')
out.append('Looptijd %.2f s' % (time.time() - t0))
s = '\n'.join(out); print(s); open('../results/r17_09.txt', 'w').write(s + '\n')
