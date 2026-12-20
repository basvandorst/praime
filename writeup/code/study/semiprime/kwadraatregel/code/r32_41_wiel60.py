"""32-41 Wiel mod 60 van 2^p - 1. Zestien taartsegmenten (klassen c = p mod 60, gcd(c,60) = 1). Elk segment is radiaal
opgedeeld: van binnen (straal 0,25) naar buiten eerst het aandeel exponenten p waarvoor 2kp+1 | 2^p-1 met k = 1, 2, 3, ...
(k-kleur, k > 8 grijs), de buitenste lichtblauwe schil = aandeel ZONDER factor 2kp+1 voor k <= 200. Rode veelhoek = dat
aandeel per klasse; zwarte stippen = Mersenne-exponenten <= 10^4 op hun klasse (straal ~ log p).
Theorie: Euler/Fermat (q | 2^p-1 => q = 2kp+1, q = +-1 mod 8), Wagstaff 1983 (a = 2 of 6 naar p mod 4); verfijning mod 60 eigen (praime FINDINGS:210)."""
import sys, math, time
sys.path.insert(0, "code"); import r31_common as C; import r31_paneel
T0 = time.time()
LIM = 500000; KMAX = 200
z = bytearray([1]) * (LIM + 1); z[0] = z[1] = 0
for i in range(2, int(LIM ** .5) + 1):
    if z[i]: z[i*i::i] = bytearray(len(range(i*i, LIM + 1, i)))
P = [p for p in range(7, LIM + 1) if z[p]]
KL = [c for c in range(60) if math.gcd(c, 60) == 1]
tel = {c: [0] * (KMAX + 2) for c in KL}          # index k = eerste k met 2kp+1 | 2^p-1; KMAX+1 = geen
for p in P:
    c = p % 60; eerste = KMAX + 1
    for k in range(1, KMAX + 1):
        q = 2 * k * p + 1
        if (q & 7) in (1, 7) and pow(2, p, q) == 1: eerste = k; break
    tel[c][eerste] += 1
aandeel = {c: tel[c][KMAX + 1] / sum(tel[c]) for c in KL}
best = max(KL, key=aandeel.get); slecht = min(KL, key=aandeel.get)
print('p tot', LIM, ':', len(P), 'priemen >= 7; aandeel zonder factor 2kp+1 (k<=200) per klasse mod 60:')
for c in KL: print(f'  c={c:2d}: {100*aandeel[c]:5.1f} %  eerste k die voorkomt: {next(k for k in range(1, KMAX+2) if tel[c][k])}')
print(f'beste klasse {best} ({100*aandeel[best]:.1f} %), slechtste {slecht} ({100*aandeel[slecht]:.1f} %); praime: 49 (82.3) en 11 (53.8)')
mod12 = {r: 0 for r in (1, 5, 7, 11)}; n12 = dict(mod12)
for c in KL: mod12[c % 12] += tel[c][KMAX + 1]; n12[c % 12] += sum(tel[c])
print('mod 12:', {r: round(100 * mod12[r] / n12[r], 1) for r in mod12}, ' praime: 7:77.4 1:75.7 5:72.6 11:61.2')
MERS = [7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203, 2281, 3217, 4253, 4423, 9689, 9941]
mers_kl = {}
for e in MERS: mers_kl[e % 60] = mers_kl.get(e % 60, 0) + 1
print('Mersenne-exponenten 7..10^4 per klasse:', mers_kl, ' (in klasse 49:', mers_kl.get(49, 0), ', in 11:', mers_kl.get(11, 0), ')')
KKL = [(214, 39, 40), (255, 127, 14), (188, 189, 34), (44, 160, 44), (31, 119, 180), (148, 103, 189), (140, 86, 75), (227, 119, 194)]
GEEN = (205, 215, 235); R0 = 0.25; R1 = 1.0; HW = 0.78 * math.pi / 60
def hoek(c): return math.pi / 2 - 2 * math.pi * c / 60
cum = {}
for c in KL:
    tot = sum(tel[c]); s = 0.0; lst = []
    for k in range(1, KMAX + 2):
        if tel[c][k]: s += tel[c][k] / tot; lst.append((s, k))
    cum[c] = lst
def kleur_k(k): return GEEN if k > KMAX else (KKL[k - 1] if k <= 8 else (120 + min(k, 40) * 2, 120 + min(k, 40) * 2, 120 + min(k, 40) * 2))
def teken(v, r):
    fijn = v.x1 - v.x0 < 2.0
    img = v.img; W, H = v.W, v.H
    for Y in range(H):
        y = v.y1 - Y / v.sy
        for X in range(W):
            x = v.x0 + X / v.sx; rr = math.hypot(x, y)
            if rr < R0 or rr > R1: continue
            a = math.atan2(y, x)
            c = round((math.pi / 2 - a) / (2 * math.pi) * 60) % 60
            if c not in cum: continue
            da = (a - hoek(c) + math.pi) % (2 * math.pi) - math.pi
            if abs(da) > HW: continue
            f = (rr - R0) / (R1 - R0)
            for s, k in cum[c]:
                if f <= s: img.put(X, Y, kleur_k(k)); break
    for c in KL:
        a = hoek(c); ca, sa = math.cos(a), math.sin(a)
        v.tekst(1.08 * ca - 0.03, 1.08 * sa + 0.03, str(c), C.ZWART, 3 if not fijn else 4)
        if fijn:
            v.tekst(1.08 * ca - 0.03, 1.08 * sa - 0.02, f'{100*aandeel[c]:.1f}', (200, 40, 40), 2)
            prev = 0.0
            for s, k in cum[c]:
                if k <= 12 and s - prev > 0.02:
                    m = R0 + (R1 - R0) * (prev + s) / 2
                    v.tekst(m * ca - 0.012, m * sa + 0.012, str(k), C.ZWART if k > 2 else C.WIT, 2)
                prev = s
    pts = [((R0 + (R1 - R0) * aandeel[c]) * math.cos(hoek(c)), (R0 + (R1 - R0) * aandeel[c]) * math.sin(hoek(c))) for c in KL]
    for i in range(len(pts)): v.lijn(*pts[i], *pts[(i + 1) % len(pts)], (200, 40, 40))
    for i in range(len(pts)): v.lijn(pts[i][0] + .003, pts[i][1], pts[(i + 1) % len(pts)][0] + .003, pts[(i + 1) % len(pts)][1], (200, 40, 40))
    for e in MERS:
        rr = R0 + (R1 - R0) * math.log(e) / math.log(10 ** 4); a = hoek(e % 60)
        # meerdere exponenten in een klasse: iets dwars verschuiven
        j = MERS.index(e); d = 0.012 * ((j % 3) - 1) if mers_kl[e % 60] > 1 else 0
        x, y = rr * math.cos(a) - d * math.sin(a), rr * math.sin(a) + d * math.cos(a)
        v.stip(x, y, r * 2.4, C.WIT); v.stip(x, y, r * 1.5, C.ZWART)
        if fijn: v.tekst(x + 0.03, y + 0.01, str(e), C.ZWART, 2)
C.tweeluik('3241_wiel60', teken, (-1.2, 1.2, -1.2, 1.2), (-0.75, 0.75, -0.35, 1.15), r_uit=1.3, r_in=2.0)
print('klaar', round(time.time() - T0, 1), 's')
