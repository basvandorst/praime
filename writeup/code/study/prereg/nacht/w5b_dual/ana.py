import sys, math, glob, re

def load(path):
    d = {'W': {}, 'HIST': {}, 'HW': {}, 'HFW': {}, 'G': [], 'Q': [], 'SQG': {}, 'TWIN': {}, 'PAIR': {}}
    for line in open(path):
        a = line.split()
        t = a[0]
        if t == 'L':
            d['L'] = int(a[1]); d['MODE'] = int(a[5])
        elif t == 'TOT':
            d['S_odd'], d['P'], d['I'], d['D'], d['Cand'] = [int(a[i]) for i in (2, 4, 6, 8, 10)]
        elif t == 'W':
            d['W'][int(a[1])] = [int(x) for x in a[2:6]]
        elif t == 'HIST':
            d['HIST'][int(a[1])] = [float(x) for x in a[2:]]
        elif t == 'HF':
            d['HF'] = [0] + [int(x) for x in a[1:]]
        elif t == 'HW':
            d['HW'][(int(a[1]), int(a[2]))] = [float(x) for x in a[3:]]
        elif t == 'HFW':
            d['HFW'][int(a[1])] = [0] + [int(x) for x in a[2:]]
        elif t == 'G':
            d['G'].append((int(a[2]), int(a[3]), int(a[5]), int(a[7])))
        elif t == 'Q':
            d['Q'].append((int(a[2]), int(a[4]), int(a[6])))
        elif t == 'SQG':
            d['SQG'][int(a[1])] = [int(x) for x in a[2:]]
        elif t == 'TWIN':
            d['TWIN'][int(a[1])] = dict(zip(a[2::2], [int(x) for x in a[3::2]]))
        elif t == 'PAL':
            d['PAL'] = [int(a[i]) for i in (2, 4, 6, 8)]
        elif t == 'PAIR':
            q, g, r, s = int(a[1]), int(a[2]), int(a[3]), int(a[4])
            d['PAIR'].setdefault((q, g), {})[(r, s)] = [int(x) for x in a[5:9]]
    return d

QS = []
p = 3
while len(QS) < 30:
    if all(p % x for x in range(3, int(p ** 0.5) + 1, 2)):
        QS.append(p)
    p += 2

def rloc(d, zj, fb):
    S = 2 * d['S_odd']
    H = d['HIST']
    SZ = sum(H[z][0] for z in range(zj + 1, 31))
    SF = sum(d['HF'][f] for f in range(fb + 1, 9))
    SB = sum(H[z][f] for z in range(zj + 1, 31) for f in range(fb + 1, 9))
    return S * SB / (SZ * SF)

def rmeas(d, I=None):
    I = I if I is not None else d['I']
    return 2 * d['S_odd'] * d['D'] / (d['P'] * I)

def moebius_I(k):
    def mu(n):
        r, m, p = 1, n, 2
        while p * p <= m:
            if m % p == 0:
                m //= p
                if m % p == 0:
                    return 0
                r = -r
            p += 1
        return -r if m > 1 else r
    return sum(mu(k // e) * 2 ** e for e in range(1, k + 1) if k % e == 0) // k

if __name__ == '__main__':
    files = sorted(glob.glob(sys.argv[1]), key=lambda x: int(re.findall(r'_(\d+)\.txt', x)[0]))
    print('L      D        R_meas   sig    R2     R3     R7     R31    R127   z127   (fb=7)')
    for f in files:
        d = load(f)
        if 'D' not in d or d['L'] < 12:
            continue
        I = d['I'] if d['MODE'] == 0 else moebius_I(d['L'] - 1)
        rm = rmeas(d, I)
        sig = rm / math.sqrt(d['D'])
        r = [rloc(d, -1, 1), rloc(d, 0, 7), rloc(d, 2, 7), rloc(d, 10, 7), rloc(d, 29, 7)]
        print('%2d %9d  %.5f %.5f ' % (d['L'], d['D'], rm, sig) + ' '.join('%.4f' % x for x in r) + '  %+.2f' % ((rm - r[-1]) / sig))
