import re, math, sys
for path in sys.argv[1:]:
    for line in open(path):
        if not line.startswith('L '):
            continue
        v = [float(x) for x in re.findall(r'[-+]?\d+\.?\d*(?:e[-+]?\d+)?', line)]
        L, P, smp, sqp, SZ, smz, sqz, I, smi, sqi, FR, smf, sqf, a1, a2, a3, a4 = v
        predA = P * smz / SZ; zA = (smp - predA) / math.sqrt(sqp)
        predC = I * smf / FR; zC = (smi - predC) / math.sqrt(sqi)
        print('L %d  sum muF over primes %d pred %.0f z %+.2f | sum muZ over irr %d pred %.0f z %+.2f | cross all %d (%+.2f sd) oddW %d (%+.2f sd)' % (L, smp, predA, zA, smi, predC, zC, a1, a1 / math.sqrt(a2), a3, a3 / math.sqrt(a4)))
