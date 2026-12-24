from kern_direct import kodd_direct, G0; from kern_m import build; K = build(4)
print('G0 = %.5f' % G0)
for J in (0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0):
    print('J = %4.1f: pairs direct %+.4f (kern_m %+.4f) | p0=3 direct %+.4f (exact: 0.202@0.5, 0.362@1, 0.786@2, -1.040@3, -1.58@5, +0.87@8, -0.46@12) | p0=5 %+.4f | Ko4 pairs %+.4f | Ko4 p0=3 %+.4f (exact -1.42@5, +0.80@8, -0.05@12 as split => K = +1.42, -0.80, +0.05)' % (J, kodd_direct(J), K['Ko'](J)[0], kodd_direct(J, (3,)), kodd_direct(J, (5,)), kodd_direct(2 * J, (), True), kodd_direct(2 * J, (3,), True)), flush=True)
