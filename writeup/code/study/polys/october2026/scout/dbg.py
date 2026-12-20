P={5:2,7:3,73:9,97:24,241:12,433:36,577:72}
R={5:1,7:1,241:1,73:1,97:7,433:31,577:43}
unc=[n for n in range(72) if not any(n%P[p]==R[p] for p in P)]
print("uncovered:",unc)
