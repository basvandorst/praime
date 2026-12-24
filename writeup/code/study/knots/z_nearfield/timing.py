import cypari2, time
pari = cypari2.Pari(); pari.allocatemem(400_000_000)
for q in [4001, 12037, 25013, 50021, 80021, 4*50021]:
    t=time.time(); d = q if q%4==1 else -q
    z = pari('lfunzeros(lfuncreate(%d), 15)' % d)
    print(q, len(z), '%.2fs' % (time.time()-t), [round(float(x),3) for x in z[:4]], flush=True)
