"""Ronde 19, idee 5, deel 2: RSA-formaat (p ~ q): SIQS (code/siqs.py) gemeten op 24..48 cijfers tegen rho (c*sqrt p iteraties, c = 1,8 gemeten
in ronde 16.6, 10,55 ns/iteratie in C uit deel 1; boven 19 cijfers geëxtrapoleerd omdat de C-rho 64-bit is) en hyperbool (d = b^2/(2 sqrt m) stappen, 0,75 ns)."""
import sys, os, time, math, random, io, contextlib
sys.path.insert(0, 'code'); os.chdir('/home/bas/kwadraatregel')
import siqs
def main():
    out = []
    def pr(*a):
        s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
    pr("cijfers(N)  p~         SIQS s (gemeten)   rho iteraties 1,8*sqrt(p)  rho s (10,55 ns/it)   hyperbool stappen b^2/(2 sqrt m)   hyperbool s (0,75 ns)   winnaar")
    rows = []
    for d in (24, 28, 30, 32, 36, 40, 42, 48):
        rnd = random.Random(100 + d); N, p, q = siqs.random_semiprime(d, rnd)
        t0 = time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            try: g, info = siqs.siqs(N, verbose=False, seed=d)
            except Exception as e: g, info = None, {'err': str(e)}
        ts = time.time() - t0; ok = g in (p, q)
        sp = math.sqrt(p); rho_it = 1.8*sp; rho_s = rho_it*10.55e-9
        b = abs(q-p)/2; m = p*q; hyp = b*b/(2*math.sqrt(m)); hyp_s = hyp*0.75e-9
        cand = {'SIQS': ts if ok else float('inf'), 'rho': rho_s, 'hyperbool': hyp_s}
        win = min(cand, key=cand.get)
        pr(f"{d:>5}       {p:.1e}   {ts:8.2f} {'ok' if ok else 'FOUT'}         {rho_it:10.2e}                 {rho_s:10.2e}            {hyp:10.2e}                      {hyp_s:10.2e}        {win}")
        rows.append((d, ts, rho_s))
    # kruising: log-lineaire interpolatie waar SIQS = rho
    for (d0, s0, r0), (d1, s1, r1) in zip(rows, rows[1:]):
        if (s0 - r0) * (s1 - r1) < 0:
            f0 = math.log(s0/r0); f1 = math.log(s1/r1); dx = d0 + (0 - f0)*(d1-d0)/(f1-f0)
            pr(f"kruising rho/SIQS bij ~{dx:.0f} cijfers N (p ~ 10^{dx/2:.0f}); daarboven wint SIQS")
    pr("kanttekening: SIQS-tijden bevatten Python-overhead (polynoomopbouw, algebra) die bij kleine N domineert; rho-tijden zijn C-extrapolaties, dus de kruising is een schatting.")
    open('results/r19_05_py.txt', 'w').write('\n'.join(out) + '\n')

if __name__ == '__main__':
    main()
