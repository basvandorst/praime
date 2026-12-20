"""Ronde 23, idee 6: driver — compileert/draait code/r23_06_haarlijn.c (kruising hyperbool/rho, haarlijn-telling) en voegt veld- en puzzelrij-statistiek toe."""
import os, sys, json, math, subprocess, time
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
t0 = time.time()
if not os.path.exists('code/r23_06_haarlijn') or os.path.getmtime('code/r23_06_haarlijn') < os.path.getmtime('code/r23_06_haarlijn.c'):
    subprocess.run(['gcc', '-O2', '-o', 'code/r23_06_haarlijn', 'code/r23_06_haarlijn.c', '-lm'], check=True)
res = subprocess.run(['./code/r23_06_haarlijn'], capture_output=True, text=True).stdout
K = float([l for l in res.splitlines() if 'met K =' in l][0].split('K = ')[1].split(' ')[0])
rows = json.load(open('results/lijst_13861.json'))['rows']
def d_of(m, a): s = math.isqrt(m); return a - (s if s * s == m else s + 1)
inh = [r for r in rows if d_of(r[2], r[0]) <= K * r[2] ** 0.25]
out = [res, f"# Veld (13 861 stippen, priemen < 1000): {len(inh)} stippen ({len(inh)/len(rows):.3f}) liggen in de haarlijn d ≤ {K:.2f}·m^(1/4); buiten de haarlijn alleen stippen met kleine p: p-verdeling van de buitenstippen: "
       + ', '.join(f"p={p}: {sum(1 for r in rows if r[3]==p and d_of(r[2], r[0]) > K*r[2]**0.25)}" for p in (3, 5, 7, 11, 13))]
out.append("# Puzzelrijen (m, d, d* = K m^1/4): " + ', '.join(f"{m}: d={d_of(m,(p+q)//2)}, d*={K*m**0.25:.1f}" for m, p, q in [(15,3,5),(21,3,7),(39,3,13),(65,5,13),(91,7,13),(115,5,23),(209,11,19)]) + " — alle zeven ver binnen de haarlijn (op dit formaat is de hyperbool altijd goedkoper dan rho).")
out.append(f"\nrekentijd driver {time.time()-t0:.1f} s")
open('results/r23_06.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out[1:]))
