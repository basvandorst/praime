"""Ronde 16, idee 2: collectief versus individueel. Compileert en draait r16_02_collectief.c, valideert 98 getallen."""
import sys, subprocess, re, time, os
sys.path.insert(0, '.')
from r14_common import controle, rijen_pqfb
t0 = time.time()
if not os.path.exists('r16_02_collectief') or os.path.getmtime('r16_02_collectief') < os.path.getmtime('r16_02_collectief.c'):
    subprocess.run(['gcc', '-O2', '-o', 'r16_02_collectief', 'r16_02_collectief.c', '-lm'], check=True)
alle = rijen_pqfb() + controle(50)
ms = [str(p*q) for _, p, q, _, _ in alle]
out = []
for N in (10**6, 10**7, 5*10**7):
    r = subprocess.run(['./r16_02_collectief', str(N)] + ms, capture_output=True, text=True, check=True).stdout
    fs = dict((int(a), int(b)) for a, b in re.findall(r'f\((\d+)\)=(\d+)', r))
    goed = sum(fs[p*q] == f for _, p, q, f, _ in alle)
    out.append(f"--- N = {N:.0e}: validatie {goed}/{len(alle)} (7 rijen + 91 controles)")
    out += [l for l in r.splitlines() if not l.startswith('f(')]
out.append("")
out.append("Lezing: de zeef kost O(N) totaal, ~70-90 ns per semipriem (alle f tegelijk). Per instantie is proefdeling op een willekeurige semipriem in [N/2,N]")
out.append("goedkoop omdat de kleinste priemfactor meestal klein is; de hyperbool is per instantie duur (b groot). Bulk wint van de beste per-instantie-methode pas")
out.append("vanaf Q* = T_bulk / E[T_instantie] vragen (zie regels 'Q*'). Tegen de hyperbool alleen wint bulk al vanaf enkele tientallen vragen.")
out.append(f"looptijd totaal {time.time()-t0:.1f} s")
txt = "\n".join(out); print(txt); open('../results/r16_02.txt', 'w').write(txt + "\n")
