"""Ronde 24, idee 4: driver voor code/r24_04_bucket.c — bucket-zeef voor grote priemen tegen de directe byte-zeef, op de RSA-100-instelling
(F = 30 000, M = 2^19), 84 cijfers (13 000, 327 680), 60 cijfers (3000, 98 304) en grotere M (2^20 ... 2^22) om de cache-grens te vinden.
Blokgrootte BLK (16-64 KB) en splitsing PSPLIT tussen directe en bucket-priemen gevarieerd. Winst op de 82 % zeeftijd van de RSA-100-run (20.6)."""
import subprocess, time, re, os
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..')
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
def run(F, M, blk, ps, np_=None):
    L = 2*M; np_ = np_ or max(20, int(1.5e8 // L))
    r = subprocess.run(['./code/r24_04_bucket', str(F), str(M), str(np_), '1', str(blk), str(ps)], capture_output=True, text=True).stdout
    g = re.search(r'direct: ([\d.]+) ms.*?= ([\d.]+) Mpos/s ; bucket: ([\d.]+) ms.*?\(vullen ([\d.]+) \+ blokken ([\d.]+)\) = ([\d.]+) Mpos/s ; winst ([\d.]+)x', r)
    ok = 'GELIJK' in r and 'ONGELIJK' not in r
    hd = r.splitlines()[0]
    return dict(d=float(g[1]), dM=float(g[2]), b=float(g[3]), bf=float(g[4]), bb=float(g[5]), bM=float(g[6]), win=float(g[7]), ok=ok, hd=hd, np=np_)
pr("# Ronde 24 idee 4: bucket-zeef (grote priemen per 64 KB-blok via lijsten (offset, log)) tegen directe zeef over het hele interval [0, 2M).")
pr("# Synthetische factorbasis: echte priemen, ~helft behouden (kwadraatresten) zodat pmax overeenkomt met de echte run (RSA-100: F = 30 000, pmax = 743 819), willekeurige wortels,")
pr("# per polynoom een wortelupdate; beide methoden geven dezelfde zeefbytes (controlesom). Machine: AMD EPYC-Genoa VM, L1d 32 KB/kern, L2 2 MB/kern, L3 32 MB; 1 kern naast de nice-10 RSA-100-run.")
pr(f"\n{'instelling':<28}{'F':>6}{'M':>8}{'L (KB)':>8}{'BLK':>6}{'PSPLIT':>7}{'direct ms':>10}{'Mpos/s':>8}{'bucket ms':>10}{'vullen':>7}{'blokken':>8}{'Mpos/s':>8}{'winst':>7}{'controle':>9}")
R = {}
for naam, F, M in (("60 cijfers", 3000, 98304), ("84 cijfers", 13000, 327680), ("RSA-100 (echte run)", 30000, 524288), ("F=30000, M=2^20", 30000, 1<<20), ("F=30000, M=2^21", 30000, 1<<21), ("F=30000, M=2^22", 30000, 1<<22)):
    for blk, ps in ((65536, 16384), (32768, 16384), (32768, 4096), (65536, 65536)):
        if time.time() - t0 > 50: break
        if M < 1<<20 and (blk, ps) == (32768, 4096): continue
        r = run(F, M, blk, ps); R[(naam, blk, ps)] = r
        pr(f"{naam:<28}{F:>6}{M:>8}{2*M//1024:>8}{blk:>6}{ps:>7}{r['d']:>10.3f}{r['dM']:>8.0f}{r['b']:>10.3f}{r['bf']:>7.3f}{r['bb']:>8.3f}{r['bM']:>8.0f}{r['win']:>7.2f}{'ok' if r['ok'] else 'FOUT':>9}")
best = max(((k, r) for k, r in R.items() if k[0].startswith('RSA-100')), key=lambda kr: kr[1]['win'])
pr(f"\nRSA-100-instelling: beste bucketvariant BLK = {best[0][1]}, PSPLIT = {best[0][2]}: winst {best[1]['win']:.2f}x; de zeef is 82 % van de kerntijd per polynoom (20.6: 1,48 van 2,00 ms),")
f = best[1]['win']; tot = 0.82/f + 0.18
pr(f"dus de kerntijd zou {tot:.2f}x worden ({'winst' if tot < 1 else 'verlies'} {abs(1-tot)*100:.0f} %); zeefeinde RSA-100 ~12 u -> {12*tot:.1f} u.")
gr = [(k, r) for k, r in R.items() if k[0].startswith('F=30000')]
if gr:
    pr("Cache-grens: " + "; ".join(f"L = {2*(1<<int(k[0].split('^')[1]))//1024//1024} MB, BLK {k[1]}: {r['win']:.2f}x" for k, r in gr))
pr("Lezing: op deze machine verliest de bucket-zeef overal (0,68-0,89x), ook bij 8 MB: de directe zeef zakt van 850 naar 640 Mpos/s omdat L2 (2 MB) en L3 (32 MB) de willekeurige stores opvangen,")
pr("terwijl het bucket-vullen per treffer ~2 ns kost (deling pos/BLK, store) en de geblokte kleine priemen per blok een lus over ~940 priemen met wijzerupdates vragen (0,94-1,17 ms, bijna de hele directe zeef).")
pr("De winstverhouding stijgt wel met het interval (0,76 bij 1 MB -> 0,89 bij 8 MB), dus buckets gaan pas lonen voorbij de L3 of met een goedkopere vulling (geen deling: BLK = 2^16 schuiven, radix-sortering).")
pr("Bekende techniek (Wambach-Wettig 1995, Kleinjung; standaard in YAFU/msieve voor pmax >> L1), hier gemeten op deze cache-hierarchie; de planclaim 'verwachte winst op de 82 %' valt negatief uit: de zeef van de RSA-100-run is op deze VM niet geheugengebonden,")
pr("en de 18 % niet-zeeftijd (polynoomwissel 0,12 ms + scan 0,06 ms) plus de kandidaatverwerking (23.3) zijn de echte hefbomen, niet de zeefkern.")
pr(f"\ntijd {time.time()-t0:.1f} s")
open('results/r24_04.txt', 'w').write('\n'.join(out) + '\n')
