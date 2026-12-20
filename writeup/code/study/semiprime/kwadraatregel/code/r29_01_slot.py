"""Ronde 29, idee 1: slotsectie "Slot (rondes 19–28)" voor gebogenassen_artifact.html.
Twee SVG-panelen: (1) venster van 1000 semipriemen bij M = 10^4 in (b², a²) met de exacte strookranden y = x + M en y = x + M + W;
(2) hoogte h = ln f − ½ ln m boven de onderlijn tegen log10 m: wolk van semipriemen ≤ 3·10^5, de 7 puzzelrijen en de 26 RSA-getallen.
Getallen in de tekst komen uit results/r19_01, r19_02, r21_02, r23_01, r24_01, r25_01, r26_01, r27_01, r28_01 (zie scratchpad-samenvattingen)."""
import sys, os, math, json, random, time
os.chdir(os.path.dirname(os.path.abspath(__file__)) + '/..'); sys.path.insert(0, 'code')
from r19_common import semipriemen, band, corr
t0 = time.time(); out = []
def pr(*a):
    s = ' '.join(str(x) for x in a); print(s); out.append(s)
S = semipriemen(300000)
# --- paneel 1: venster bij M = 10^4, 1000 stippen, (b^2, a^2)
i0 = next(i for i, (m, p, q) in enumerate(S) if m >= 10**4); win = S[i0:i0+1000]
pts = [(((q-p)//2)**2, ((p+q)//2)**2) for m, p, q in win]
w, r = band(pts); Mmin = win[0][0]; Mmax = win[-1][0]; W_ = Mmax - Mmin
amax2 = max(y for x, y in pts); amin2 = min(y for x, y in pts)
w_ex = W_/(2*(amax2 - amin2))
pr(f"paneel 1: venster m in [{Mmin}, {Mmax}] (W = {W_}), 1000 stippen, (b², a²): PCA-breedte w = {w:.2e}, exact W/(2(a_max² − a_min²)) = {w_ex:.2e}, |ρ| = {r:.7f}")
# --- paneel 2: hoogte h boven de onderlijn
rows7 = [(15,3,5),(21,3,7),(39,3,13),(65,5,13),(91,7,13),(115,5,23),(209,11,19)]
h7 = [(math.log10(m), math.log(((p+q)/2)/math.sqrt(m))) for m, p, q in rows7]
rsa = json.load(open('results/rsa_punten.json'))
hr = [(r_['cijfers'], math.log(math.cosh(0.5*math.log(1 + r_['r1'])))) for r_ in rsa]
rnd = random.Random(29); cloud = rnd.sample(S, 2500)
hc = [(math.log10(m), math.log(((p+q)/2)/math.sqrt(m))) for m, p, q in cloud]
pr(f"paneel 2: puzzelrijen h = {', '.join(f'{h:.3f}' for x, h in h7)} (max {max(h for x,h in h7):.3f}); RSA h mediaan {sorted(h for x,h in hr)[13]:.4f}, max {max(h for x,h in hr):.3f}; wolk ≤ 3·10⁵: mediaan h {sorted(h for x,h in hc)[len(hc)//2]:.2f}, max {max(h for x,h in hc):.2f}")
# --- SVG
def panel1():
    X0, X1 = min(x for x, y in pts), max(x for x, y in pts); Y0, Y1 = amin2, amax2
    def sx(x): return 48 + (x - X0)/(X1 - X0)*462
    def sy(y): return 390 - (y - Y0)/(Y1 - Y0)*380
    s = ['<svg viewBox="0 0 520 420" class="pan" role="img" aria-label="venster van 1000 semipriemen in (b², a²)"><rect x="48" y="10" width="462" height="380" class="veld"/>']
    for k in range(6):
        xv = X0 + k*(X1-X0)/5; yv = Y0 + k*(Y1-Y0)/5
        s.append(f'<line x1="{sx(xv):.1f}" y1="10" x2="{sx(xv):.1f}" y2="390" class="lijn"/><text x="{sx(xv):.1f}" y="403" class="as" text-anchor="middle">{xv:.2g}</text>')
        s.append(f'<line x1="48" y1="{sy(yv):.1f}" x2="510" y2="{sy(yv):.1f}" class="lijn"/><text x="44" y="{sy(yv)+4:.1f}" class="as" text-anchor="end">{yv:.2g}</text>')
    for c, lab in ((Mmin, 'M'), (Mmax, 'M+W')):
        xa, xb = X0, X1; s.append(f'<line x1="{sx(xa):.1f}" y1="{sy(xa+c):.1f}" x2="{sx(xb):.1f}" y2="{sy(xb+c):.1f}" class="ref"/>')
    for x, y in pts: s.append(f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="1.6" class="lst"/>')
    s.append('<text x="60" y="26" class="as">x = b², y = a²; gele lijnen y = x + M en y = x + M + W</text></svg>')
    return ''.join(s)
def panel2():
    X0, X1 = 0.8, 280; Y0, Y1 = -0.1, 6.0
    def sx(x): return 48 + (x - X0)/(X1 - X0)*462
    def sy(y): return 390 - (y - Y0)/(Y1 - Y0)*380
    s = ['<svg viewBox="0 0 520 420" class="pan" role="img" aria-label="hoogte boven de onderlijn f = n^¼ tegen log10 m"><rect x="48" y="10" width="462" height="380" class="veld"/>']
    for xv in (1, 50, 100, 150, 200, 250):
        s.append(f'<line x1="{sx(xv):.1f}" y1="10" x2="{sx(xv):.1f}" y2="390" class="lijn"/><text x="{sx(xv):.1f}" y="403" class="as" text-anchor="middle">{xv}</text>')
    for yv in (0, 1, 2, 3, 4, 5):
        s.append(f'<line x1="48" y1="{sy(yv):.1f}" x2="510" y2="{sy(yv):.1f}" class="lijn"/><text x="44" y="{sy(yv)+4:.1f}" class="as" text-anchor="end">{yv}</text>')
    s.append(f'<line x1="48" y1="{sy(0):.1f}" x2="510" y2="{sy(0):.1f}" class="ref"/>')
    for x, h in hc: s.append(f'<circle cx="{sx(x):.1f}" cy="{sy(h):.1f}" r="1.2" class="lst"/>')
    for x, h in hr: s.append(f'<circle cx="{sx(x):.1f}" cy="{sy(h):.1f}" r="3.5" class="st"/>')
    for x, h in h7: s.append(f'<circle cx="{sx(x):.1f}" cy="{sy(h):.1f}" r="4" class="puz"/>')
    s.append('<text x="60" y="26" class="as">x = cijfers van m, y = h = ln f − ½ ln m = ln cosh θ; grijs: semipriemen ≤ 3·10⁵, blauw: 7 puzzelrijen, groen: 26 RSA-getallen</text></svg>')
    return ''.join(s)
sectie = f'''
<h2>Slot (rondes 19–28): wat de nachtrondes aan dit vraagstuk toevoegden</h2>
<div class="kern"><p><strong>Antwoord in één zin.</strong> De semipriemreeks komt in (b², a²) het dichtst bij één rechte: een m-venster [M, M+W] ligt exact tussen de evenwijdige rechten y = x + M en y = x + M + W, met relatieve strookbreedte w = W/(2(a_max² − a_min²)) ≈ 18/M voor de eerste N op volgorde van m (ronde 19, 20; de eerdere 36/M was een factor 2 te groot). Elke stip is bovendien het primitieve Pythagoras-drietal (m, 2ab, a² + b²).</p></div>
<div class="rooster">
<section class="kaart"><h3>Venster van 1000 semipriemen bij M = 10⁴ in (b², a²)</h3><p class="maat">w gemeten {w:.2e}, exact {w_ex:.2e}, |ρ| = {r:.6f}</p>{panel1()}</section>
<section class="kaart"><h3>De onderlijn f = n^¼ in puzzelcoördinaten</h3><p class="maat">puzzelrijen |ρ| = 0,980 in (ln n, ln f); RSA-getallen |ρ| = 0,9999985 (ronde 26, 28)</p>{panel2()}</section>
</div>
<table><tr><th>Vraag</th><th>Uitkomst</th><th>Ronde</th></tr>
<tr><td>Beste macht (bᵅ, aᵅ)</td><td>α = 2 is de enige met rechte evenwijdige randen; schaalexponent van w: γ(α) = α/2 (α &lt; 2), 2 bij α = 2, 1 daarboven (gemeten 0,42 / 0,65 / 0,92 / 1,83 / 0,98 / 0,91 / 0,92 voor α = 1 … 3)</td><td>19, 21</td></tr>
<tr><td>Vrij optimum over alle monotone assen</td><td>Isotone regressie haalt |ρ| = 1,000000 alleen door overfit (ψ ~ a^12,8); op 10 000 semipriemen is (b², a²) al |ρ| = 1,000000 met een 4× smallere strook</td><td>19</td></tr>
<tr><td>Hyperbolen én p-lijnen recht?</td><td>Onmogelijk met separabele assen (Pexider: ψ affien of exponentieel); α = 2 maakt de p-lijnen parabolen</td><td>21</td></tr>
<tr><td>Niet-separabele assen</td><td>Pythagoras-paar ((2ab)², (a² + b²)²) geeft γ = 2,73 en de toren F_n² − G_n² = mⁿ geeft γ = n + 1 zonder bovengrens, maar de winst zit in het dynamisch bereik (participatie 0,27), niet in lokale rechtheid</td><td>22</td></tr>
<tr><td>Lokale maat (slechtste stip)</td><td>(ln p, ln q) wint: δ_max ≈ W/(2M ln M) tegen W/(2√2 M) voor (b², a²); verhouding 0,71 ln M. Twee vragen, twee optima</td><td>23, 24</td></tr>
<tr><td>Minimale beschrijvingslengte</td><td>De rechte wint 2,9 / 5,5 / 8,5 bit per stip (N = 100 / 1000 / 10 000), maar alle exact-rechte assen vangen dezelfde kandidaten: de rechte codeert "m ligt in het venster" en zegt 0 bit over f</td><td>24, 25</td></tr>
<tr><td>Ordening</td><td>Op volgorde van m wordt de strook verderop vanzelf smaller (w = 10⁻⁵ bij M = 10⁵), maar als polylijn is die volgorde de slechtste (draaihoek 122–130°, erger dan willekeurig); het rechtste pad is de boustrofedon over de lijnen a = b + p</td><td>19, 20</td></tr>
<tr><td>De 7 puzzelrijen</td><td>Op geen enkele lijn in (a, b) (w ≥ 0,34), wél bijna op één rechte in (ln n, ln f): |ρ| = 0,980, helling 0,256 ≈ ¼, omdat alle zeven kleine θ hebben (onderlijn f = n^¼). Als voorspeller slechter dan ⌈n^¼⌉ (10/91 tegen 36/91) en 8 % van willekeurige vijftallen is even recht</td><td>26, 27</td></tr>
<tr><td>RSA-getallen</td><td>Alle 26 op dezelfde onderlijn (|ρ| = 0,9999985, helling ½, h mediaan 0,0038, percentiel &lt; 0,3 %): sleutelmakers kiezen gebalanceerd, de puzzelmaker koos kleine m</td><td>28</td></tr>
</table>
<p class="sub">Eerlijke conclusie: een rechte lijn voor de hele reeks bestaat alleen als strook (twee vrijheidsgraden p en q), het globale optimum is kwadrateren, het lokale optimum is de logaritme, en geen van beide levert informatie over f boven m. Code code/r19_01…r28_01, uitvoer results/r19_01.txt … r28_01.txt; deze sectie: code/r29_01_slot.py, results/r29_01.txt.</p>
'''
html = open('gebogenassen_artifact.html').read()
if 'Slot (rondes 19–28)' in html:
    a = html.index('\n<h2>Slot (rondes 19–28)'); b = html.index('</main>'); html = html[:a] + '\n' + html[b:]
html = html.replace('</main>', sectie + '</main>', 1)
open('gebogenassen_artifact.html', 'w').write(html)
pr(f"sectie toegevoegd aan gebogenassen_artifact.html ({len(html)} bytes); tijd {time.time()-t0:.1f} s")
open('results/r29_01.txt', 'w').write('\n'.join(out) + '\n')
