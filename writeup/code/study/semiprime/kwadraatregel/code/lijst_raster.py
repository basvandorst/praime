"""Kaal raster: kolom = a (of p), rij = b (of q), stip waar het paar in de lijst zit."""
import json
rows = json.load(open('results/lijst_rows.json'))['rows']
AB = {(r[0], r[1]): r for r in rows}
PQ = {(r[3], r[4]): r for r in rows}

def raster(N, punten, xlab, ylab, cel=20, r=None, voorbeeld=None, tip=None, fs=None):
    r = r or cel * 0.46
    fs = fs or cel * 0.34
    m = 36  # marge voor aslabels
    W = m + N * cel + 8; H = m + N * cel + 8
    out = [f'<svg viewBox="0 0 {W} {H}" class="raster" role="img" aria-label="{N}×{N} raster">']
    out.append(f'<rect x="{m}" y="{8}" width="{N*cel}" height="{N*cel}" class="veld"/>')
    for i in range(N + 1):
        x = m + i * cel; y = 8 + i * cel
        out.append(f'<line x1="{x}" y1="8" x2="{x}" y2="{8+N*cel}" class="lijn"/>')
        out.append(f'<line x1="{m}" y1="{y}" x2="{m+N*cel}" y2="{y}" class="lijn"/>')
    stap = 5 if N <= 30 else 10
    for i in range(stap, N + 1, stap):
        out.append(f'<text x="{m+(i-0.5)*cel:.1f}" y="{H-2}" class="as" text-anchor="middle">{i}</text>')
        out.append(f'<text x="{m-6}" y="{8+(N-i+0.5)*cel+3:.1f}" class="as" text-anchor="end">{i}</text>')
    for (x, y), row in sorted(punten.items()):
        if x > N or y > N: continue
        cx = m + (x - 0.5) * cel; cy = 8 + (N - y + 0.5) * cel
        f, b, mm, p, q, d = row
        out.append(f'<g class="stip"><title>{tip(row)}</title><circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}"/>'
                   f'<text x="{cx:.1f}" y="{cy:.1f}" font-size="{fs:.1f}" text-anchor="middle" dominant-baseline="central">{mm}</text></g>')
    if voorbeeld:
        x, y = voorbeeld
        cx = m + (x - 0.5) * cel; cy = 8 + (N - y + 0.5) * cel
        out.append(f'<g class="vb"><title>voorbeeld ({x}, {y}): {x}² − {y}² = {x*x-y*y}, niet in de lijst</title><circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}"/>'
                   f'<text x="{cx:.1f}" y="{cy:.1f}" font-size="{fs:.1f}" text-anchor="middle" dominant-baseline="central">{x*x-y*y}</text></g>')
    out.append('</svg>')
    return '\n'.join(out)

tip_ab = lambda r: f"a = {r[0]}, b = {r[1]}: {r[0]}² − {r[1]}² = {r[2]} = {r[3]} · {r[4]}"
tip_pq = lambda r: f"p = {r[3]}, q = {r[4]}: m = {r[2]}, a = {r[0]}, b = {r[1]}"

n30ab = sum(1 for (x, y) in AB if x <= 30 and y <= 30)
n30pq = sum(1 for (x, y) in PQ if x <= 30 and y <= 30)
n60ab = sum(1 for (x, y) in AB if x <= 60 and y <= 60)

svg1 = raster(30, AB, 'a', 'b', cel=32, voorbeeld=(10, 8), tip=tip_ab)
svg2 = raster(30, PQ, 'p', 'q', cel=32, tip=tip_pq)
svg3 = raster(60, AB, 'a', 'b', cel=28, tip=tip_ab)

html = f'''<!doctype html>
<html lang="nl"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Semipriem raster</title>
<style>
:root{{--bg:#f7f6f2;--veld:#ffffff;--lijn:#d9d6cf;--ink:#1d1c1a;--ink2:#6b6862;--stip:#2a78d6;--vb:#eb6834;}}
@media (prefers-color-scheme:dark){{:root:not([data-theme="light"]){{--bg:#161614;--veld:#1f1f1c;--lijn:#3a3935;--ink:#ecebe6;--ink2:#9b988f;--stip:#3987e5;--vb:#d95926;}}}}
:root[data-theme="dark"]{{--bg:#161614;--veld:#1f1f1c;--lijn:#3a3935;--ink:#ecebe6;--ink2:#9b988f;--stip:#3987e5;--vb:#d95926;}}
body{{margin:0;background:var(--bg);color:var(--ink);font:16px/1.5 "IBM Plex Sans",system-ui,sans-serif;padding:24px 16px 48px}}
main{{max-width:1040px;margin:0 auto}}
h1{{font-size:1.5rem;margin:0 0 4px}} h2{{font-size:1.1rem;margin:28px 0 6px}}
p{{margin:0 0 10px;color:var(--ink2);max-width:62ch}}
.rij{{display:grid;grid-template-columns:repeat(auto-fit,minmax(300px,1fr));gap:24px}}
.raster{{width:100%;height:auto;display:block}}
.groot{{overflow-x:auto;padding-bottom:8px}} .groot .raster{{width:1720px;max-width:none}}
.veld{{fill:var(--veld)}} .lijn{{stroke:var(--lijn);stroke-width:1}}
.as{{fill:var(--ink2);font-size:11px;font-family:"IBM Plex Mono",ui-monospace,monospace}}
.stip circle{{fill:var(--stip)}} .stip:hover circle{{fill:var(--ink)}}
.stip text{{fill:#fff;font-family:"IBM Plex Mono",ui-monospace,monospace;font-weight:600;pointer-events:none}}
.vb circle{{fill:none;stroke:var(--vb);stroke-width:2;stroke-dasharray:3 3}} .vb text{{fill:var(--vb);font-family:"IBM Plex Mono",ui-monospace,monospace;font-weight:600}}
.scroll{{overflow-x:auto}} .scroll .raster{{min-width:1100px}}
.tag{{display:inline-block;font-size:.85rem;color:var(--ink2);margin-bottom:6px}}
</style></head><body><main>
<h1>Semipriem raster</h1>
<p>Een kaal raster: kolom = eerste getal, rij = tweede getal (rij 1 onderaan). Een stip staat precies waar het paar in de geplakte lijst voorkomt, met het semipriemgetal a² − b² = p · q erin. Beweeg over een stip voor de ontbinding.</p>

<h2>30 × 30, stip op (a, b) voor elke regel a² − b²</h2>
<p>{n30ab} van de 1807 regels passen in dit venster. Een stip op (a, b) betekent: a − b en a + b zijn beide oneven priemgetallen. Het oranje gestippelde rondje op (10, 8) is alleen een voorbeeld van aflezen: 10² − 8² = 36 = 4 · 9 staat niet in de lijst, de dichtstbijzijnde stip is (10, 7) = 51 = 3 · 17.</p>
{svg1}

<h2>30 × 30, stip op (p, q) voor elke regel m = p · q</h2>
<p>{n30pq} paren met beide priemen ≤ 30. Dit is hetzelfde beeld, 45° gedraaid: p = a − b, q = a + b. Alle stippen liggen boven de diagonaal omdat p &lt; q.</p>
{svg2}

<h2>60 × 60, stip op (a, b)</h2>
<p>Zelfde regel, groter venster: {n60ab} regels; scroll horizontaal, de cellen zijn groot gehouden om de viercijferige getallen leesbaar te houden. De schuine lege banen (richting 45°) zijn geen toeval: zodra a − b of a + b door 3 deelbaar is, kan er geen stip staan, tenzij a − b zelf 3 is. Daarom liggen de stippen in evenwijdige schuine banen; de buitenste baan b = a − 3 (p = 3) draagt 28 van de 245 stippen, en de kolommen a = 1, 2, 3 zijn leeg.</p>
<div class="groot">{svg3}</div>
</main></body></html>'''
open('/tmp/claude-1000/-tmp/523ba6d6-26c9-4bae-bfa7-83d94cb7c347/scratchpad/artifact/raster.html', 'w').write(html)
open('semipriemraster_artifact.html', 'w').write(html)
print(n30ab, n30pq, n60ab, len(html))
