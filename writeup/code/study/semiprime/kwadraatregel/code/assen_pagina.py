"""Pagina 'Gebogen assen': zes transformaties als SVG-panelen met het pad van 100 lijnen, de lijst en de puzzelrijen."""
import json, math
D = sorted(json.load(open('results/lijst_13861.json'))['rows'], key=lambda r: r[2])
L = [r for r in D if r[5] == 0]; PAD = D[:101]
PUZ = {15, 21, 39, 65, 91, 115, 209}
PR = sorted({r[3] for r in D} | {r[4] for r in D}); IDX = {p: i + 1 for i, p in enumerate(PR)}
th = lambda r: 0.5 * math.log(r[4] / r[3])
res = {r[0].split()[0]: r for r in json.load(open('results/assen_test_corr.json'))}
P = [
 ('T1', 'x = b, y = a (basis)', lambda r: (r[1], r[0]), 'De hoorn tussen a² − b² = 15 en 533.', None),
 ('T2', 'x = b², y = a² (assen kwadrateren)', lambda r: (r[1]**2, r[0]**2), 'Elke hyperbool wordt de rechte y = x + m; het pad ligt in een strook van vaste breedte tussen y = x + 15 en y = x + 533.', [('y = x + 15', lambda x: x + 15), ('y = x + 533', lambda x: x + 533)]),
 ('T4', 'x = √m, y = θ = ½ ln(q/p) (Minkowski‑poolcoördinaten)', lambda r: (math.sqrt(r[2]), th(r)), 'Elke hyperbool wordt een verticale lijn, elke straal q/p = c een horizontale; de reeks loopt monotoon naar rechts. De puntenwolk blijft tweedimensionaal.', None),
 ('T3', 'x = ln p, y = ln q (logaritmische assen)', lambda r: (math.log(r[3]), math.log(r[4])), 'm = p·q wordt de rechte x + y = ln m: evenwijdige lijnen onder 45°, de reeks veegt van linksonder naar rechtsboven.', [('x + y = ln 533', lambda x: math.log(533) - x), ('x + y = ln 15', lambda x: math.log(15) - x)]),
 ('T8', 'x = ⌈√m⌉, y = a (Fermat‑start tegen uitkomst)', lambda r: (math.ceil(math.sqrt(r[2])), r[0]), 'Alle d = 0‑getallen liggen exact op y = x; vijf van de zeven puzzelrijen ook (1521 en 13225 liggen 1 en 3 erboven).', [('y = x', lambda x: x)]),
 ('T12', 'x = b²/m, y = a²/m (genormaliseerd)', lambda r: (r[1]**2 / r[2], r[0]**2 / r[2]), 'Alles exact op y = x + 1, maar alleen omdat m zelf in de assen zit: dit is de identiteit a² − b² = m, geen inzicht.', [('y = x + 1', lambda x: x + 1)]),
]
def paneel(key, titel, f, uitleg, lijnen):
    pts = [f(r) for r in L]; pad = [f(r) for r in PAD]
    xs = [p[0] for p in pad] + [p[0] for p in pts]; ys = [p[1] for p in pad] + [p[1] for p in pts]
    # venster: pad + 2× marge, maar lijst in beeld als die klein is
    px0, px1 = min(p[0] for p in pad), max(p[0] for p in pad); py0, py1 = min(p[1] for p in pad), max(p[1] for p in pad)
    dx = (px1 - px0) or 1; dy = (py1 - py0) or 1
    X0, X1, Y0, Y1 = px0 - 0.08 * dx, px1 + 0.35 * dx, py0 - 0.08 * dy, py1 + 0.35 * dy
    W, H = 520, 420; ml, mr, mt, mb = 48, 10, 10, 30
    sx = lambda x: ml + (x - X0) / (X1 - X0) * (W - ml - mr); sy = lambda y: mt + (Y1 - y) / (Y1 - Y0) * (H - mt - mb)
    o = [f'<svg viewBox="0 0 {W} {H}" class="pan" role="img" aria-label="{titel}">', f'<rect x="{ml}" y="{mt}" width="{W-ml-mr}" height="{H-mt-mb}" class="veld"/>']
    for i in range(6):
        x = X0 + (X1 - X0) * i / 5; y = Y0 + (Y1 - Y0) * i / 5
        o.append(f'<line x1="{sx(x):.1f}" y1="{mt}" x2="{sx(x):.1f}" y2="{H-mb}" class="lijn"/><text x="{sx(x):.1f}" y="{H-mb+13}" class="as" text-anchor="middle">{x:.3g}</text>')
        o.append(f'<line x1="{ml}" y1="{sy(y):.1f}" x2="{W-mr}" y2="{sy(y):.1f}" class="lijn"/><text x="{ml-4}" y="{sy(y)+4:.1f}" class="as" text-anchor="end">{y:.3g}</text>')
    if lijnen:
        for lab, g in lijnen:
            pp = []
            for i in range(0, 201):
                x = X0 + (X1 - X0) * i / 200; y = g(x)
                if Y0 <= y <= Y1: pp.append(f'{sx(x):.1f},{sy(y):.1f}')
            if pp: o.append(f'<polyline points="{" ".join(pp)}" class="ref"/>')
    for (x, y), r in zip(pts, L):
        if X0 <= x <= X1 and Y0 <= y <= Y1: o.append(f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="1.6" class="lst"/>')
    o.append('<polyline points="' + ' '.join(f'{sx(x):.1f},{sy(y):.1f}' for x, y in pad) + '" class="pad"/>')
    for (x, y), r in zip(pad, PAD):
        if r[2] in PUZ: o.append(f'<circle cx="{sx(x):.1f}" cy="{sy(y):.1f}" r="4" class="puz"><title>puzzelrij m = {r[2]} = {r[3]}·{r[4]}, a = {r[0]}, b = {r[1]}</title></circle>')
    o.append(f'<circle cx="{sx(pad[0][0]):.1f}" cy="{sy(pad[0][1]):.1f}" r="4" class="st"/><circle cx="{sx(pad[-1][0]):.1f}" cy="{sy(pad[-1][1]):.1f}" r="4" class="ei"/>')
    o.append('</svg>')
    rr = res[key]
    return f'<section class="kaart"><h3>{key}: {titel}</h3><p>{uitleg}</p>{"".join(o)}<p class="maat">|ρ| pad 100 lijnen {rr[1]:.3f} · lijst {rr[2]:.3f} · puzzelrijen {rr[3]:.3f}</p></section>'
tabel = ''.join(f'<tr><td><code>{r[0][:3].strip()}</code> {r[0][4:].strip()}</td><td>{r[1]:.3f}</td><td>{r[2]:.3f}</td><td>{r[3]:.3f}</td></tr>' for r in sorted(res.values(), key=lambda r: -r[1]))
html = f'''<!doctype html>
<html lang="nl"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Gebogen assen</title>
<style>
:root{{--bg:#f7f6f2;--kaart:#ffffff;--rand:#d9d6cf;--lijn:#e6e3dc;--ink:#1d1c1a;--ink2:#6b6862;--acc:#2a78d6;--acc2:#eb6834;}}
@media (prefers-color-scheme:dark){{:root:not([data-theme="light"]){{--bg:#161614;--kaart:#1f1f1c;--rand:#3a3935;--lijn:#2e2d2a;--ink:#ecebe6;--ink2:#9b988f;--acc:#3987e5;--acc2:#d95926;}}}}
:root[data-theme="dark"]{{--bg:#161614;--kaart:#1f1f1c;--rand:#3a3935;--lijn:#2e2d2a;--ink:#ecebe6;--ink2:#9b988f;--acc:#3987e5;--acc2:#d95926;}}
body{{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 "IBM Plex Sans",system-ui,sans-serif;padding:24px 16px 56px}}
main{{max-width:1120px;margin:0 auto}} h1{{font-size:1.6rem;margin:0 0 4px}} h2{{font-size:1.15rem;margin:32px 0 8px}} h3{{font-size:1rem;margin:0 0 4px}}
p{{margin:0 0 8px;max-width:72ch}} .sub{{color:var(--ink2)}} .maat{{font-size:.85rem;color:var(--ink2);font-family:"IBM Plex Mono",ui-monospace,monospace}}
.kern{{border-left:3px solid var(--acc);padding:6px 12px;background:var(--kaart);border-radius:0 6px 6px 0;margin:14px 0}}
.rooster{{display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:18px}}
.kaart{{background:var(--kaart);border:1px solid var(--rand);border-radius:8px;padding:12px}}
.pan{{width:100%;height:auto;display:block}} .pan .veld{{fill:var(--kaart)}} .pan .lijn{{stroke:var(--lijn);stroke-width:1}}
.pan .as{{fill:var(--ink2);font-size:10px;font-family:"IBM Plex Mono",ui-monospace,monospace}}
.pan .lst{{fill:var(--ink2);opacity:.45}} .pan .pad{{fill:none;stroke:var(--ink);stroke-width:1;opacity:.75;stroke-linejoin:round}}
.pan .ref{{fill:none;stroke:#d9a300;stroke-width:2;stroke-dasharray:6 4}} .pan .puz{{fill:var(--acc);stroke:var(--kaart);stroke-width:1}}
.pan .st{{fill:#2c9a5b}} .pan .ei{{fill:#d13b3b}}
table{{border-collapse:collapse;font-size:.9rem;margin:8px 0 12px}} td,th{{border-bottom:1px solid var(--rand);padding:4px 12px 4px 0;text-align:left}} th{{color:var(--ink2);font-weight:600}}
code{{font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:.92em}}
</style></head><body><main>
<h1>Gebogen assen: krijgen we de reeks op één lijn?</h1>
<p class="sub">Zestien manieren om het raster te buigen, getest op het pad van 100 lijnen (volgorde m), de 1807 lijstpunten en de zeven puzzelrijen. Maat: |ρ|, de absolute correlatie van de puntenwolk in de nieuwe assen, schaalvrij; 1 betekent exact één rechte lijn. Zwart: het pad, grijs: de lijst, blauw: puzzelrijen, groen/rood: start en einde, goud: de rechte waar de punten op horen te liggen.</p>
<div class="kern"><p><strong>Antwoord.</strong> Eén rechte lijn voor de hele reeks kan niet, en dat is geen gebrek van het raster: de punten hebben twee vrijheidsgraden (p en q), een lijn heeft er één. De enige transformatie die alles op een lijn zet (T12) stopt m zelf in de assen en zegt daarmee alleen a² − b² = m. Wat wél kan, met een kleine toevoeging: <strong>beide assen kwadrateren</strong> (T2). Dan wordt elke hyperbool een rechte y = x + m, de hoorn een strook van vaste breedte, en het pad van 100 lijnen ligt met |ρ| = 0,997 op één lijn. De puzzelrijen komen op één lijn met T8: zet ⌈√m⌉ tegen a, dan is y = x precies "in één stap gevonden".</p></div>
<div class="rooster">{''.join(paneel(*p) for p in P)}</div>
<h2>Alle zestien, gesorteerd op het pad</h2>
<table><tr><th>transformatie</th><th>pad 100</th><th>lijst</th><th>puzzel</th></tr>{tabel}</table>
<p>Drie soorten uitkomst. <strong>Strook</strong> (T2, T1): de reeks wordt een rechte band, breedte vast in T2. <strong>Niveaulijnen recht</strong> (T2, T3, T4, T5, T7): elke vaste m is een rechte, de reeks veegt er monotoon overheen, maar de wolk blijft een vlak. <strong>Deelreeks op een lijn</strong> (T6, T8, T14): alle getallen met d = 0, en daarmee bijna alle puzzelrijen, liggen exact op y = x. De logaritmische en Minkowski‑assen (T3, T4, T5) scoren laag op |ρ| juist omdat ze de twee vrijheidsgraden netjes uit elkaar trekken: dat zijn de assen waarin het veld een rooster is, niet een lijn.</p>
<p class="sub">Code: code/assen_test.py (maten) en code/assen_pagina.py (deze pagina). In het zoomraster staat onder "pad tekenen" het vinkje "gebogen raster": hyperbolen a² − b² = k en stralen q/p = c over het gewone raster, dus T4 getekend in de oorspronkelijke assen.</p>
</main></body></html>'''
open('/tmp/claude-1000/-tmp/523ba6d6-26c9-4bae-bfa7-83d94cb7c347/scratchpad/artifact/assen.html', 'w').write(html)
open('gebogenassen_artifact.html', 'w').write(html); print(len(html))
