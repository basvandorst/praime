"""Zoombaar raster: lijst (1807) + volgende 2000 paren volgens dezelfde makerregel (paren uit de 99 oneven priemen <= 541, op product)."""
import json
rows = json.load(open('results/lijst_rows.json'))['rows']
def primes(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(3, n + 1) if s[i]]
P = primes(997)  # 167 oneven priemen onder 1000
allp = sorted((p * q, p, q) for i, p in enumerate(P) for q in P[i+1:])
P541 = [q for q in P if q <= 541]
oud = sorted((p * q, p, q) for i, p in enumerate(P541) for q in P541[i+1:])[:1807]
assert {m for m, p, q in oud} == {r[2] for r in rows}
oudset = {m for m, p, q in oud}
data = [[(p+q)//2, (q-p)//2, m, p, q, 0 if m in oudset else 1] for (m, p, q) in allp]
json.dump({'rows': data}, open('results/lijst_13861.json', 'w'))
MERS_P = [q for q in P if (q + 1) & q == 0]          # 3, 7, 31, 127
MERS_M = sorted(m for m, p, q in allp if (m + 1) & m == 0)  # 15, 511, 2047
extra = [[(p+8191)//2, (8191-p)//2, p*8191, p, 8191, 2] for p in P]
js_data = json.dumps(data, separators=(',', ':'))
js_extra = json.dumps(extra, separators=(',', ':'))
rsa = json.load(open('results/rsa_punten.json'))
paneel = open('results/rsa_paneel.svg').read()
js_rsa = json.dumps(rsa, separators=(',', ':'))

html = r'''<!doctype html>
<html lang="nl"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Semipriem zoomraster</title>
<style>
:root{--bg:#f7f6f2;--veld:#ffffff;--lijn:#e3e0d9;--lijn2:#c9c5bc;--lijn3:#9a968c;--ink:#1d1c1a;--ink2:#6b6862;--stip:#2a78d6;--stip2:#eb6834;--m2:#2c9a5b;--m3:#8a4fd3;--m5:#1aa0a8;--m7:#c2338f;--m13:#8d6a2f;--goud:#d9a300;--knop:#ecebe6;--rand:#d3d0c8;}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#161614;--veld:#1c1c1a;--lijn:#2a2a27;--lijn2:#3d3c38;--lijn3:#6a685f;--ink:#ecebe6;--ink2:#9b988f;--stip:#3987e5;--stip2:#d95926;--m2:#3fb26f;--m3:#a46ff0;--m5:#2cc0c9;--m7:#e04ea8;--m13:#b08a46;--goud:#f0b400;--knop:#262623;--rand:#3a3935;}}
:root[data-theme="dark"]{--bg:#161614;--veld:#1c1c1a;--lijn:#2a2a27;--lijn2:#3d3c38;--lijn3:#6a685f;--ink:#ecebe6;--ink2:#9b988f;--stip:#3987e5;--stip2:#d95926;--m2:#3fb26f;--m3:#a46ff0;--m5:#2cc0c9;--m7:#e04ea8;--m13:#b08a46;--goud:#f0b400;--knop:#262623;--rand:#3a3935;}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.45 "IBM Plex Sans",system-ui,sans-serif;padding:16px 16px 32px}
main{max-width:1200px;margin:0 auto}
h1{font-size:1.35rem;margin:0 0 2px}
p{margin:0 0 10px;color:var(--ink2);max-width:72ch}
.balk{display:flex;flex-wrap:wrap;gap:8px;align-items:center;margin:10px 0}
details.meer{margin:6px 0} details.meer summary{cursor:pointer;font-size:.9rem;color:var(--ink2);padding:4px 0} details.meer .balk{margin:6px 0 0}
button,input,select,label.sw{font:inherit;font-size:.9rem;padding:5px 10px;border:1px solid var(--rand);border-radius:6px;background:var(--knop);color:var(--ink)}
button{cursor:pointer} button:hover{border-color:var(--ink2)} button.aan{background:var(--stip);color:#fff;border-color:var(--stip)}
input{width:9.5em;background:var(--veld)}
label.sw{display:inline-flex;gap:6px;align-items:center;cursor:pointer}
.leg{display:inline-flex;gap:14px;align-items:center;font-size:.9rem;color:var(--ink2);margin-left:auto}
.leg i,.leg2 i{display:inline-block;width:12px;height:12px;border-radius:50%;margin-right:5px;vertical-align:-1px}
.leg2{font-size:.88rem;color:var(--ink2);gap:6px 14px;margin-top:0}
.kader{position:relative;border:1px solid var(--rand);border-radius:8px;background:var(--veld);overflow:hidden;height:min(78vh,900px);touch-action:none;cursor:grab}
.kader.sleep{cursor:grabbing}
svg{width:100%;height:100%;display:block;user-select:none}
.fijn line{stroke:var(--lijn);stroke-width:1;vector-effect:non-scaling-stroke}
.mid line{stroke:var(--lijn2);stroke-width:1;vector-effect:non-scaling-stroke}
.grof line{stroke:var(--lijn3);stroke-width:1;vector-effect:non-scaling-stroke}
.stip circle{fill:var(--stip)} .stip.n circle{fill:var(--stip2)} .stip:hover circle{fill:var(--ink)}
.kader .stip.pr circle{fill:var(--ink)!important} .kader .stip.pr text{fill:var(--veld)!important}
.kader[data-kleur="mers"] .stip.fa2 circle{fill:var(--m2)} .kader[data-kleur="mers"] .stip.fa3 circle{fill:var(--m3)} .kader[data-kleur="mers"] .stip.fa5 circle{fill:var(--m5)} .kader[data-kleur="mers"] .stip.fa7 circle{fill:var(--m7)} .kader[data-kleur="mers"] .stip.fa13 circle{fill:var(--m13)}
.ring2{display:none} .kader[data-kleur="mers"] .stip .ring2{display:block;fill:none;stroke-width:2;vector-effect:non-scaling-stroke} .stip.fr2 .ring2{stroke:var(--m2)} .stip.fr3 .ring2{stroke:var(--m3)} .stip.fr5 .ring2{stroke:var(--m5)} .stip.fr7 .ring2{stroke:var(--m7)}
.kader[data-kleur="mers"] .stip.mm circle{fill:var(--goud)} .kader[data-kleur="mers"] .stip.mm text{fill:#000}
.kader[data-kleur="log2"] .stip.j0 circle{fill:#5b00c8}.kader[data-kleur="log2"] .stip.j1 circle{fill:#2a3bff}.kader[data-kleur="log2"] .stip.j2 circle{fill:#0a7cff}.kader[data-kleur="log2"] .stip.j3 circle{fill:#00b4ff}.kader[data-kleur="log2"] .stip.j4 circle{fill:#00d9c8}.kader[data-kleur="log2"] .stip.j5 circle{fill:#00e06a}.kader[data-kleur="log2"] .stip.j6 circle{fill:#5cf000}.kader[data-kleur="log2"] .stip.j7 circle{fill:#b8f000}.kader[data-kleur="log2"] .stip.j8 circle{fill:#ffe400}.kader[data-kleur="log2"] .stip.j9 circle{fill:#ffb000}.kader[data-kleur="log2"] .stip.j10 circle{fill:#ff7a00}.kader[data-kleur="log2"] .stip.j11 circle{fill:#ff3c00}.kader[data-kleur="log2"] .stip.j12 circle{fill:#e8001f}.kader[data-kleur="log2"] .stip.j13 circle{fill:#a3003a} .kader[data-kleur="log2"] .stip.j4 text{fill:#000} .kader[data-kleur="log2"] .stip.j5 text{fill:#000} .kader[data-kleur="log2"] .stip.j6 text{fill:#000} .kader[data-kleur="log2"] .stip.j7 text{fill:#000} .kader[data-kleur="log2"] .stip.j8 text{fill:#000} .kader[data-kleur="log2"] .stip.j9 text{fill:#000} .kader[data-kleur="log2"] .stip.j10 text{fill:#000}
.kader[data-kleur="rsa"] .stip.hw circle{fill:#2c9a5b} .kader[data-kleur="rsa"] .stip.rw circle{fill:#d13b3b}
#gPlijn line{stroke:var(--ink2);stroke-width:1;vector-effect:non-scaling-stroke;opacity:.45} #gPlijn line.q{stroke-dasharray:4 3} #gPlijn text{fill:var(--ink);font-family:"IBM Plex Mono",ui-monospace,monospace;font-weight:600;paint-order:stroke;stroke:var(--veld);stroke-width:.25}
#gRsa{display:none} .kader[data-kleur="rsa"] #gRsa{display:block} #gRsa line{stroke:var(--ink);stroke-width:1.2;vector-effect:non-scaling-stroke;opacity:.55} #gRsa text{fill:var(--ink);font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:0.9px;paint-order:stroke;stroke:var(--veld);stroke-width:0.25px}
#gGebogen{display:none} .kader.gebogen #gGebogen{display:block} #gGebogen polyline{fill:none;stroke:#d9a300;stroke-width:1;vector-effect:non-scaling-stroke;opacity:.7} #gGebogen polyline.straal{stroke:#1aa0a8} #gGebogen text{fill:var(--ink2);font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:0.8px}
#gPad polyline{fill:none;stroke:var(--ink);stroke-width:1.4;vector-effect:non-scaling-stroke;opacity:.8;stroke-linejoin:round} #gPad .hyp{stroke:#d9a300;stroke-width:2;opacity:.9;stroke-dasharray:6 4} #gPad .pstart{fill:#2c9a5b;stroke:var(--veld);stroke-width:0.1} #gPad .peind{fill:#d13b3b;stroke:var(--veld);stroke-width:0.1}
.kader[data-kleur="volg"] .stip.wg circle{fill:#2c9a5b} .kader[data-kleur="volg"] .stip.wk circle{fill:#d13b3b} .kader[data-kleur="volg"] .stip.we circle{fill:#9a978f}
.kader[data-kleur="volgk"] .stip.kg circle{fill:#2c9a5b} .kader[data-kleur="volgk"] .stip.kk circle{fill:#d13b3b} .kader[data-kleur="volgk"] .stip.ke circle{fill:#9a978f}
.kader[data-kleur="gat"] .stip.gr circle{fill:#2c9a5b} .kader[data-kleur="gat"] .stip.rd circle{fill:#d13b3b} .kader[data-kleur="gat"] .stip.gl circle{fill:#9a978f}
.kader[data-kleur="dd"] .stip.d0 circle{fill:#c6dbef} .kader[data-kleur="dd"] .stip.d1 circle{fill:#6baed6} .kader[data-kleur="dd"] .stip.d2 circle{fill:#3182bd} .kader[data-kleur="dd"] .stip.d3 circle{fill:#08519c} .kader[data-kleur="dd"] .stip.d4 circle{fill:#08306b} .kader[data-kleur="dd"] .stip.d0 text,.kader[data-kleur="dd"] .stip.d1 text{fill:#000}
.kader[data-kleur="ratio"] .stip.v0 circle{fill:#fee6ce} .kader[data-kleur="ratio"] .stip.v1 circle{fill:#fdd0a2} .kader[data-kleur="ratio"] .stip.v2 circle{fill:#fdae6b} .kader[data-kleur="ratio"] .stip.v3 circle{fill:#fd8d3c} .kader[data-kleur="ratio"] .stip.v4 circle{fill:#e6550d} .kader[data-kleur="ratio"] .stip.v5 circle{fill:#a63603} .kader[data-kleur="ratio"] .stip.v0 text,.kader[data-kleur="ratio"] .stip.v1 text,.kader[data-kleur="ratio"] .stip.v2 text,.kader[data-kleur="ratio"] .stip.v3 text{fill:#000}
.kader[data-kleur="twin"] .stip.t0 circle{fill:#9a978f} .kader[data-kleur="twin"] .stip.t1 circle{fill:#f0b400} .kader[data-kleur="twin"] .stip.t1 text{fill:#000} .kader[data-kleur="twin"] .stip.t2 circle{fill:#2c9a5b}
.kader[data-kleur="cijfer"] .stip.c1 circle{fill:#2a78d6} .kader[data-kleur="cijfer"] .stip.c3 circle{fill:#eb6834} .kader[data-kleur="cijfer"] .stip.c7 circle{fill:#2c9a5b} .kader[data-kleur="cijfer"] .stip.c9 circle{fill:#8a4fd3} .kader[data-kleur="cijfer"] .stip.c5 circle{fill:#9a978f}
.kader .stip.mm .ring{fill:none;stroke:var(--ink);stroke-width:2.5;vector-effect:non-scaling-stroke;display:block} .ring{display:none}
.stip text{fill:#fff;font-family:"IBM Plex Mono",ui-monospace,monospace;font-weight:600;pointer-events:none;display:none}
.as text{fill:var(--ink2);font-family:"IBM Plex Mono",ui-monospace,monospace;display:none}
.kader[data-z="0"] .fijn{display:none} .kader[data-z="0"] .mid{display:none} .kader[data-z="0"] .as .l50{display:block}
.kader[data-z="1"] .fijn{display:none} .kader[data-z="1"] .as .l10{display:block}
.kader[data-z="2"] .as .l10{display:block}
.kader[data-z="3"] .as .l10{display:block} .kader[data-z="3"] .stip text{display:block}
.kader.geen-n .stip.n{display:none}
#hit{fill:none;stroke:var(--stip2);stroke-width:3;vector-effect:non-scaling-stroke;display:none}
.tip{position:absolute;pointer-events:none;background:var(--ink);color:var(--bg);font-size:.85rem;padding:4px 8px;border-radius:5px;white-space:nowrap;display:none;z-index:2}
.status{position:absolute;left:8px;bottom:6px;font-size:.8rem;color:var(--ink2);font-family:"IBM Plex Mono",ui-monospace,monospace;background:var(--veld);padding:1px 6px;border-radius:4px;opacity:.9}
.klein{font-size:.85rem}
.paneelkader{border:1px solid var(--rand);border-radius:8px;background:var(--veld);padding:6px}
.paneel{width:100%;height:auto;display:block} .paneel .veld{fill:var(--veld)} .paneel .lijn{stroke:var(--lijn2);stroke-width:1}
.paneel .as{fill:var(--ink2);font-family:"IBM Plex Mono",ui-monospace,monospace;font-size:11px} .paneel .aslabel{fill:var(--ink2);font-size:11px}
.paneel .band{fill:none;stroke:var(--ink);stroke-width:1.5;stroke-dasharray:6 4}
.paneel .veldstip{fill:var(--ink2);opacity:.35} .paneel .puz{fill:var(--stip)} .paneel .rsa{fill:var(--stip2);stroke:var(--ink);stroke-width:1}
</style></head><body><main>
<h1>Semipriem zoomraster</h1>
<p>Kolom = x, rij = y (rij 1 onderaan); welke grootheid op welke as staat kies je in de keuzelijst. Standaard staat het laagste getal op x en het hoogste op y (b &lt; a, p &lt; q), zodat alle stippen boven de diagonaal liggen. De andere volgorde maakt wiskundig geen verschil, het is dezelfde tabel gespiegeld in de diagonaal, maar het beeld kantelt. Elke stip is één regel a² − b² = p · q; zoom in en het getal verschijnt in de stip. Blauw: de geplakte lijst (1807 regels). Oranje: alle overige paren van oneven priemen onder 1000, samen 13 861 stippen (167 priemen, elk paar één keer). Kleur naar keuze: Mersenne‑factoren, grootte van m in banden per verdubbeling (1–128, 128–256, 256–512, …, elke band is een hyperbool‑strook a² − b² = constant), of alleen lijst/toegevoegd; verder een RSA‑beeld (welke methode goedkoper is, met de schaalvrije stralen van de 26 ontbonden RSA‑getallen) en het schaalvrije paneel onderaan. Bij Mersenne‑kleuring heeft elke Mersenne‑priem die als factor voorkomt een eigen kleur: 3, 7, 31 en 127 liggen in het veld en vormen vier rechte lijnen; 8191 = 2¹³ − 1 kun je als vijfde lijn bijschakelen, dan groeit het veld tot a ≈ 4600. Een stip met twee Mersenne‑factoren (21, 93, 217, 381, 889, 3937) krijgt de kleur van de grootste en een ring in de kleur van de kleinste. Goud met ring: het getal zelf is een Mersenne‑getal 2ᵏ − 1, dat komt drie keer voor: 15 = 3 · 5 (k = 4), 511 = 7 · 73 (k = 9) en 2047 = 23 · 89 (k = 11).</p>
<div class="balk">
  <button id="bIn" title="inzoomen">+</button><button id="bUit" title="uitzoomen">−</button><button id="bFit">alles</button>
  <select id="mode" title="welke grootheid op welke as">
    <optgroup label="gesorteerd: laagste op x, hoogste op y">
      <option value="ba" selected>a, b → x = b (klein), y = a (groot)</option>
      <option value="pq">p, q → x = p (klein), y = q (groot)</option></optgroup>
    <optgroup label="andersom: hoogste op x">
      <option value="ab">x = a, y = b</option>
      <option value="qp">x = q, y = p</option></optgroup>
    <optgroup label="de priemen zelf in een raster (zet 'alle priemen als stip' aan)">
      <option value="blok">priemen op volgorde in een vierkant blok (rij voor rij)</option>
      <option value="ulam">Ulam-spiraal: alle getallen in een spiraal, priemen als stip</option></optgroup></select>
  <label class="sw" title="de eerste N getallen van de lijst: oneven p · q (p < q priem) op volgorde van grootte: 15, 21, 33, 35, 39, …">aantal getallen <button id="nPmin" type="button" style="padding:2px 8px">−</button><input id="nP" type="number" min="1" max="10000" value="1807" style="width:5.5em;padding:2px 6px"><button id="nPplus" type="button" style="padding:2px 8px">+</button> <span id="nPinfo" class="klein" style="color:var(--ink2)"></span></label>
  <label class="sw" title="de gekozen priemgetallen (aantal hierboven) zelf als zwarte stip: p = a² − b² met b = a − 1, dus (a, b) = ((p+1)/2, (p−1)/2); in de p/q-weergave op (1, p). 2 ligt niet op het rooster."><input type="checkbox" id="nPr" style="width:auto;padding:0"> ook de echte priemgetallen 3, 5, 7, … als stip (de eerste N)</label>
  <input id="zoek" placeholder="zoek m, of a,b" inputmode="numeric"><button id="bZoek">zoek</button>
  </div>
<div class="balk leg2" id="legRsa" hidden><span><i style="background:#2c9a5b"></i>hyperbool wint: d + 1 ≤ √p</span><span><i style="background:#d13b3b"></i>rho wint: √p &lt; d + 1</span><span><i style="background:#9a978f;border-radius:0;height:3px;vertical-align:3px"></i>straal b/a = (r − 1)/(r + 1) van een RSA‑getal</span><span class="klein" style="color:var(--ink2)">kosten: hyperbool d + 1 stappen, Pollard‑rho ≈ √p; de stralen zijn schaalvrij en laten zien waar RSA‑sleutels in dit veld zouden liggen</span></div>
<div class="balk leg2" id="legVolg" hidden><span><i style="background:#2c9a5b"></i>volgende stip rechts heeft een groter getal</span><span><i style="background:#d13b3b"></i>kleiner getal</span><span><i style="background:#9a978f"></i>laatste van de rij</span><span class="klein" style="color:var(--ink2)">vergelijkt m met de eerstvolgende stip in dezelfde rij (zelfde y)</span></div>
<div class="balk leg2" id="legVolgk" hidden><span><i style="background:#2c9a5b"></i>volgende stip erboven heeft een groter getal</span><span><i style="background:#d13b3b"></i>kleiner getal</span><span><i style="background:#9a978f"></i>bovenste van de kolom</span><span class="klein" style="color:var(--ink2)">vergelijkt m met de eerstvolgende stip in dezelfde kolom (zelfde x)</span></div>
<div class="balk leg2" id="legGat" hidden><span><i style="background:#2c9a5b"></i>gat rechts groter dan links</span><span><i style="background:#d13b3b"></i>gat rechts kleiner</span><span><i style="background:#9a978f"></i>gelijk, of eerste/laatste van de rij</span><span class="klein" style="color:var(--ink2)">gat = afstand tot de volgende stip in dezelfde rij (zelfde y)</span></div>
<div class="balk leg2" id="legDd" hidden><span><i style="background:#c6dbef"></i>d = 0</span><span><i style="background:#6baed6"></i>d = 1</span><span><i style="background:#3182bd"></i>d = 2 … 4</span><span><i style="background:#08519c"></i>d = 5 … 16</span><span><i style="background:#08306b"></i>d ≥ 17</span><span class="klein" style="color:var(--ink2)">d = aantal Fermat‑stappen vanaf ⌈√m⌉ tot a</span></div>
<div class="balk leg2" id="legRatio" hidden><span><i style="background:#fee6ce"></i>q/p < 1,1</span><span><i style="background:#fdd0a2"></i>1,1 – 1,5</span><span><i style="background:#fdae6b"></i>1,5 – 2</span><span><i style="background:#fd8d3c"></i>2 – 4</span><span><i style="background:#e6550d"></i>4 – 10</span><span><i style="background:#a63603"></i>≥ 10</span><span class="klein" style="color:var(--ink2)">stralen vanuit de oorsprong: b/a = (r − 1)/(r + 1)</span></div>
<div class="balk leg2" id="legTwin" hidden><span><i style="background:#9a978f"></i>geen van beide</span><span><i style="background:#f0b400"></i>één factor is tweelinglid</span><span><i style="background:#2c9a5b"></i>beide factoren tweelinglid</span><span class="klein" style="color:var(--ink2)">tweelinglid = p ± 2 is ook priem</span></div>
<div class="balk leg2" id="legCijfer" hidden><span><i style="background:#2a78d6"></i>…1</span><span><i style="background:#eb6834"></i>…3</span><span><i style="background:#2c9a5b"></i>…7</span><span><i style="background:#8a4fd3"></i>…9</span><span><i style="background:#9a978f"></i>…5 (factor 5)</span><span class="klein" style="color:var(--ink2)">laatste cijfer van m = p · q</span></div>
<div class="balk leg2" id="legLog2"><span><i style="background:#5b00c8"></i>1–128</span><span><i style="background:#2a3bff"></i>128–256</span><span><i style="background:#0a7cff"></i>256–512</span><span><i style="background:#00b4ff"></i>512–1 024</span><span><i style="background:#00d9c8"></i>1 024–2 048</span><span><i style="background:#00e06a"></i>2 048–4 096</span><span><i style="background:#5cf000"></i>4 096–8 192</span><span><i style="background:#b8f000"></i>8 192–16 384</span><span><i style="background:#ffe400"></i>16 384–32 768</span><span><i style="background:#ffb000"></i>32 768–65 536</span><span><i style="background:#ff7a00"></i>65 536–131 072</span><span><i style="background:#ff3c00"></i>131 072–262 144</span><span><i style="background:#e8001f"></i>262 144–524 288</span><span><i style="background:#a3003a"></i>524 288–1 048 576</span><span class="klein" style="color:var(--ink2)">banden van m = a² − b², per verdubbeling</span></div>
<div class="balk leg2" id="legMers" hidden><span><i style="background:var(--stip)"></i>lijst</span><span><i style="background:var(--stip2)"></i>toegevoegd</span>
  <span><i style="background:var(--m2)"></i>factor 3 = 2² − 1</span><span><i style="background:var(--m3)"></i>7 = 2³ − 1</span><span><i style="background:var(--m5)"></i>31 = 2⁵ − 1</span><span><i style="background:var(--m7)"></i>127 = 2⁷ − 1</span><span><i style="background:var(--m13)"></i>8191 = 2¹³ − 1</span>
  <span><i style="background:var(--goud);box-shadow:0 0 0 2px var(--ink)"></i>getal zelf 2ᵏ − 1</span>
  <span class="klein" style="color:var(--ink2)">2¹⁷ − 1 = 131 071 en hoger (2¹⁹, 2³¹, 2⁶¹, 2⁸⁹, 2¹⁰⁷, 2¹²⁷) vallen buiten het veld</span>
</div>
<details class="meer"><summary>meer opties (telling, kleur, 8191, priemlijnen, pad, gebogen raster)</summary>
<div class="balk">
  <select id="telling" title="telling van de p- en q-as (in de a/b-weergave altijd gewoon)">
    <option value="n" selected>telling: gewoon (as = het getal zelf)</option>
    <option value="oneven">telling: oneven (1→1, 3→2, 5→3, 7→4, 9→5 …; even kolommen weg)</option>
    <option value="priem">telling: priemen (3→1, 5→2, 7→3, 11→4 …; alleen priemkolommen)</option></select>
  <label class="sw"><input type="checkbox" id="cN" checked style="width:auto;padding:0"> extra tonen</label>
  <select id="kleur" title="kleur van de stippen">
    <option value="mers">kleur: Mersenne‑factoren</option>
    <option value="log2" selected>kleur: grootte van m (banden 2ᵏ)</option>
    <option value="lijst">kleur: lijst / toegevoegd</option>
    <option value="volg">kleur: volgende getal in de rij groter (groen) of kleiner (rood)</option>
    <option value="volgk">kleur: volgende getal in de kolom (erboven) groter of kleiner</option>
    <option value="gat">kleur: gat naar rechts groter (groen) of kleiner (rood) dan naar links</option>
    <option value="dd">kleur: Fermat‑afstand d = a − ⌈√m⌉</option>
    <option value="ratio">kleur: verhouding q / p</option>
    <option value="twin">kleur: priemtweeling als factor</option>
    <option value="cijfer">kleur: laatste cijfer van m</option>
    <option value="rsa">kleur: RSA‑beeld, hyperbool of rho goedkoper + stralen van de 26 RSA‑getallen</option></select>
  <label class="sw"><input type="checkbox" id="c13" style="width:auto;padding:0"> 8191 = 2¹³ − 1 als factor erbij (167 stippen, veld 5× groter)</label>
  <label class="sw" title="elke priem is in dit raster een lijn: alle paren met factor p liggen op a − b = p, met factor q op a + b = q; in de p/q-weergave de kolom p en de rij q"><input type="checkbox" id="plijn" style="width:auto;padding:0"> priemlijnen met label (a − b = p, a + b = q)</label>
  </div>
<div class="balk" id="padbalk">
  <label class="sw"><input type="checkbox" id="padAan" style="width:auto;padding:0"> pad tekenen</label>
  <select id="padVolg" title="volgorde van het pad">
    <option value="m">volgorde: op grootte m (15 → 21 → 33 → 35 → …)</option>
    <option value="p">volgorde: priem p vast, q oplopend (3·5, 3·7, 3·11, … dan 5·7, 5·11, …)</option>
    <option value="q">volgorde: priem q vast, p oplopend (3·5, 3·7, 5·7, 3·11, 5·11, 7·11, …)</option>
    <option value="a">volgorde: kolom a oplopend, daarbinnen b</option></select>
  <label class="sw">lijnen <input id="padN" type="number" min="1" max="10000" value="300" style="width:6.5em;padding:2px 6px"></label>
  <button id="padBegin">vanaf begin</button><button id="padRnd">willekeurige start</button>
  <label class="sw"><input type="checkbox" id="padHyp" checked style="width:auto;padding:0"> hyperbolen a² − b² = m<sub>start</sub> en m<sub>eind</sub></label>
  <label class="sw"><input type="checkbox" id="gebogen" style="width:auto;padding:0"> gebogen raster: hyperbolen a² − b² = k en stralen q/p = c</label>
  <span id="padInfo" class="klein" style="color:var(--ink2)"></span>
</div>
</details>
<div class="kader" id="kader" data-z="0" data-kleur="log2">
  <svg id="svg" xmlns="http://www.w3.org/2000/svg"><g id="wereld"><rect id="veld" fill="var(--veld)"/><g class="fijn" id="gFijn"></g><g class="mid" id="gMid"></g><g class="grof" id="gGrof"></g><g class="as" id="gAs"></g><g id="gGebogen"></g><g id="gPlijn"></g><g id="gStip"></g><g id="gRsa"></g><g id="gPad"></g><circle id="hit" r="0.9"/></g></svg>
  <div class="tip" id="tip"></div><div class="status" id="status">muiswiel = zoomen, slepen = verschuiven</div>
</div>
<h2 style="font-size:1.1rem;margin:28px 0 4px">Schaalvrij: waar de RSA‑getallen liggen</h2>
<p>Het raster hierboven stopt bij m ≈ 10⁶; een RSA‑sleutel heeft 100 tot 270 cijfers. Twee grootheden zijn schaalvrij en zetten beide op één kaart: de grootte van m (horizontaal, in cijfers) en de verhouding r − 1 = (q − p)/p (verticaal, logaritmisch). Elke grijze stip is een regel uit het veld, de oranje stippen zijn de 26 ontbonden RSA‑getallen, blauw de zeven puzzelrijen. De lijn is de hyperboolband uit ronde 16: daaronder is de hyperbool (d stappen) goedkoper dan Pollard‑rho (√p stappen). In het kleine veld ligt bijna alles onder die lijn, bij RSA‑formaat ligt geen enkel getal erin: de band is daar 10¹⁰ tot 10³¹ keer te smal.</p>
<div class="paneelkader">__PANEEL__</div>
<p class="klein" style="margin-top:8px">Pad: vink "pad tekenen" aan; de lijn verbindt de stippen in de gekozen volgorde, groen = start, rood = einde, maximaal 10 000 lijnstukken. "Willekeurige start" kiest een ander beginpunt. Zoeken: typ een getal m (bijvoorbeeld 2047) of een coördinaat zoals 10,7. Dubbelklik op het raster zoomt in op die plek. De drie gouden stippen hebben een ring die ook uitgezoomd zichtbaar blijft.</p>
<script>
const BASIS=__DATA__, EXTRA=__EXTRA__, RSA=__RSA__, PRIMES=__PRIMES__; let D=BASIS;
const SEMI=(()=>{const N=200000, spf=new Uint32Array(N+1), out=[]; for(let i=2;i<=N;i++){ if(!spf[i]){ for(let j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i; } }
  for(let m=9;m<=N;m+=2){ const p=spf[m]; const q=m/p; if(q>p && q===Math.floor(q) && spf[q]===q) out.push([ (p+q)/2, (q-p)/2, m, p, q ]); } return out;})();
const OUD=new Set(BASIS.filter(r=>r[5]===0).map(r=>r[2]));
const ALLP=(()=>{const N=1000000, s=new Uint8Array(N+1), out=[]; for(let i=3;i<=N;i+=2){ if(!s[i]){ out.push(i); if(i*i<=N) for(let j=i*i;j<=N;j+=2*i) s[j]=1; } } return out;})(); const PR=new Set(ALLP); const MEXP={3:2,7:3,31:5,127:7,8191:13}; const MP=Object.keys(MEXP).map(Number);
const svg=document.getElementById('svg'),kader=document.getElementById('kader'),wereld=document.getElementById('wereld');
const tip=document.getElementById('tip'),status=document.getElementById('status'),hit=document.getElementById('hit');
let mode='ba', Nx, Ny, vb={x:0,y:0,w:1,h:1}; let padStart=0;
const S='http://www.w3.org/2000/svg', el=(t,a)=>{const e=document.createElementNS(S,t);for(const k in a)e.setAttribute(k,a[k]);return e;};
const IDX={a:0,b:1,p:3,q:4}; let TEL='n'; const pqmode=()=>mode==='pq'||mode==='qp'; const PIDX=new Map(PRIMES.map((p,i)=>[p,i+1]));
function pIdx(v){ // rangnummer van v onder de oneven priemen, lineair geïnterpoleerd tussen priemen (voor krommen en stralen)
  if(v<3) return v/3; const n=PRIMES.length; if(v>=PRIMES[n-1]) return n+(v-PRIMES[n-1])/6; let lo=0,hi=n-1; while(hi-lo>1){const mid=(lo+hi)>>1; if(PRIMES[mid]<=v)lo=mid; else hi=mid;} return lo+1+(v-PRIMES[lo])/(PRIMES[hi]-PRIMES[lo]);}
function pInv(k){ if(k<=1) return 3*k; const n=PRIMES.length; if(k>=n) return PRIMES[n-1]+(k-n)*6; const i=Math.floor(k); return PRIMES[i-1]+(k-i)*(PRIMES[i]-PRIMES[i-1]);}
const T=v=>!pqmode()?v:TEL==='oneven'?(v+1)/2:TEL==='priem'?(PIDX.get(v)??pIdx(v)):v, Ti=k=>!pqmode()?k:TEL==='oneven'?2*k-1:TEL==='priem'?(Number.isInteger(k)&&k>=1&&k<=PRIMES.length?PRIMES[k-1]:pInv(k)):k, tr=xy=>[T(xy[0]),T(xy[1])];
const layout=()=>mode==='blok'||mode==='ulam';
function ulamXY(n){ // positie van n (n >= 1) in de Ulam-spiraal, 1 in de oorsprong
  if(n===1) return [0,0]; const k=Math.ceil((Math.sqrt(n)-1)/2); let t=2*k+1, m=t*t; t-=1;
  if(n>=m-t) return [k-(m-n),-k]; m-=t; if(n>=m-t) return [-k,-k+(m-n)]; m-=t; if(n>=m-t) return [-k+(m-n),k]; return [k,k-(m-n-t)];}
function coords(r){ if(layout()) return [r[6],r[7]]; return tr([r[IDX[mode[0]]],r[IDX[mode[1]]]]);}
function bouw(){
  const xs=D.map(r=>coords(r)[0]), ys=D.map(r=>coords(r)[1]);
  Nx=Math.max(...xs)+2; Ny=Math.max(...ys)+2;
  document.getElementById('veld').setAttribute('width',Nx);document.getElementById('veld').setAttribute('height',Ny);
  const groot=Math.max(Nx,Ny); const LS=groot<=1200?10:groot<=12000?100:groot<=120000?1000:10000;
  for(const [id,stap] of [['gFijn',1],['gMid',10],['gGrof',100]]){
    const g=document.getElementById(id); g.innerHTML=''; if(stap*3000<groot) continue;
    for(let i=0;i<=Nx;i+=stap){ if(stap===1&&(i%10===0))continue; if(stap===10&&(i%100===0))continue; g.appendChild(el('line',{x1:i,y1:0,x2:i,y2:Ny})); }
    for(let j=0;j<=Ny;j+=stap){ if(stap===1&&(j%10===0))continue; if(stap===10&&(j%100===0))continue; const y=Ny-j; g.appendChild(el('line',{x1:0,y1:y,x2:Nx,y2:y})); }
  }
  const ga=document.getElementById('gAs'); ga.innerHTML='';
  for(let i=LS;i<Nx;i+=LS){ const t=el('text',{x:i-0.5,y:Ny+0.9,'text-anchor':'middle','font-size':0.7*LS/10,class:i%50?'l10':'l50'});t.textContent=i;ga.appendChild(t);
    const t2=el('text',{x:i-0.5,y:-0.3,'text-anchor':'middle','font-size':0.7*LS/10,class:i%50?'l10':'l50'});t2.textContent=i;ga.appendChild(t2);}
  for(let j=LS;j<Ny;j+=LS){ const t=el('text',{x:-0.3,y:Ny-j+0.75,'text-anchor':'end','font-size':0.7*LS/10,class:j%50?'l10':'l50'});t.textContent=j;ga.appendChild(t);
    const t2=el('text',{x:Nx+0.3,y:Ny-j+0.75,'text-anchor':'start','font-size':0.7*LS/10,class:j%50?'l10':'l50'});t2.textContent=j;ga.appendChild(t2);}
  const gs=document.getElementById('gStip'); gs.innerHTML='';
  D.forEach((r,i)=>{const [x,y]=coords(r); const eq=MEXP[r[4]], ep=MEXP[r[3]], mm=((r[2]+1)&r[2])===0;
    const dd=r[0]-Math.ceil(Math.sqrt(r[2])), rt=r[4]/r[3], tw=(PR.has(r[3]-2)||PR.has(r[3]+2)?1:0)+(PR.has(r[4]-2)||PR.has(r[4]+2)?1:0);
    let cls='stip'+(r[5]===1?' n':'')+(r[5]===3?' pr':'')+(mm?' mm':'')+' j'+Math.max(0,Math.floor(Math.log2(r[2]))-6)+' d'+(dd===0?0:dd===1?1:dd<=4?2:dd<=16?3:4)+' v'+(rt<1.1?0:rt<1.5?1:rt<2?2:rt<4?3:rt<10?4:5)+' t'+tw+' c'+(r[2]%10)+((dd+1)<=Math.sqrt(r[3])?' hw':' rw'); if(eq) cls+=' fa'+eq; else if(ep) cls+=' fa'+ep; if(eq&&ep) cls+=' fr'+ep;
    const g=el('g',{class:cls,'data-i':i});
    g.appendChild(el('circle',{cx:x-0.5,cy:Ny-y+0.5,r:0.46}));
    if(eq&&ep) g.appendChild(el('circle',{cx:x-0.5,cy:Ny-y+0.5,r:0.62,class:'ring2'}));
    if(mm) g.appendChild(el('circle',{cx:x-0.5,cy:Ny-y+0.5,r:0.75,class:'ring'}));
    const t=el('text',{x:x-0.5,y:Ny-y+0.5,'text-anchor':'middle','dominant-baseline':'central','font-size':r[2]<1000?0.36:(r[2]<10000?0.3:(r[2]<100000?0.25:0.21))});t.textContent=r[2];g.appendChild(t);gs.appendChild(g);});
  const rijen=new Map(); gs.querySelectorAll('.stip').forEach(g=>{const r=D[+g.dataset.i]; const [x,y]=coords(r); if(!rijen.has(y))rijen.set(y,[]); rijen.get(y).push([x,g]);});
  for(const lijst of rijen.values()){ lijst.sort((u,v)=>u[0]-v[0]);
    lijst.forEach(([x,g],i)=>{ let c='gl'; if(i>0&&i<lijst.length-1){const l=x-lijst[i-1][0], rr=lijst[i+1][0]-x; c=rr>l?'gr':rr<l?'rd':'gl';} g.classList.add(c);
      const m=D[+g.dataset.i][2]; g.classList.add(i<lijst.length-1?(D[+lijst[i+1][1].dataset.i][2]>m?'wg':'wk'):'we'); }); }
  const kols=new Map(); gs.querySelectorAll('.stip').forEach(g=>{const r=D[+g.dataset.i]; const [x,y]=coords(r); if(!kols.has(x))kols.set(x,[]); kols.get(x).push([y,g]);});
  for(const lijst of kols.values()){ lijst.sort((u,v)=>u[0]-v[0]);
    lijst.forEach(([y,g],i)=>{ const m=D[+g.dataset.i][2]; g.classList.add(i<lijst.length-1?(D[+lijst[i+1][1].dataset.i][2]>m?'kg':'kk'):'ke'); }); }
  const gr=document.getElementById('gRsa'); gr.innerHTML='';
  if(!layout()) RSA.forEach(o=>{const r=1+o.r1; let dx,dy; if(mode==='ab'){dx=1;dy=o.r1/(2+o.r1);} else if(mode==='ba'){dx=o.r1/(2+o.r1);dy=1;} else if(mode==='pq'){dx=1;dy=r;} else {dx=r;dy=1;}
    const t=Math.min(Ti(Nx)/dx, Ti(Ny)/dy); const [x1,y1]=tr([dx*t,dy*t]);
    gr.appendChild(el('line',{x1:0,y1:Ny,x2:x1,y2:Ny-y1}));
    const lab=el('text',{x:x1*0.985,y:Ny-y1*0.985,'text-anchor':x1>=Nx-0.01?'end':'middle','dominant-baseline':y1>=Ny-0.01?'hanging':'auto'}); lab.textContent=o.naam; lab.setAttribute('transform',`rotate(${-Math.atan2(dy,dx)*180/Math.PI} ${x1*0.985} ${Ny-y1*0.985})`); gr.appendChild(lab);});
  tekenPriemlijnen(); hit.style.display='none'; fit(); if(document.getElementById('gPad')) tekenPad(); if(document.getElementById('gGebogen')) tekenGebogen();
}
function zet(){svg.setAttribute('viewBox',`${vb.x} ${vb.y} ${vb.w} ${vb.h}`);
  const px=svg.clientWidth/vb.w; kader.dataset.z=px<3?0:px<9?1:px<16?2:3;}
function fit(){const W=svg.clientWidth,H=svg.clientHeight; const w=Nx+4,h=Ny+4; const s=Math.max(w/W,h/H); vb={w:W*s,h:H*s,x:0,y:0}; vb.x=-2-(vb.w-w)/2; vb.y=-2-(vb.h-h)/2; zet();}
function zoomOp(fx,fy,factor){ // fx,fy in wereld-coördinaten
  const nw=Math.min(Math.max(vb.w/factor,6),(Nx+4)*3); const f=nw/vb.w; vb.x=fx-(fx-vb.x)*f; vb.y=fy-(fy-vb.y)*f; vb.w*=f; vb.h*=f; zet();}
function wpt(ev){const r=svg.getBoundingClientRect(); return [vb.x+(ev.clientX-r.left)/r.width*vb.w, vb.y+(ev.clientY-r.top)/r.height*vb.h];}
svg.addEventListener('wheel',ev=>{ev.preventDefault(); const [fx,fy]=wpt(ev); zoomOp(fx,fy,ev.deltaY<0?1.25:0.8);},{passive:false});
svg.addEventListener('dblclick',ev=>{const [fx,fy]=wpt(ev); zoomOp(fx,fy,2.5);});
let ptrs=new Map(), last=null, pinch=null;
svg.addEventListener('pointerdown',ev=>{svg.setPointerCapture(ev.pointerId); ptrs.set(ev.pointerId,[ev.clientX,ev.clientY]); last=[ev.clientX,ev.clientY]; kader.classList.add('sleep');
  if(ptrs.size===2){const a=[...ptrs.values()]; pinch={d:Math.hypot(a[0][0]-a[1][0],a[0][1]-a[1][1])};}});
svg.addEventListener('pointermove',ev=>{
  if(ptrs.has(ev.pointerId)){ptrs.set(ev.pointerId,[ev.clientX,ev.clientY]);
    if(ptrs.size===2&&pinch){const a=[...ptrs.values()]; const d=Math.hypot(a[0][0]-a[1][0],a[0][1]-a[1][1]); const m={clientX:(a[0][0]+a[1][0])/2,clientY:(a[0][1]+a[1][1])/2}; const [fx,fy]=wpt(m); zoomOp(fx,fy,d/pinch.d); pinch.d=d; return;}
    const r=svg.getBoundingClientRect(); vb.x-=(ev.clientX-last[0])/r.width*vb.w; vb.y-=(ev.clientY-last[1])/r.height*vb.h; last=[ev.clientX,ev.clientY]; zet(); }
  const [fx,fy]=wpt(ev); const cx=Math.floor(fx)+1, cy=Ny-Math.floor(fy); const lab=layout()?['kolom','rij']:[mode[0],mode[1]];
  if(cx>=1&&cx<=Nx&&cy>=1&&cy<=Ny){ let extra=''; if(mode==='ab')extra=`  →  ${cx}² − ${cy}² = ${cx*cx-cy*cy}`; if(mode==='ba')extra=`  →  ${cy}² − ${cx}² = ${cy*cy-cx*cx}`; if(pqmode())extra=`  →  p · q = ${Ti(cx)*Ti(cy)}`;
    status.textContent=(TEL!=='n'&&pqmode())?`${lab[0]} = ${Ti(cx)} (${TEL==='priem'?'priem':'nr'} ${cx}), ${lab[1]} = ${Ti(cy)} (${TEL==='priem'?'priem':'nr'} ${cy})`+extra:`${lab[0]} = ${cx}, ${lab[1]} = ${cy}`+extra; }
  const g=ev.target.closest('.stip'); if(g){const r=D[+g.dataset.i]; const k=kader.getBoundingClientRect(); tip.style.display='block'; tip.style.left=(ev.clientX-k.left+12)+'px'; tip.style.top=(ev.clientY-k.top-30)+'px';
    const mp=[r[3],r[4]].filter(v=>MEXP[v]).map(v=>`${v} = 2^${MEXP[v]} − 1`), mm=((r[2]+1)&r[2])===0; tip.textContent=r[5]===3?`priem ${r[2]} = ${r[0]}² − ${r[1]}²  (${r[0]} − ${r[1]} = 1)`:`${r[0]}² − ${r[1]}² = ${r[2]} = ${r[3]} · ${r[4]}  · d = ${r[0]-Math.ceil(Math.sqrt(r[2]))}, q/p = ${(r[4]/r[3]).toFixed(2)}${r[5]===0?'  (lijst)':''}${mp.length?'  · Mersenne‑priem '+mp.join(' en '):''}${mm?'  · zelf 2^'+Math.log2(r[2]+1)+' − 1':''}`;} else tip.style.display='none';
});
const los=ev=>{ptrs.delete(ev.pointerId); if(ptrs.size<2)pinch=null; if(!ptrs.size)kader.classList.remove('sleep');};
svg.addEventListener('pointerup',los); svg.addEventListener('pointercancel',los); svg.addEventListener('pointerleave',()=>{tip.style.display='none';});
document.getElementById('bIn').onclick=()=>zoomOp(vb.x+vb.w/2,vb.y+vb.h/2,1.6);
document.getElementById('bUit').onclick=()=>zoomOp(vb.x+vb.w/2,vb.y+vb.h/2,1/1.6);
document.getElementById('bFit').onclick=fit;
document.getElementById('mode').onchange=e=>{mode=e.target.value;kies();};
document.getElementById('telling').onchange=e=>{TEL=e.target.value; if(TEL!=='n'&&!pqmode()){mode='pq'; document.getElementById('mode').value='pq';} bouw(); status.textContent=TEL==='oneven'?'oneven telling: as-getal k staat voor p of q = 2k − 1 (9 staat op 5); even kolommen en rijen zijn weg':TEL==='priem'?'priemtelling: as-getal k staat voor de k-de oneven priem (1 = 3, 2 = 5, 3 = 7, 4 = 11 …); alleen priemkolommen en -rijen':'gewone telling';};
document.getElementById('cN').onchange=e=>kader.classList.toggle('geen-n',!e.target.checked);
document.getElementById('kleur').onchange=e=>{const v=e.target.value; kader.dataset.kleur=v; for(const [id,k] of [['legLog2','log2'],['legRsa','rsa'],['legVolg','volg'],['legVolgk','volgk'],['legGat','gat'],['legDd','dd'],['legRatio','ratio'],['legTwin','twin'],['legCijfer','cijfer']]) document.getElementById(id).hidden=v!==k; document.getElementById('legMers').hidden=!(v==='mers'||v==='lijst');};
function kies(){const inp=document.getElementById('nP'); let n=Math.round(+inp.value||1807); n=Math.max(1,Math.min(10000,n)); inp.value=n;
  let B=SEMI.slice(0,n).map(r=>[r[0],r[1],r[2],r[3],r[4],OUD.has(r[2])?0:1]); let qmax=0; for(const r of B) if(r[4]>qmax) qmax=r[4]; if(document.getElementById('c13').checked) B=B.concat(EXTRA.filter(r=>r[3]<=qmax));
  let mmax=0; for(const r of B) if(r[2]>mmax) mmax=r[2]; const PRS=[]; if(document.getElementById('nPr').checked){ for(const p of ALLP.slice(0,n)) PRS.push([(p+1)/2,(p-1)/2,p,1,p,3]); } if(layout()){ if(!PRS.length){ for(const p of ALLP.slice(0,n)) PRS.push([(p+1)/2,(p-1)/2,p,1,p,3]); document.getElementById('nPr').checked=true; }
    if(mode==='blok'){ const W=Math.ceil(Math.sqrt(PRS.length)); PRS.forEach((r,k)=>{r[6]=k%W+1; r[7]=W-Math.floor(k/W);}); }
    else { let K=0; PRS.forEach(r=>{const [x,y]=ulamXY(r[2]); r[6]=x; r[7]=y; K=Math.max(K,Math.abs(x),Math.abs(y));}); PRS.forEach(r=>{r[6]+=K+1; r[7]+=K+1;}); }
    D=PRS; } else D=B.concat(PRS); padStart=0;
  document.getElementById('nPinfo').textContent=`${n} getallen: ${B[0][2]} … ${B[Math.min(n,B.length)-1][2]} (grootste priemfactor ${qmax})`+(PRS.length?` · ${PRS.length} priemgetallen als stip: 3 … ${PRS[PRS.length-1][2]}`:''); bouw();}
document.getElementById('c13').onchange=kies; let kiesT=null; const kiesLater=()=>{clearTimeout(kiesT); kiesT=setTimeout(kies,250);};
document.getElementById('nP').addEventListener('input',kiesLater); document.getElementById('nP').addEventListener('change',kiesLater); document.getElementById('nP').addEventListener('keydown',e=>{if(e.key==='Enter'){clearTimeout(kiesT);kies();}});
document.getElementById('nPr').onchange=kies;
document.getElementById('nPmin').onclick=()=>{const i=document.getElementById('nP'); i.value=Math.max(2,(+i.value||167)-1); kies();}; document.getElementById('nPplus').onclick=()=>{const i=document.getElementById('nP'); i.value=Math.min(PRIMES.length,(+i.value||167)+1); kies();};
function zoek(){const s=document.getElementById('zoek').value.trim(); let r=null;
  if(/^\d+\s*[,; ]\s*\d+$/.test(s)){const [u,v]=s.split(/[,; ]+/).map(Number); r=D.find(q=>coords(q)[0]===u&&coords(q)[1]===v)||D.find(q=>q[0]===u&&q[1]===v)||D.find(q=>q[3]===u&&q[4]===v);}
  else if(/^\d+$/.test(s)){const m=+s; r=D.find(q=>q[2]===m);}
  if(!r){ let uitleg=''; if(/^\d+$/.test(s)){const m=+s, k=ALLP.indexOf(m)+1; if(k) uitleg=` — ${m} is een priemgetal (nr ${k}); ${document.getElementById('nPr').checked?'zet "aantal getallen" op minstens '+k:'zet "echte priemgetallen als stip" aan en "aantal getallen" op minstens '+k}`; else if(m%2===1&&m>1){ let f=0; for(let d=3;d*d<=m;d+=2){ if(m%d===0){f=d;break;} } if(f){const g=m/f; const idx=SEMI.findIndex(r=>r[2]===m); uitleg=idx>=0?` — ${m} = ${f} · ${g} is nummer ${idx+1} van de lijst; zet "aantal getallen" op minstens ${idx+1}`:` — ${m} = ${f} · ${g} is geen product van twee verschillende priemen`;} } else if(m%2===0) uitleg=' — even getallen liggen niet in dit veld'; }
    status.textContent='niet gevonden: '+s+uitleg; return;}
  const [x,y]=coords(r); const W=svg.clientWidth,H=svg.clientHeight; vb.w=W/40; vb.h=H/40; vb.x=x-0.5-vb.w/2; vb.y=Ny-y+0.5-vb.h/2; zet();
  hit.setAttribute('cx',x-0.5); hit.setAttribute('cy',Ny-y+0.5); hit.style.display='block';
  status.textContent=`${r[0]}² − ${r[1]}² = ${r[2]} = ${r[3]} · ${r[4]}`;}
document.getElementById('bZoek').onclick=zoek; document.getElementById('zoek').addEventListener('keydown',e=>{if(e.key==='Enter')zoek();});
function kromme(fn){ // fn(t) -> [a,b] of null; tekent in huidige assen
  const pp=[]; for(let t=0;t<=4000;t+=0.5){ const ab=fn(t); if(!ab)break; const [aa,bb]=ab; const [x,y]=tr(mode==='ab'?[aa,bb]:mode==='ba'?[bb,aa]:mode==='pq'?[aa-bb,aa+bb]:[aa+bb,aa-bb]); if(x>Nx+1||y>Ny+1||x<0||y<0){ if(pp.length)break; else continue;} pp.push(`${x-0.5},${Ny-y+0.5}`);} return pp.join(' ');}
function tekenGebogen(){const g=document.getElementById('gGebogen'); g.innerHTML=''; if(!document.getElementById('gebogen').checked||layout())return;
  const mmax=(mode==='ab'||mode==='ba')?(Nx*Nx+Ny*Ny):Nx*Ny;
  for(let k=16;k<=mmax;k*=2){ const pts=kromme(t=>[Math.sqrt(k+t*t),t]); if(pts){g.appendChild(el('polyline',{points:pts})); const [a0]=[Math.sqrt(k)]; const [x,y]=tr(mode==='ab'?[a0,0]:mode==='ba'?[0,a0]:mode==='pq'?[a0,a0]:[a0,a0]); const tx=el('text',{x:x+0.3,y:Ny-y-0.3}); tx.textContent='m='+k; g.appendChild(tx);} }
  for(const c of [1.05,1.1,1.2,1.5,2,3,5,10,30,100]){ const s=(c-1)/(c+1); const pts=kromme(t=>[t,s*t]); if(pts) g.appendChild(el('polyline',{points:pts,class:'straal'})); }
}
document.getElementById('gebogen').onchange=e=>{kader.classList.toggle('gebogen',e.target.checked); tekenGebogen();};
function tekenPriemlijnen(){ const g=document.getElementById('gPlijn'); g.innerHTML=''; if(!document.getElementById('plijn').checked||layout()) return;
  const Ps=new Set(), Qs=new Set(); for(const r of D){ if(r[5]===3) continue; Ps.add(r[3]); Qs.add(r[4]); }
  const fs=Math.max(0.7, 0.7*Math.max(Nx,Ny)/500); const lab=(x,y,t,cls,anchor)=>{const e=el('text',{x:x,y:y,'font-size':fs,class:cls,'text-anchor':anchor||'start'}); e.textContent=t; g.appendChild(e);};
  const ln=(x1,y1,x2,y2,cls)=>g.appendChild(el('line',{x1:x1,y1:Ny-y1,x2:x2,y2:Ny-y2,class:cls}));
  if(mode==='ba'||mode==='ab'){ // ba: x=b, y=a ; ab: x=a, y=b
    for(const p of [...Ps].sort((u,v)=>u-v)){ if(mode==='ba'){ const yEnd=Math.min(Ny, p+Nx); ln(0,p,yEnd-p,yEnd,'p'); if(p<=Ny) lab(0.2,Ny-p-0.2,p,'p'); } else { const xEnd=Math.min(Nx, p+Ny); ln(p,0,xEnd,xEnd-p,'p'); if(p<=Nx) lab(p+0.2,Ny-0.2,p,'p'); } }
    for(const q of [...Qs].sort((u,v)=>u-v)){ // a + b = q
      if(mode==='ba'){ const x0=Math.max(0,q-Ny), y0=q-x0; const x1=Math.min(Nx,q), y1=q-x1; if(x0<=Nx&&y0>=0){ ln(x0,y0,x1,y1,'q'); lab(x0+0.2, Ny-y0+(x0>0?fs:-0.2), q, 'q'); } }
      else { const y0=Math.max(0,q-Nx), x0=q-y0; const y1=Math.min(Ny,q), x1=q-y1; if(y0<=Ny&&x0>=0){ ln(x0,y0,x1,y1,'q'); lab(x0-0.2, Ny-y0-0.2, q, 'q','end'); } } }
  } else { // pq: x=p, y=q ; qp: x=q, y=p — kolommen en rijen op T(p), T(q)
    for(const p of [...Ps].sort((u,v)=>u-v)){ const t=T(p); if(mode==='pq'){ ln(t-0.5,0,t-0.5,Ny,'p'); lab(t-0.5,Ny+fs*1.3+0.9,p,'p','middle'); } else { ln(0,t-0.5,Nx,t-0.5,'p'); lab(Nx+0.3+fs*4,Ny-t+0.75,p,'p'); } }
    for(const q of [...Qs].sort((u,v)=>u-v)){ const t=T(q); if(mode==='pq'){ ln(0,t-0.5,Nx,t-0.5,'q'); lab(Nx+0.3+fs*4,Ny-t+0.75,q,'q'); } else { ln(t-0.5,0,t-0.5,Ny,'q'); lab(t-0.5,Ny+fs*1.3+0.9,q,'q','middle'); } } }
}
document.getElementById('plijn').onchange=tekenPriemlijnen;
function padOrde(){const v=document.getElementById('padVolg').value; const idx=D.map((r,i)=>i);
  if(v==='p') idx.sort((i,j)=>D[i][3]-D[j][3]||D[i][4]-D[j][4]); else if(v==='q') idx.sort((i,j)=>D[i][4]-D[j][4]||D[i][3]-D[j][3]); else if(v==='a') idx.sort((i,j)=>D[i][0]-D[j][0]||D[i][1]-D[j][1]);
  return idx;}
function tekenPad(){const g=document.getElementById('gPad'); g.innerHTML=''; if(!document.getElementById('padAan').checked){document.getElementById('padInfo').textContent='';return;}
  const n=Math.max(1,Math.min(10000,+document.getElementById('padN').value||1)); const orde=padOrde(); if(padStart>=orde.length-1)padStart=0;
  const stuk=orde.slice(padStart,padStart+n+1); const pts=stuk.map(i=>{const [x,y]=coords(D[i]); return `${x-0.5},${Ny-y+0.5}`;}).join(' ');
  g.appendChild(el('polyline',{points:pts}));
  const [x0,y0]=coords(D[stuk[0]]), [x1,y1]=coords(D[stuk[stuk.length-1]]);
  g.appendChild(el('circle',{cx:x0-0.5,cy:Ny-y0+0.5,r:0.7,class:'pstart'})); g.appendChild(el('circle',{cx:x1-0.5,cy:Ny-y1+0.5,r:0.7,class:'peind'}));
  const a=D[stuk[0]], b=D[stuk[stuk.length-1]];
  if(document.getElementById('padHyp').checked&&!layout()){ for(const mv of [Math.min(a[2],b[2]),Math.max(a[2],b[2])]){ const pp=[];
      for(let t=0;t<=Math.max(Ti(Nx),Ti(Ny));t+=0.5){ let aa,bb; if(mode==='ab'||mode==='ba'){bb=t; aa=Math.sqrt(mv+bb*bb);} else {const p1=t; if(p1<=0)continue; aa=mv/p1; bb=p1; if(mode==='pq'){ if(aa<bb)break; } else { if(aa>bb)break; } }
        const [x,y]=tr(mode==='ab'?[aa,bb]:mode==='ba'?[bb,aa]:mode==='pq'?[bb,aa]:[aa,bb]); if(x>Nx||y>Ny)break; pp.push(`${x-0.5},${Ny-y+0.5}`); }
      g.appendChild(el('polyline',{points:pp.join(' '),class:'hyp'})); } }
  document.getElementById('padInfo').textContent=`${stuk.length-1} lijnstukken: start ${a[2]} = ${a[3]}·${a[4]} (groen) → einde ${b[2]} = ${b[3]}·${b[4]} (rood)`;}
document.getElementById('padAan').onchange=tekenPad; document.getElementById('padVolg').onchange=()=>{padStart=0;tekenPad();}; document.getElementById('padN').onchange=tekenPad; document.getElementById('padHyp').onchange=tekenPad;
document.getElementById('padBegin').onclick=()=>{padStart=0;document.getElementById('padAan').checked=true;tekenPad();};
document.getElementById('padRnd').onclick=()=>{padStart=Math.floor(Math.random()*(D.length-1));document.getElementById('padAan').checked=true;tekenPad();};
window.addEventListener('resize',zet);
kies();
</script>
</main></body></html>'''.replace('__DATA__', js_data).replace('__EXTRA__', js_extra).replace('__RSA__', js_rsa).replace('__PRIMES__', json.dumps(P, separators=(',', ':'))).replace('__PANEEL__', paneel)
open('semipriemzoomraster_artifact.html', 'w').write(html)
print(len(data), len(html), MERS_P, MERS_M)
