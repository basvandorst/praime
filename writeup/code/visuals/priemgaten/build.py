import json
js=open('app.js').read().replace('__DATA__',open('data.json').read())
def tile(id,num,kind,title,body,note,ar=0.75,legend='',extra=''):
    return f'''<article class="tile" id="v{num}"><canvas class="gv" id="cv-{id}" data-ar="{ar}" {extra} role="img" aria-label="{title}"></canvas>{legend}
<div class="cap"><span class="num">{num} · {kind}</span><h3>{title}</h3><p>{body}</p>{f'<p class="k">{note}</p>' if note else ''}</div></article>'''
def lg(items): return '<div class="legend">'+''.join(f'<span><i class="{c}"></i>{t}</span>' for t,c in items)+'</div>'
CLS=lg([('gat 2','sw s2'),('veelvoud van 6','sw s1'),('overige gaten','sw s3')])
DIV=lg([('minder dan toeval','sq dneg'),('even vaak','sq dmid'),('vaker dan toeval','sq dpos')])
SEQ=lambda a,b: lg([(a,'sq h0b'),(b,'sq h3')])
tiles={}
tiles['sprong']=f'''<section class="hero"><canvas class="gv" id="cv-sprong" data-ar="0.36" role="img" aria-label="Elke priem tot 400 springt met een boog naar de volgende"></canvas>
{CLS}<p class="cap1"><span class="num">01 · sprongen</span> Elke priem tot 400 springt in een boog naar de volgende; de hoogte is de lengte van het gat. De lage gouden boogjes zijn tweelingen. Waar de grote blauwe bogen staan, is lange tijd geen priem: 113 → 127 is het eerste gat van 14.</p></section>'''
A=[
('koord','02','sprongen','Koorden tussen de restklassen mod 30','Elke priem boven 5 eindigt modulo 30 op een van acht resten. Een koord loopt van de rest van p naar de rest van de volgende priem, zo dik als het aantal sprongen tot 10⁷.','Terug naar dezelfde rest gebeurt maar 27 tot 29 procent zo vaak als toeval voorspelt: de lusjes zijn dun en blauw. Wijs een rest aan voor de cijfers.',1,DIV),
('wandel','03','sprongen','Een wandeling op de gaten','Elke priem zet één stap. De richting hangt af van het gat modulo 8: 2 omhoog, 4 naar links, 6 omlaag, 8 naar rechts. Dit zijn de eerste 200.000 stappen, van licht naar donker.','De wandeling drijft naar links, tot (−20.545, 473): gaten ≡ 4 (mod 8), zoals 4 en 12, komen veel vaker voor dan gaten ≡ 0 (mod 8).',0.8,SEQ('begin','eind')),
('afwijk','04','sprongen','Wat de sprongen samen tekortkomen','Tel bij elke sprong het gat min ln p op. Het totaal is x − θ(x), met θ(x) de som van ln p. Het blijft positief en zit bij 10⁷ op 4.821.','De gestippelde lijn √x is de voorspelling uit de expliciete formule: de kwadraten van priemen. De golving eromheen komt van de nulpunten van ζ.',0.62,lg([('x − θ(x)','sw s1'),('√x','sw r0 swd')])),
]
B=[
('matrix','05','matrix','Welk gat volgt op welk gat','Rij: dit gat. Kolom: het volgende gat. Hoe donkerder, hoe vaker, voor alle priemen tot 10⁷.','Het dambordpatroon is modulo 6: twee opeenvolgende gaten ≡ 2 (mod 6), of twee ≡ 4, kunnen niet. Dan zou een van de drie getallen deelbaar zijn door 3.',1,SEQ('zelden','vaak')),
('verhouding','06','matrix','Dezelfde matrix, gedeeld door toeval','Elke cel gedeeld door wat je zou verwachten als opeenvolgende gaten onafhankelijk waren.','Paren waarvan de som een veelvoud van 6 is, zoals 2 en 4 of 2 en 10, komen 1,6 tot 3 keer zo vaak voor. Gelijke gaten van 6 maar 0,82 keer. Grijs: te weinig data.',1,DIV),
('cijfer','07','matrix','Het laatste cijfer herhaalt zich niet graag','Rij: het laatste cijfer van p. Kolom: dat van de volgende priem. Bij toeval stond overal zo’n 25 procent.','Hetzelfde cijfer volgt maar in 15,6 tot 17,0 procent van de gevallen; na een 9 komt in 34,1 procent een 1. Dit is de bias van Lemke Oliver en Soundararajan (2016).',1,DIV),
('recur','08','matrix','Recurrentie: waar hetzelfde gat terugkomt','De 360 gaten na 1.000.000, tegen zichzelf. Een cel kleurt als gat i gelijk is aan gat j, donkerder voor grotere gaten.','De diagonaal is vol. Direct ernaast is het leeg voor gaten 2, 4, 8 en 10: die kunnen nooit twee keer achter elkaar.',1,SEQ('klein gat','groot gat')),
('wiel','09','matrix','Het wiel van 210','Elke rij is een blok van 210 getallen, elke kolom een rest modulo 210. Een priem kleurt naar het gat dat erop volgt; tot 54.600.','Alleen de 48 kolommen die geen deler met 210 = 2·3·5·7 delen, kunnen priemen bevatten. De rest van het raster blijft leeg.',0.95,SEQ('klein gat','groot gat'),'data-rows="260"'),
('behang','10','matrix','Behang van 160.000 gaten','De gaten na 1.000.000, regel voor regel, 400 per rij. Kleur: het gat gedeeld door ln p.','Het ziet eruit als ruis, en dat is het grotendeels ook: het toevalsmodel van Cramér beschrijft deze verdeling goed. Alle structuur van de matrices hiervoor zit verstopt in deze korrel.',1,SEQ('klein','groot (≥ 3 ln p)')),
]
C=[
('histo','11','verdeling','Hoe vaak elk gat voorkomt','Alle 664.578 gaten tot 10⁷, op logaritmische schaal.','Gat 6 wint met 99.987 keer, dan 12 (65.513), 2 (58.980) en 4 (58.621). Veelvouden van 6 steken steeds boven hun buren uit: de zaagtand van de singuliere reeks.',0.62,CLS),
('merit','12','verdeling','Gaten gemeten in ln p','Het gat gedeeld door ln p, voor alle priemen tussen 10⁵ en 10⁷. Het toevalsmodel voorspelt een dalende exponentiële.','De echte verdeling is grillig. Onder 0,45 ligt ze ver onder de kromme, omdat gaten 2 en 4 zeldzamer zijn dan toeval; daarna piekt gat 6. Gemiddeld volgt ze de exponentiële.',0.62,lg([('gemeten','sq s1'),('e^(−x)','sw s2 swd')])),
('ratio','13','verdeling','De verhouding van twee buren','r is het kleinste van twee opeenvolgende gaten gedeeld door het grootste. Bij onafhankelijke exponentiële gaten is de dichtheid 2/(1+r)².','De echte verdeling is een kam met pieken op eenvoudige breuken: ½, ⅓, ⅔. Op r = 1 (twee gelijke gaten) valt 3,3 procent.',0.62,lg([('gemeten','sq s1'),('2/(1+r)²','sw s2 swd')])),
('auto','14','verdeling','Een groot gat wordt gevolgd door een kleiner','De correlatie tussen gat n en gat n + k, voor de priemen tussen 10⁵ en 10⁷.','Direct naast elkaar is de correlatie −0,036, op afstand 2 nog −0,014. Daarna is het geheugen weg. Grote gaten stoten elkaar zwak af.',0.62,lg([('negatief','sq s1'),('positief','sq s2')])),
]
D_=[
('record','15','records','Recordgaten tot 10¹¹','Elk gat dat langer is dan alle gaten ervoor, berekend met een eigen zeef tot 100 miljard (2 minuten).','Het langste is 464, na 42.652.618.343. Gemeten in (ln p)² blijven de records onder 0,80; het hoogste is 456 na 25.056.082.087. Cramér voorspelt dat de verhouding naar 1 gaat, Granville naar 1,12.',0.62,lg([('recordgat','sq s1'),('(ln p)²','sw s2 swd'),('1,12·(ln p)²','sw r0 swd')])),
('kampioen','16','records','Springkampioenen','Het aandeel van zes gaten onder alle gaten tot x, tot 10¹¹.','Gat 6 is kampioen vanaf 947 en blijft dat tot ongeveer 1,7·10³⁵; daarna wint 30. Bij 10¹¹ is 6 nog 9,9 procent, 30 al 4,7 procent, en 2 en 4 elk 5,45 procent.',0.62,lg([('gat 2','sw c1'),('4','sw c2'),('6','sw c3'),('10','sw c4'),('12','sw c5'),('30','sw c6')])),
('stroom','17','records','De gaten worden langer','De samenstelling van de gaten in elk interval, van 10³ tot 10¹¹. Elke band is een groep gatlengtes.','Rond 10³ is 36 procent van de gaten 2 of 4. Rond 10¹¹ is dat nog 11 procent, en 32 procent van de gaten is 30 of langer. Het gemiddelde gat groeit als ln x.',0.62,'<div class="legend" id="lg-stroom"></div>'),
]
E=[
('sacks','18','vorm','De Sacks-spiraal, gekleurd naar het gat','Priemen tot 40.000 op een spiraal met straal √n, zo dat de kwadraten op één lijn liggen. Een stip kleurt naar het gat dat erop volgt.','De krommen zijn kwadratische veeltermen, zoals Eulers n² + n + 41. Tweelingen (goud) volgen dezelfde krommen.',1,lg([('gat 2','sw s2'),('4','sw s3'),('6','sw s1'),('langer','sw r0')]),'data-max="40000"'),
('golf','19','vorm','Gaten als geluidsgolf','De gaten na 1.000.000 naast elkaar, gespiegeld rond de middellijn, één pixel per gat.','Lange stille stukken met kleine gaten, af en toe een uitschieter. Zo ziet een priemrij eruit als je hem zou afspelen.',0.42,SEQ('klein gat','groot gat')),
('diffr','20','vorm','Het diffractiepatroon van de priemen','Het vermogensspectrum van de priemen in een venster van 2²⁰ getallen vanaf 10⁶, met een FFT in je browser.','Scherpe pieken staan op breuken met een kwadraatvrije noemer: ½, ⅓, ⅙, ⅕. Op ¼ staat niets, omdat priemen modulo 4 gelijk over 1 en 3 verdeeld zijn. Torquato en collega’s noemden dit in 2018 een effectief limiet-periodieke orde.',0.62,''),
]
def sec(title,intro,items):
    return f'<h2 class="sec">{title}</h2><p class="secintro">{intro}</p><div class="grid">'+''.join(tile(*it) for it in items)+'</div>'
body=tiles['sprong']+sec('Sprongen','Een gat is een sprong van een priem naar de volgende. Hier staan de sprongen zelf centraal: hun vorm, hun richting en wat ze samen opbouwen.',A)+\
 sec('Matrices','Zet opeenvolgende gaten of priemen tegen elkaar uit en de rekenkunde modulo 2, 3, 5 en 7 wordt zichtbaar als patroon.',B)+\
 sec('Verdelingen','Hoe lang zijn de gaten, en hoe hangen buren samen? Steeds naast het toevalsmodel van Cramér.',C)+\
 sec('Records en kampioenen','Deze drie beelden komen uit een eigen zeef tot 100 miljard, de rest wordt live in je browser berekend.',D_)+\
 sec('Vormen','Drie manieren om alle gaten tegelijk te laten zien.',E)
page=f'''<title>Priemgatengalerij</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500;600&family=Fraunces:opsz,wght@9..144,500;9..144,600&display=swap">
<style>
/* layout: gallery series - hero canvas, then two-column tiles per theme; canvases drawn live from a sieve to 10^7 */
:root{{--bg:#f6f5f1;--kaart:#ffffff;--rand:#dad7cf;--ink:#1c1b18;--ink2:#67645c;--ink3:#9a978e;--acc:#2a6fd6;--meet:#f0ede4;--goud:#b8860b;--grid:#ebe8e0;
  --s1:#2a6fd6;--s2:#b8860b;--s3:#1baf7a;
  --h0:#eef2f9;--h1:#9fc0ee;--h2:#2a6fd6;--h3:#0f2f6b;
  --dneg:#2a6fd6;--dmid:#e9e7e1;--dpos:#c48a00;
  --c1:#2a78d6;--c2:#eb6834;--c3:#1baf7a;--c4:#eda100;--c5:#e87ba4;--c6:#008300;
  --display:"Fraunces",Georgia,serif;--body:"IBM Plex Sans",system-ui,sans-serif;--mono:"IBM Plex Mono",ui-monospace,monospace}}
@media (prefers-color-scheme:dark){{:root:not([data-theme="light"]){{--bg:#15161a;--kaart:#1e2026;--rand:#363942;--ink:#e9e8e3;--ink2:#9b9a93;--ink3:#6c6b66;--acc:#5b9cff;--meet:#262932;--goud:#e0b050;--grid:#2a2d35;
  --s1:#3987e5;--s2:#c98500;--s3:#199e70;--h0:#23272f;--h1:#294a7d;--h2:#4f8fe6;--h3:#cfe0ff;--dneg:#4f8fe6;--dmid:#33363e;--dpos:#d9a12a;
  --c1:#3987e5;--c2:#d95926;--c3:#199e70;--c4:#c98500;--c5:#d55181;--c6:#2f9a2f;color-scheme:dark}}}}
:root[data-theme="dark"]{{--bg:#15161a;--kaart:#1e2026;--rand:#363942;--ink:#e9e8e3;--ink2:#9b9a93;--ink3:#6c6b66;--acc:#5b9cff;--meet:#262932;--goud:#e0b050;--grid:#2a2d35;
  --s1:#3987e5;--s2:#c98500;--s3:#199e70;--h0:#23272f;--h1:#294a7d;--h2:#4f8fe6;--h3:#cfe0ff;--dneg:#4f8fe6;--dmid:#33363e;--dpos:#d9a12a;
  --c1:#3987e5;--c2:#d95926;--c3:#199e70;--c4:#c98500;--c5:#d55181;--c6:#2f9a2f;color-scheme:dark}}
*{{box-sizing:border-box}}
body{{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 var(--body);padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px));padding-block:30px 60px}}
main{{max-width:1100px;margin:0 auto}}
h1{{font:600 clamp(31px,5.5vw,48px)/1.08 var(--display);margin:0 0 10px;text-wrap:balance}}
.lead{{color:var(--ink2);font-size:1.08rem;max-width:72ch;margin:0 0 6px}}
a{{color:var(--acc)}}
.meta{{font:500 .8rem var(--mono);color:var(--ink2);margin:14px 0 24px;letter-spacing:.02em}}
.hero{{background:var(--kaart);border:1px solid var(--rand);border-radius:12px;padding:16px 18px}}
.cap1{{margin:10px 0 0;font-size:.97rem;max-width:90ch}}
h2.sec{{font:600 .82rem var(--mono);letter-spacing:.14em;text-transform:uppercase;color:var(--acc);margin:42px 0 4px;padding-top:18px;border-top:1px solid var(--rand)}}
.secintro{{color:var(--ink2);max-width:72ch;margin:6px 0 16px;font-size:.95rem}}
.grid{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:18px;align-items:start}}
.tile{{background:var(--kaart);border:1px solid var(--rand);border-radius:12px;padding:16px;min-width:0;scroll-margin-top:16px}}
canvas.gv{{width:100%;display:block;border-radius:6px;touch-action:pan-y}}
.cap{{margin-top:10px}}
.num{{font:600 .74rem var(--mono);color:var(--goud);letter-spacing:.1em;text-transform:uppercase;display:block;margin-bottom:4px}}
.cap1 .num{{display:inline;margin-right:6px}}
.tile h3{{font:600 1.2rem/1.22 var(--display);margin:0 0 6px;text-wrap:balance}}
.tile p{{margin:0 0 7px;font-size:.94rem}}
.k{{color:var(--ink2);font-size:.88rem!important}}
.legend{{display:flex;flex-wrap:wrap;gap:4px 14px;font-size:.8rem;color:var(--ink2);margin:8px 0 0}}
.legend span{{display:inline-flex;align-items:center;gap:6px}}
.legend i{{display:inline-block}}
.sw{{width:18px;height:0;border-top:2.5px solid var(--ink2)}} .swd{{border-top-style:dashed}}
.sq{{width:11px;height:11px;border-radius:2px;background:var(--ink2)}}
.sw.s1{{border-color:var(--s1)}} .sw.s2{{border-color:var(--s2)}} .sw.s3{{border-color:var(--s3)}} .sw.r0{{border-color:var(--ink3)}}
.sw.c1{{border-color:var(--c1)}} .sw.c2{{border-color:var(--c2)}} .sw.c3{{border-color:var(--c3)}} .sw.c4{{border-color:var(--c4)}} .sw.c5{{border-color:var(--c5)}} .sw.c6{{border-color:var(--c6)}}
.sq.s1{{background:var(--s1)}} .sq.s2{{background:var(--s2)}} .sq.dneg{{background:var(--dneg)}} .sq.dmid{{background:var(--dmid);outline:1px solid var(--rand)}} .sq.dpos{{background:var(--dpos)}} .sq.h0b{{background:var(--h1)}} .sq.h3{{background:var(--h3)}}
#tip{{position:fixed;z-index:20;pointer-events:none;background:var(--ink);color:var(--bg);font:500 .78rem/1.35 var(--body);padding:6px 9px;border-radius:6px;max-width:320px;box-shadow:0 2px 10px rgba(0,0,0,.18)}}
footer{{margin-top:40px;padding-top:16px;border-top:1px solid var(--rand);font-size:.88rem;color:var(--ink2)}}
@media (max-width:760px){{.grid{{grid-template-columns:1fr}}}}
</style>
<main>
<h1>Priemgatengalerij</h1>
<p class="lead">Twintig manieren om de gaten tussen priemgetallen te zien: als sprongen, als matrices, als verdelingen, als records en als vormen. Zeventien beelden worden live in je browser berekend uit alle 664.579 priemen tot 10 miljoen; drie komen uit een zeef tot 100 miljard. Wijs een beeld aan voor de exacte getallen.</p>
<p class="meta">Uit dezelfde reeks: <a href="https://claude.ai/artifact/Tk38VuCQVZSKfF259qccy6">Tien experimenten</a> &nbsp;·&nbsp; <a href="https://claude.ai/artifact/W4j15pmURmZtwc2eKGF8o9">Hoogtepunten</a> &nbsp;·&nbsp; galerijen <a href="https://claude.ai/artifact/RDN61GiSiLqV7wnby2TKYP">I</a> · <a href="https://claude.ai/artifact/LbECi46oH3rCkkcQec93uE">II</a> · <a href="https://claude.ai/artifact/NKYgdqrHyYC1WgoSeRtX43">III</a></p>
{body}
<footer>Alle beelden zijn tekeningen op canvas, opnieuw getekend bij elk thema en elke schermbreedte. De zeef tot 10⁷ draait bij het laden in een fractie van een seconde; recordgaten, kampioenen en samenstelling komen uit een gesegmenteerde zeef in C tot 10¹¹ (π(10¹¹) = 4.118.054.813, gecontroleerd).</footer>
</main>
<div id="tip" hidden></div>
<script>{js}</script>
'''
open('priemgatengalerij.html','w').write(page); print(len(page))
