js=open('app3d.js').read()
page='''<title>Priemen in 3D</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500;600&family=Fraunces:opsz,wght@9..144,500;9..144,600&display=swap">
<style>
/* layout: gallery series - one large orbiting 3D stage with its own controls, ten rendered thumbnails below as the gallery */
:root{--bg:#f6f5f1;--kaart:#ffffff;--rand:#dad7cf;--ink:#1c1b18;--ink2:#67645c;--ink3:#9a978e;--acc:#2a6fd6;--meet:#f0ede4;--goud:#b8860b;
  --s1:#2a6fd6;--s2:#b8860b;--s3:#1baf7a;--faint:#c9c6bd;--h1:#9fc0ee;--h3:#0f2f6b;--c1:#2a78d6;--c2:#eb6834;--c3:#1baf7a;--c4:#eda100;
  --display:"Fraunces",Georgia,serif;--body:"IBM Plex Sans",system-ui,sans-serif;--mono:"IBM Plex Mono",ui-monospace,monospace}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#15161a;--kaart:#1a1c22;--rand:#363942;--ink:#e9e8e3;--ink2:#9b9a93;--ink3:#6c6b66;--acc:#5b9cff;--meet:#262932;--goud:#e0b050;
  --s1:#5b9cff;--s2:#e0b050;--s3:#2fc08a;--faint:#4a4d55;--h1:#2c4f86;--h3:#cfe0ff;--c1:#3987e5;--c2:#d95926;--c3:#199e70;--c4:#c98500;color-scheme:dark}}
:root[data-theme="dark"]{--bg:#15161a;--kaart:#1a1c22;--rand:#363942;--ink:#e9e8e3;--ink2:#9b9a93;--ink3:#6c6b66;--acc:#5b9cff;--meet:#262932;--goud:#e0b050;
  --s1:#5b9cff;--s2:#e0b050;--s3:#2fc08a;--faint:#4a4d55;--h1:#2c4f86;--h3:#cfe0ff;--c1:#3987e5;--c2:#d95926;--c3:#199e70;--c4:#c98500;color-scheme:dark}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 var(--body);padding-left:max(16px,env(safe-area-inset-left,0px));padding-right:max(16px,env(safe-area-inset-right,0px));padding-block:30px 60px}
main{max-width:1180px;margin:0 auto}
h1{font:600 clamp(31px,5.5vw,48px)/1.08 var(--display);margin:0 0 10px;text-wrap:balance}
.lead{color:var(--ink2);font-size:1.08rem;max-width:72ch;margin:0 0 6px}
a{color:var(--acc)}
.meta{font:500 .8rem var(--mono);color:var(--ink2);margin:14px 0 22px;letter-spacing:.02em}
.viewer{display:grid;grid-template-columns:minmax(0,1.9fr) minmax(0,1fr);gap:0;background:var(--kaart);border:1px solid var(--rand);border-radius:12px;overflow:hidden}
#stage{position:relative;min-width:0;cursor:grab;border-right:1px solid var(--rand)}
#stage:active{cursor:grabbing}
#stage canvas{display:block;width:100%!important;touch-action:none}
.hint{position:absolute;left:12px;bottom:10px;font:500 .72rem var(--mono);color:var(--ink2);background:var(--kaart);padding:2px 7px;border-radius:4px;opacity:.9;pointer-events:none}
.panel{padding:18px 20px;min-width:0;display:flex;flex-direction:column;gap:10px}
.num{font:600 .74rem var(--mono);color:var(--goud);letter-spacing:.1em;text-transform:uppercase}
.panel h2{font:600 1.55rem/1.15 var(--display);margin:0;text-wrap:balance}
.panel p{margin:0 0 8px;font-size:.94rem}
#vx p:last-child{color:var(--ink2);font-size:.9rem}
#ctl{display:flex;flex-direction:column;gap:12px;padding-top:12px;border-top:1px solid var(--rand)}
.ctl label{display:flex;justify-content:space-between;gap:8px;font-size:.85rem;color:var(--ink2)}
.ctl output{font:500 .82rem var(--mono);color:var(--ink);font-variant-numeric:tabular-nums}
.ctl input[type=range]{width:100%;accent-color:var(--acc)}
.chk{justify-content:flex-start!important;align-items:center;cursor:pointer}
.chk input{accent-color:var(--acc)}
.pre{display:flex;flex-wrap:wrap;gap:5px;margin-top:4px}
.stp{display:flex;gap:5px;margin-top:5px}
.pre button,.stp button,.tools button{font:500 .76rem var(--mono);color:var(--ink);background:var(--meet);border:1px solid var(--rand);border-radius:5px;padding:3px 8px;cursor:pointer}
.pre button:hover,.stp button:hover,.tools button:hover{border-color:var(--acc)}
.tools{display:flex;gap:12px;align-items:center;flex-wrap:wrap;font-size:.85rem;color:var(--ink2);margin-top:auto;padding-top:10px;border-top:1px solid var(--rand)}
.tools label{display:inline-flex;gap:6px;align-items:center;cursor:pointer}
.legend{display:flex;flex-wrap:wrap;gap:4px 14px;font-size:.8rem;color:var(--ink2)}
.legend span{display:inline-flex;align-items:center;gap:6px}
.legend i{width:10px;height:10px;border-radius:50%;display:inline-block}
h2.sec{font:600 .82rem var(--mono);letter-spacing:.14em;text-transform:uppercase;color:var(--acc);margin:30px 0 12px}
.thumbs{display:grid;grid-template-columns:repeat(5,minmax(0,1fr));gap:12px}
.thumb{display:grid;grid-template-columns:auto 1fr;gap:2px 8px;align-items:baseline;text-align:left;background:var(--kaart);border:1px solid var(--rand);border-radius:10px;padding:8px;cursor:pointer;color:var(--ink);font:inherit}
.thumb img{grid-column:1/-1;width:100%;height:auto;aspect-ratio:3/2;border-radius:6px;background:var(--meet);display:block;margin-bottom:6px}
.thumb .tn{font:600 .72rem var(--mono);color:var(--goud)}
.thumb b{font:600 .95rem var(--display)}
.thumb[aria-pressed="true"]{border-color:var(--acc);box-shadow:0 0 0 1px var(--acc)}
.thumb:focus-visible,.pre button:focus-visible,.stp button:focus-visible,.tools button:focus-visible{outline:2px solid var(--acc);outline-offset:2px}
#tip{position:fixed;z-index:20;pointer-events:none;background:var(--ink);color:var(--bg);font:500 .78rem/1.35 var(--body);padding:6px 9px;border-radius:6px;max-width:320px}
footer{margin-top:36px;padding-top:16px;border-top:1px solid var(--rand);font-size:.88rem;color:var(--ink2)}
@media (max-width:820px){.viewer{grid-template-columns:1fr}#stage{border-right:none;border-bottom:1px solid var(--rand)}.thumbs{grid-template-columns:repeat(2,minmax(0,1fr))}}
</style>
<main>
<h1>Priemen in 3D</h1>
<p class="lead">Dertig ruimtelijke vormen voor de priemgetallen, in drie groepen: losse vormen van een twister tot een Goldbach-komeet, helixen en kegels van een helixbundel tot de Chebyshev-race, en ringen, roosters en kettingen van een priemtorus tot de nulpunten van ζ. Sleep om te draaien, scroll om te zoomen, wijs een stip aan voor het getal. De schuifjes bouwen de vorm direct opnieuw.</p>
<p class="meta">Uit dezelfde reeks: <a href="https://claude.ai/artifact/P1bSb4zUzp3FJ6jcfQrzA3">Priemgatengalerij</a> · <a href="https://claude.ai/artifact/Tk38VuCQVZSKfF259qccy6">Tien experimenten</a> · <a href="https://claude.ai/artifact/W4j15pmURmZtwc2eKGF8o9">Hoogtepunten</a></p>
<section class="viewer" aria-label="3D-weergave">
<div id="stage"><span class="hint">slepen · scrollen · aanwijzen</span></div>
<div class="panel">
<span class="num" id="vs"></span>
<h2 id="vt"></h2>
<div id="vx"></div>
<div class="legend" id="lg"></div>
<div id="ctl"></div>
<div class="tools"><label><input type="checkbox" id="spin"> vanzelf draaien</label><button type="button" id="reset">camera terug</button></div>
</div>
</section>
<h2 class="sec">Tien vormen</h2>
<nav id="thumbs" class="thumbs" aria-label="Kies een vorm"></nav>
<h2 class="sec">Helixen en kegels</h2>
<nav id="thumbs2" class="thumbs" aria-label="Kies een helix of kegel"></nav>
<h2 class="sec">Ringen, roosters en kettingen</h2>
<nav id="thumbs3" class="thumbs" aria-label="Kies nog een vorm"></nav>
<footer>Gemaakt met three.js. Alle priemen tot 2 miljoen worden bij het laden in je browser gezeefd; elke vorm wordt opnieuw opgebouwd bij elk schuifje en bij elk thema. Een vorm heeft een eigen link: voeg #twister, #bundel, #zeta, #keten enzovoort toe.</footer>
</main>
<div id="tip" hidden></div>
<script src="https://cdn.jsdelivr.net/npm/three@0.128.0/build/three.min.js"></script>
<script src="https://cdn.jsdelivr.net/npm/three@0.128.0/examples/js/controls/OrbitControls.js"></script>
<script>'''+js+'''</script>
'''
open('priemen3d.html','w').write(page); print(len(page))
