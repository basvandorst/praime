"""Bouwt semipriemgalerij3_artifact.html uit de vijf samenvattingen r31_A..E.md (scratchpad) en schrijft de files-map voor publicatie."""
import re, os, json, sys, html
SP = '/tmp/claude-1000/-tmp/38665e91-a38a-44e5-bfe6-ac7f7bf891cb/scratchpad/'
GROEP = {'A': 'Gaten en opeenvolging', 'B': 'Restklassen, cijfers en grafen', 'C': 'Semipriemen, delers en sommen', 'D': 'Riemann en L-functies', 'E': 'Binair, bomen en eigen vondsten', 'V1': 'Verdieping: tien varianten van de beste vorm', 'V2': 'Verdieping: tien varianten van de beste vorm'}
blokken = []
for L in ['A','B','C','D','E','V1','V2']:
    p = SP + f'r32_{L}.md'
    if not os.path.exists(p): print('ontbreekt', p); continue
    txt = open(p, encoding='utf-8', errors='surrogateescape').read()
    for part in re.split(r'\n(?=### )', '\n' + txt):
        part = part.strip()
        if not part.startswith('### '): continue
        kop = part.split('\n', 1)[0][4:].strip()
        m = re.match(r'(32V?\d\d)\s*·\s*(.*)', kop)
        if not m: continue
        nr, titel = m.group(1), m.group(2).strip()
        def veld(k):
            mm = re.search(r'^- ' + k + r':\s*(.*?)(?=\n- |\Z)', part, re.S | re.M)
            return mm.group(1).strip().replace('\n', ' ') if mm else ''
        beeld = veld('beelden'); bu, bi = [x.strip() for x in beeld.split('|')] if '|' in beeld else (beeld, '')
        alt = veld('alt_uit'); au, ai = [x.strip() for x in alt.split('/ alt_in:')] if '/ alt_in:' in alt else (alt, '')
        blokken.append(dict(nr=nr, titel=titel, groep=L, theorie=veld('theorie'), bu=bu, bi=bi, au=au, ai=ai, meting=veld('meting'), bevinding=veld('bevinding')))
blokken.sort(key=lambda b: (b['nr'].startswith('32V'), b['nr']))
ontbreek = [b for b in blokken if not (os.path.exists('results/beelden/' + b['bu']) and os.path.exists('results/beelden/' + b['bi']))]
print(len(blokken), 'vormen;', 'ontbrekende beelden:', [(b['nr'], b['bu'], b['bi']) for b in ontbreek])
E = html.escape
figs = []; huidig = None
for b in blokken:
    if GROEP[b['groep']] != huidig:
        huidig = GROEP[b['groep']]; figs.append(f'<h2 class="groep">{E(huidig)}</h2>')
        if b['groep'] == 'V1' and os.path.exists(SP + 'r32_verdieping_slot.html'): figs.append(open(SP + 'r32_verdieping_slot.html').read())
    figs.append(f'''<figure id="v{b["nr"]}"><span class="nr">{b["nr"][2:].replace('V','V')} · {E(b["titel"])}<span class="tag">{E(b["theorie"])}</span></span>
<div class="twee"><a href="beelden/{b["bu"]}"><img src="beelden/{b["bu"]}" alt="{E(b["au"])}" loading="lazy"><span class="lbl">uitgezoomd</span></a><a href="beelden/{b["bi"]}"><img src="beelden/{b["bi"]}" alt="{E(b["ai"])}" loading="lazy"><span class="lbl">ingezoomd (rood kader)</span></a></div>
<figcaption><p>{E(b["bevinding"])}</p><div class="meet">{E(b["meting"])}</div></figcaption></figure>''')
kop = open('semipriemgalerij_artifact.html', encoding='utf-8', errors='surrogateescape').read()
style = kop[kop.index('<style>'):kop.index('</style>') + 8]
style = style.replace('</style>', '''.twee{display:grid;grid-template-columns:1fr 1fr;gap:8px}.twee a{display:block;position:relative;min-width:0}.twee img{width:100%;height:auto;display:block;border-radius:4px;background:#fff}
.lbl{position:absolute;left:6px;bottom:6px;font:500 .7rem var(--mono);background:rgba(28,27,24,.75);color:#fff;padding:1px 6px;border-radius:3px}
h2.groep{grid-column:1/-1;margin:26px 0 0;font-size:1.35rem;padding-top:14px;border-top:1px solid var(--rand)}
.inhoud{display:flex;flex-wrap:wrap;gap:6px 10px;font-size:.86rem;margin:10px 0 0}.inhoud a{color:var(--acc);text-decoration:none}.inhoud a:hover{text-decoration:underline}
@media (max-width:560px){.twee{grid-template-columns:1fr}}
</style>''')
inh = ' '.join(f'<a href="#v{b["nr"]}">{b["nr"][2:]} {E(b["titel"])}</a>' for b in blokken)
slot = open(SP + 'r32_slot.html').read() if os.path.exists(SP + 'r32_slot.html') else ''
page = f'''<!doctype html>
<html lang="nl"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Rastergalerij III</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Sans:wght@400;500;600&family=IBM+Plex+Mono:wght@400;500&family=Fraunces:opsz,wght@9..144,500;9..144,600&display=swap">
{style}
</head><body><main>
<h1>Rastergalerij III: vijftig vormen uit de praime-repo</h1>
<p class="sub">Vijftig vormen die nog niet getekend waren: niet in de 120 lay-outs en 37 priempagina's van de praime-repo, niet in de <a href="https://claude.ai/artifact/RDN61GiSiLqV7wnby2TKYP">eerste</a> en <a href="https://claude.ai/artifact/LbECi46oH3rCkkcQec93uE">tweede</a> galerij. De grondstof komt uit de eigen vondsten en tellingen in FACTS, STUDY, RIEMANN, MERSENNE en de puzzel-uitwerkingen van die repo; de invoer verschilt daarom per vorm (priemen tot 10⁶–10⁷, waar het past ook de 3000 lijstgetallen). Elke vorm staat er twee keer: uitgezoomd met een rood kader, en ingezoomd op dat kader. Onder elk paar: wat je ziet, één controlemeting, en of het bekende theorie, een eigen vondst van de repo, of nieuw is.</p>

<div class="inhoud">{inh}</div>
{slot}
<div class="gal">
{chr(10).join(figs)}
</div>
<footer>Bron: code/r32_*.py en PLAN_RONDE32.md in de projectmap; alle beelden zuivere Python (eigen PNG-schrijver). Rekentijd per vorm onder een minuut.</footer>
</main></body></html>'''
open('semipriemgalerij3_artifact.html', 'w', encoding='utf-8').write(page)
files = {f'beelden/{b[k]}': f'beelden/{b[k]}' for b in blokken for k in ('bu', 'bi') if b[k]}
json.dump(files, open(SP + 'r32_files.json', 'w'), indent=0)
print('pagina', len(page), 'bytes;', len(files), 'beelden;', sum(os.path.getsize('results/' + f) for f in files if os.path.exists('results/' + f)) // 1024, 'KB')
