import sys, math, json
sys.path.insert(0,'.')
from r14_common import zeef
R=json.load(open('../results/lijst_rows.json'))
rows=R['rows']  # f,b,m,p,q,d
N=len(rows); M=max(r[2] for r in rows)
isp=zeef(30000)
primes=[x for x in range(3,600) if isp[x]]
# hypothese: alle paren uit de oneven priemen <= 541 (eerste 100 priemen zonder 2), oplopend in product, afgebroken
P=541
hyp=sorted(p*q for i,p in enumerate(primes) if p<=P for q in primes[i+1:] if q<=P)
hyp_cut=[m for m in hyp if m<=M]
ms=[r[2] for r in rows]
ok = hyp_cut==ms
ontbreek=R['ontbreekt']; alle_groot=all(max(x//p for p in range(3,int(math.isqrt(x))+1) if x%p==0)>P for x in ontbreek)
tot=len(hyp)
lines=[f"Hypothese 'alle paren uit de 99 oneven priemen ≤ 541 (de eerste 100 priemen zonder 2), oplopend gesorteerd': exact gelijk aan de lijst tot m = {M}: {ok}; totaal zou {tot} paren tellen (C(99,2)), de lijst heeft {N} = de eerste {N} ervan; alle {len(ontbreek)} 'ontbrekende' semipriemen ≤ {M} hebben een priemfactor > 541: {alle_groot}."]
# per p verwacht vs geteld
from collections import Counter
cp=Counter(r[3] for r in rows)
verw={p:sum(1 for q in primes if p<q<=P and p*q<=M) for p in primes if p<=P}
mis=[(p,cp.get(p,0),verw[p]) for p in verw if cp.get(p,0)!=verw[p]]
lines.append(f"Per p: geteld = verwacht voor alle p: {not mis} {mis[:5]}")
open('../results/lijst_analyse.txt','a').write("\n".join(lines)+"\n"); print("\n".join(lines))

# ---------- SVG helpers ----------
def svg_open(w,h,label): return f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{label}" class="viz">'
def axis_x(x0,x1,y,ticks,fmt,W):  # ticks: list of (xpix,label)
    s=f'<line x1="{x0}" y1="{y}" x2="{x1}" y2="{y}" class="ax"/>'
    for xp,lab in ticks: s+=f'<line x1="{xp:.1f}" y1="{y}" x2="{xp:.1f}" y2="{y+4}" class="ax"/><text x="{xp:.1f}" y="{y+17}" class="tick" text-anchor="middle">{lab}</text>'
    return s
def axis_y(x,y0,y1,ticks):
    s=f'<line x1="{x}" y1="{y0}" x2="{x}" y2="{y1}" class="ax"/>'
    for yp,lab in ticks: s+=f'<line x1="{x}" y1="{yp:.1f}" x2="{x-4}" y2="{yp:.1f}" class="ax"/><text x="{x-7}" y="{yp+4:.1f}" class="tick" text-anchor="end">{lab}</text>'
    return s
def grid_h(x0,x1,ys): return "".join(f'<line x1="{x0}" y1="{y:.1f}" x2="{x1}" y2="{y:.1f}" class="grid"/>' for y in ys)

# ---- Chart A: waaier m -> f ----
W,H=720,420; L,Rr,T,B=56,16,16,40
xmax=22500; ymax=300
def X(m): return L+(W-L-Rr)*m/xmax
def Y(f): return T+(H-T-B)*(1-f/ymax)
s=svg_open(W,H,"Waaier: elke semipriem m tegen f, punten liggen op lijnen f = m/(2p) + p/2 per kleinste priem p")
yt=[(Y(v),str(v)) for v in range(0,301,50)]; s+=grid_h(L,W-Rr,[y for y,_ in yt])
# envelope f = sqrt(m)
pts=" ".join(f"{X(m):.1f},{Y(math.sqrt(m)):.1f}" for m in range(0,xmax+1,250))
s+=f'<polyline points="{pts}" class="env"/>'
for p in (3,5,7,11,13,17,19,23):
    m0=p*p; m1=min(xmax,(ymax*2-p)*p)
    s+=f'<line x1="{X(m0):.1f}" y1="{Y(p):.1f}" x2="{X(m1):.1f}" y2="{Y(m1/(2*p)+p/2):.1f}" class="fan"/>'
    if m1<xmax: s+=f'<text x="{X(m1)+4:.1f}" y="{Y(m1/(2*p)+p/2)+4:.1f}" class="lab">p = {p}</text>'
    else: s+=f'<text x="{X(m1)-26:.1f}" y="{Y(m1/(2*p)+p/2)-6:.1f}" class="lab">p = {p}</text>'
s+='<g id="ptsA">'
for f,b,m,p,q,d in rows:
    s+=f'<circle cx="{X(m):.1f}" cy="{Y(f):.1f}" r="2.2" class="pt" data-t="{m} = {p}·{q}, f = {f}, b = {b}"/>'
s+='</g>'
s+=axis_x(L,W-Rr,H-B,[(X(v),f"{v//1000}k" if v else "0") for v in range(0,22001,5000)],None,W)+axis_y(L,T,H-B,yt)
s+=f'<text x="{W-Rr}" y="{H-B+34}" class="tick" text-anchor="end">m = p·q</text><text x="{L+6}" y="{T+12}" class="tick">f = (p+q)/2</text>'
s+=f'<text x="{X(20000)-60:.1f}" y="{Y(math.sqrt(20000))+16:.1f}" class="lab">f = √m</text>'
s+='</svg>'
svgA=s

# ---- Chart B: (f,b)-vlak met eerste-stap-grens ----
W,H=720,420; L,Rr,T,B=56,16,16,40
fmax=300; bmax=280
def X(f): return L+(W-L-Rr)*f/fmax
def Y(b): return T+(H-T-B)*(1-b/bmax)
s=svg_open(W,H,"Het (f, b)-vlak: alle semipriemen als roosterpunten, met de eerste-stap-grens b² = 2f − 2 en de diagonalen b = f − p")
yt=[(Y(v),str(v)) for v in range(0,281,50)]; s+=grid_h(L,W-Rr,[y for y,_ in yt])
for p in (3,5,7):
    s+=f'<line x1="{X(p):.1f}" y1="{Y(0):.1f}" x2="{X(fmax):.1f}" y2="{Y(fmax-p):.1f}" class="fan"/>'
s+=f'<text x="{X(290)-4:.1f}" y="{Y(287)-4:.1f}" class="lab" text-anchor="end">b = f − 3 (p = 3)</text>'
pts=" ".join(f"{X(f):.1f},{Y(math.sqrt(2*f-2)):.1f}" for f in range(1,fmax+1,3))
s+=f'<polyline points="{pts}" class="env"/><text x="{X(250):.1f}" y="{Y(math.sqrt(498))-8:.1f}" class="lab">b² = 2f − 2 (eerste stap)</text>'
s+='<g>'
for f,b,m,p,q,d in rows:
    cls="pt s1" if d==0 else "pt s0"
    s+=f'<circle cx="{X(f):.1f}" cy="{Y(b):.1f}" r="2.4" class="{cls}" data-t="{m} = {p}·{q}, f = {f}, b = {b}, d = {d}"/>'
s+='</g>'
s+=axis_x(L,W-Rr,H-B,[(X(v),str(v)) for v in range(0,301,50)],None,W)+axis_y(L,T,H-B,yt)
s+=f'<text x="{W-Rr}" y="{H-B+34}" class="tick" text-anchor="end">f</text><text x="{L+6}" y="{T+12}" class="tick">b</text></svg>'
svgB=s

# ---- Chart C: b-telling 1..60, 3|b apart ----
from collections import Counter
cb=Counter(r[1] for r in rows)
W,H=720,300; L,Rr,T,B=48,16,16,40
bm=60; cmax=max(cb[b] for b in range(1,bm+1))+2
bw=(W-L-Rr)/bm
def Y(c): return T+(H-T-B)*(1-c/cmax)
s=svg_open(W,H,"Aantal semipriemen per halve afstand b, 1 tot 60; veelvouden van 3 apart gekleurd")
yt=[(Y(v),str(v)) for v in range(0,cmax,5)]; s+=grid_h(L,W-Rr,[y for y,_ in yt])
for b in range(1,bm+1):
    c=cb[b]; x=L+(b-1)*bw+1; h=Y(0)-Y(c)
    cls="bar s2" if b%3==0 else "bar s1"
    s+=f'<rect x="{x:.1f}" y="{Y(c):.1f}" width="{bw-2:.1f}" height="{h:.1f}" rx="2" class="{cls}" data-t="b = {b}: {c} rijen"/>'
s+=axis_x(L,W-Rr,H-B,[(L+(b-0.5)*bw,str(b)) for b in (1,6,12,18,24,30,36,42,48,54,60)],None,W)+axis_y(L,T,H-B,yt)
s+=f'<text x="{W-Rr}" y="{H-B+34}" class="tick" text-anchor="end">b = (q − p)/2</text></svg>'
svgC=s

# ---- Chart D: geteld per p vs verwacht onder de 541-hypothese ----
ps=[p for p in primes if p<=P and verw[p]>0]
W,H=720,300; L,Rr,T,B=48,16,16,40
n=len(ps); bw=(W-L-Rr)/n; cmax=100
def Y(c): return T+(H-T-B)*(1-c/cmax)
s=svg_open(W,H,"Aantal rijen per kleinste priem p, geteld (staven) en verwacht onder de regel 'alle paren uit de eerste 100 priemen zonder 2' (stippen)")
yt=[(Y(v),str(v)) for v in range(0,101,25)]; s+=grid_h(L,W-Rr,[y for y,_ in yt])
for i,p in enumerate(ps):
    c=cp.get(p,0); x=L+i*bw+0.6
    s+=f'<rect x="{x:.1f}" y="{Y(c):.1f}" width="{max(bw-1.2,1):.1f}" height="{Y(0)-Y(c):.1f}" rx="1.5" class="bar s1" data-t="p = {p}: geteld {c}, verwacht {verw[p]}"/>'
    s+=f'<circle cx="{x+bw/2-0.6:.1f}" cy="{Y(verw[p]):.1f}" r="2.6" class="dot s2"/>'
ticks=[(L+i*bw+bw/2,str(p)) for i,p in enumerate(ps) if p in (3,13,31,53,79,107,139,173,211,251,293,347,401,449)]
s+=axis_x(L,W-Rr,H-B,ticks,None,W)+axis_y(L,T,H-B,yt)
s+=f'<text x="{W-Rr}" y="{H-B+34}" class="tick" text-anchor="end">kleinste priem p</text></svg>'
svgD=s
json.dump({'A':svgA,'B':svgB,'C':svgC,'D':svgD,'N':N,'M':M,'tot':tot,'cb':dict(cb)}, open('../results/lijst_svg.json','w'))
print("svg ok", len(svgA), len(svgB), len(svgC), len(svgD))
