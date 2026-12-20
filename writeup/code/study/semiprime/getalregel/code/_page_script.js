
(function(){
'use strict';
const GIVEN=[[15,4],[21,5],[39,8],[55,8],[57,11]];
const LIMIT=3000000;
// ---------- helpers ----------
const H={
  floor:Math.floor, ceil:Math.ceil, round:Math.round, abs:Math.abs, sqrt:Math.sqrt, min:Math.min, max:Math.max, pow:Math.pow,
  isqrt(n){ if(n<0) return NaN; let r=Math.floor(Math.sqrt(n)); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; },
  csqrt(n){ const r=H.isqrt(n); return r*r<n? r+1 : r; },
  issq(m){ if(m<0||!Number.isInteger(m)) return false; const r=H.isqrt(m); return r*r===m; },
  mod(a,b){ if(b===0) return NaN; const r=a%b; return r<0? r+Math.abs(b) : r; },
  gcd(a,b){ a=Math.abs(a); b=Math.abs(b); while(b){ [a,b]=[b,a%b]; } return a; },
  dsum(n){ return String(Math.abs(Math.trunc(n))).split('').reduce((s,c)=>s+ +c,0); },
  dprod(n){ return String(Math.abs(Math.trunc(n))).split('').reduce((s,c)=>s*+c,1); },
  rev(n){ const s=String(Math.abs(Math.trunc(n))).split('').reverse().join(''); return Math.sign(n)*+s; },
  popcount(n){ return Math.abs(Math.trunc(n)).toString(2).split('1').length-1; },
  maxdig(n){ return Math.max(...String(Math.abs(Math.trunc(n))).split('').map(Number)); },
  mindig(n){ return Math.min(...String(Math.abs(Math.trunc(n))).split('').map(Number)); },
  bitrev(n){ return parseInt(Math.abs(Math.trunc(n)).toString(2).split('').reverse().join(''),2); },
};
const {isqrt,csqrt,issq,mod,gcd}=H;
function mm(a,b,n){ return n<94906265 ? (a*b)%n : Number((BigInt(a)*BigInt(b))%BigInt(n)); }
function minv(a,n){ let r0=BigInt(n), r1=BigInt(((a%n)+n)%n), s0=0n, s1=1n; while(r1){ const q=r0/r1; [r0,r1]=[r1,r0-q*r1]; [s0,s1]=[s1,s0-q*s1]; } return r0===1n? Number(((s0%BigInt(n))+BigInt(n))%BigInt(n)) : null; }
function gcdB(a,b){ while(b){ [a,b]=[b,a%b]; } return a; }
function jacobi(a,n){ a=mod(a,n); let r=1; while(a){ while(a%2===0){ a/=2; const m=n%8; if(m===3||m===5) r=-r; } [a,n]=[n,a]; if(a%4===3&&n%4===3) r=-r; a=a%n; } return n===1? r : 0; }
const big=n=>n>LIMIT;
const TOO='te groot';

// ---------- formulas ----------
const FORMULAS=[
 {id:'herhaling',cat:'nieuw',name:'Eerste herhaald kwadraat',
  text:'bereken 1², 2², 3², … mod n;   f(n) = het eerste k waarvan k² mod n al eerder voorkwam',
  why:'Nieuwe formulering (6 dec, 06:40). Bewijs: k² ≡ m² (mod n) met 0 < m < k < n/2 dwingt n | (k−m)(k+m) met beide factoren kleiner dan n, dus p deelt de ene en q de andere; het kleinste k heeft k−m = p, k+m = q, dus k = f. Geen wortel, geen delers, geen zoekgrens: kwadrateren tot een rest herhaalt. Gecontroleerd op alle 587 oneven semipriemen ≤ 3000.',
  fn(n){ if(big(n)) return TOO; const seen=new Set(); for(let k=1;k<n;k++){ const r=(k*k)%n; if(seen.has(r)) return k; seen.add(r); } return NaN; }},
 {id:'herhaling2',cat:'nieuw',name:'Eerste herhaald kwadraat, versneld',
  text:'zelfde regel, maar: begin bij k = ⌈√n⌉, stop bij (n + 9)/6, en test alleen de k waarvoor k² − n een kwadraat is modulo M = 16·9·5·7·11·13 = 720720',
  why:'Drie versnellingen zonder nieuw idee (6 dec, 07:40). (1) Onder √n kan geen rest herhalen en boven (n+9)/6 ook niet, want de kleinste factor is ≥ 3. (2) "De rest herhaalt" is hetzelfde als "k² − n is een kwadraat", dus geen geheugen nodig. (3) Stellingen C1–C5 veralgemeend: k² − n moet een kwadraat zijn modulo elk klein getal; dat laat gemiddeld 0,4% van de kandidaten over (M = 720720; met 55440 was het 0,8%: elke extra priem in M halveert ruwweg). Bij n = 3 000 009 daalt het aantal tests van 500 003 naar 11 648. Halveren ("helft van de helft") kan niet: de test is niet monotoon in k. Werkt tot n = 5·10⁸.',
  fn(n){ if(n>500000000) return TOO; const M=720720; const sq=new Uint8Array(M); for(let x=0;x<M;x++) sq[(x*x)%M]=1; const nm=n%M; const ok=[]; for(let k=0;k<M;k++){ if(sq[(((k*k-nm)%M)+M)%M]) ok.push(k); } let k0=H.isqrt(n); if(k0*k0<n) k0++; const kmax=Math.floor((n+9)/6); for(let base=Math.floor(k0/M)*M; base<=kmax; base+=M){ for(const r of ok){ const k=base+r; if(k<k0) continue; if(k>kmax) return NaN; const m2=k*k-n; const b=H.isqrt(m2); if(b*b===m2) return k; } } return NaN; }},
 {id:'machtsbotsing',cat:'nieuw',name:'Machtsbotsing: ±kwadraten en hogere machten',
  text:'bereken voor k = 1, 2, 3, … tegelijk k², k³, k⁵, k⁷, k¹¹, k¹³ mod n; stop zodra een rest r, of n − r, al eerder voorkwam bij een m waarvoor ggd(k − m, n) of ggd(k + m, n) echt tussen 1 en n ligt;   f(n) = (g + n/g) / 2',
  why:'Doorgeredeneerd vanuit de herhaalregel (6 dec, 09:30). Een botsing k^e ≡ m^e betekent dat k/m een e-de eenheidswortel is modulo q of p. Bij kwadraten is de enige universele partner −1, die in beide componenten zit; daardoor komt de eerste bruikbare botsing pas bij f ≈ q/2 als p klein is. Bij oneven e met e | q − 1, en bij k² ≡ −m² (als q ≡ 1 mod 4), bestaat die obstructie niet en komt de botsing al rond √n (roosterargument: determinant n, kortste vector ~√n). Gemeten op 60 semipriemen met p ≤ 13: gemiddeld 8 164 stappen tegen 49 972 voor de gewone herhaalregel; het slechtste geval blijft even traag (q − 1 zonder kleine oneven deler en q ≡ 3 mod 4). Na 50·√n stappen zonder botsing valt de kaart terug op de wortel-c-botsing. Werkt tot n = 10¹² (boven 9·10⁷ met BigInt-vermenigvuldiging, langzamer).',
  fn(n){ if(n>1000000000000) return TOO; const E=[2,3,5,7,11,13]; const maps=E.map(()=>new Map()); const K=Math.min(Math.floor(n/2), 50*H.isqrt(n)+1000);
    const pw=(k,e)=>{ let r=1, b=k%n, x=e; while(x>0){ if(x&1) r=mm(r,b,n); b=mm(b,b,n); x>>=1; } return r; };
    for(let k=1;k<=K;k++){ for(let t=0;t<E.length;t++){ const r=pw(k,E[t]); const mp=maps[t];
        for(const rr of [r,(n-r)%n]){ if(mp.has(rr)){ const m=mp.get(rr); for(const g of [gcd(Math.abs(k-m),n),gcd(k+m,n)]) if(g>1&&g<n) return (g+n/g)/2; } }
        if(!mp.has(r)) mp.set(r,k); } }
    return FORMULAS.find(F=>F.id==='wortelc').fn(n); }},
 {id:'cykel',cat:'nieuw',name:'Cykelbotsing (idee 20): x → x² + c, ggd met een eerdere waarde',
  text:'x₀ = 2, x_{i+1} = x_i² + c mod n; vergelijk x_i met x_{2i}: zodra g = ggd(x_{2i} − x_i, n) echt tussen 1 en n ligt is g een factor;   f(n) = (g + n/g)/2',
  why:'Uit idee 20 van de gebruiker + de ggd-detectie van de t-botsing (6 dec, 10:30 CET). Een botsing modulo p alléén (dichtheid 1/p, dus na ~√p stappen) dwingt een cykel af in de reeks modulo p; die cykel is zonder p te kennen zichtbaar via de ggd. Kosten ~√p = n^{1/4} stappen en O(1) geheugen: in Python 30 cijfers in 3 s, 32 in 34 s, vastlopend rond 34–36 cijfers. Dit is de enige schaalbare methode van de dag en valt samen met Pollards rho-methode (1975). Hier tot 9·10¹⁵ (grens van de getalinvoer van de pagina).',
  fn(n){ if(n>9e15) return TOO; const nb=BigInt(n); const cap=50*Math.ceil(Math.sqrt(Math.sqrt(n)))+1000;
    for(const c of [1n,2n,3n,5n,7n]){ let x=2n,y=2n,g=1n,steps=0; const F=v=>(v*v+c)%nb; while(g===1n&&steps<cap){ x=F(x); y=F(F(y)); g=gcdB(x>y?x-y:y-x,nb); steps++; } if(g>1n&&g<nb){ const gg=Number(g); return (gg+n/gg)/2; } }
    return NaN; }},
 {id:'floorsom2',cat:'nieuw',name:'Floor-som-formule met √n-evaluatie',
  text:'S(N) = Σ_{d=1}^{N} d·⌊N/d⌋;   f(n) = ( S(n) − S(n−1) − n − 1 ) / 2.   Groepeer gelijke quotiënten q = ⌊N/d⌋: elke groep is een rekenkundige rij, dus S(N) kost ~2√N termen.',
  why:'Formule-logica (6 dec, 10:35 CET). S(n) − S(n−1) = Σ_d d·(⌊n/d⌋ − ⌊(n−1)/d⌋) = Σ_{d|n} d = σ(n) = 1 + p + q + n, dus f = (σ(n) − n − 1)/2. Zonder zoeken, zonder botsingen, zonder zeef: een gesloten floor-som, exact voor elke semipriem (587/587; 14 cijfers in 2,7 s in Python). Kosten ~√n zoals alle methoden van vandaag; de groepering van quotiënten is het klassieke hyperbool-argument (Dirichlet), en met het tellen van roosterpunten onder de hyperbool via convexe omhullenden zou S(N) in ~n^{1/3} kunnen — nog steeds exponentieel in het aantal cijfers. Werkt tot n = 10¹².',
  fn(n){ if(n>1000000000000) return TOO; const big=n>30000000; const S=N=>{ if(!big){ let tot=0, d=1; while(d<=N){ const q=Math.floor(N/d), hi=Math.floor(N/q); tot+=q*((d+hi)*(hi-d+1)/2); d=hi+1; } return tot; } let tot=0n; const Nb=BigInt(N); let d=1; while(d<=N){ const q=Math.floor(N/d), hi=Math.floor(N/q); tot+=BigInt(q)*BigInt(d+hi)*BigInt(hi-d+1)/2n; d=hi+1; } return tot; }; if(!big) return (S(n)-S(n-1)-n-1)/2; const sig=S(n)-S(n-1); return Number((sig-BigInt(n)-1n)/2n); }},
 {id:'tbotsing',cat:'nieuw',name:'t-botsing: resten kwadrateren, één opzoeking per stap',
  text:'r_k = k² mod n;   t_k = (r_k² + r_k) mod n;   bij de eerste k met t_k = t_j (j < k) is g = ggd(r_k − r_j, n) of ggd(r_k + r_j + 1, n) een factor (anders doorgaan);   f(n) = (g + n/g)/2',
  why:'Uit idee 17 van de gebruiker (6 dec, 10:05 CET). t_k = t_j betekent n | (r_k − r_j)(r_k + r_j + 1). Een "gemengde" botsing (r_k ≡ r_j mod p én r_k ≡ −r_j − 1 mod q, d.w.z. k ≡ ±j mod p en k² + j² ≡ −1 mod q) is detecteerbaar als gewone gelijkheid van t-waarden en verraadt p via de ggd. Omdat k² + j² ≡ −1 modulo elke priem oplosbaar is, is er geen voorwaarde op n. Kosten ~√n stappen met één hash-opzoeking per stap: 0/400 mislukkingen, mediaan 0,9·√n, tegen ≈ 9·√n opzoekingen voor de wortel-c-botsing. Bij priemen botst t ook (rond 1,4·√n) maar zonder factor; dan geeft de kaart NaN. Werkt tot n = 10¹².',
  fn(n){ if(n>1000000000000) return TOO; const big=n>=94906265, nb=BigInt(n); const seen=new Map(); const K=Math.min(Math.floor(n/2), 40*H.isqrt(n)+1000);
    for(let k=1;k<=K;k++){ const r=(k*k)%n; const t=big?Number((BigInt(r)*BigInt(r)+BigInt(r))%nb):(r*r+r)%n;
      if(seen.has(t)){ const [j,rj]=seen.get(t); for(const g of [gcd(Math.abs(r-rj),n),gcd(r+rj+1,n)]) if(g>1&&g<n) return (g+n/g)/2; }
      else seen.set(t,[k,r]); }
    return NaN; }},
 {id:'driehoek',cat:'nieuw',name:'Eerste herhaald driehoeksgetal: 2p en q als wortels',
  text:'bereken 0, 1, 3, 6, 10, … (k(k+1)/2) mod n vanaf k = 0; K = het eerste k waarvan de rest al eerder voorkwam;   2p en q zijn de wortels van x² − (2K+1)·x + 2n = 0;   f(n) = (p + q)/2',
  why:'Gevonden door de gebeurtenis-agent (6 dec, 10:55), zelf nagerekend 587/587. Bewijs: T_k ≡ T_m betekent n | (k−m)(k+m+1); die twee factoren hebben ongelijke pariteit, dus de kleinste botsing heeft {k−m, k+m+1} = {2p, q} (niet {p, q}), waaruit K = (2p+q−1)/2 en 2K+1 = 2p+q, (2p)·q = 2n. Anders dan bij kwadraten komen p en q er dus apart uit, als wortels van een vierkantsvergelijking. Stappen: K ≈ q/2 + p, vergelijkbaar met de herhaalregel.',
  fn(n){ if(big(n)) return TOO; const seen=new Set(); let K=-1; for(let k=0;k<n;k++){ const t=(k*(k+1)/2)%n; if(seen.has(t)){ K=k; break; } seen.add(t); } if(K<0) return NaN; const S=2*K+1, D=S*S-8*n; if(D<0) return NaN; const r=H.isqrt(D); if(r*r!==D) return NaN; const a=(S-r)/2, b=(S+r)/2; const ev=a%2===0?a:b, od=a%2===0?b:a; if(ev%2!==0||ev<4||(ev/2)*od!==n) return NaN; return (ev/2+od)/2; }},
 {id:'wortelc',cat:'nieuw',name:'Wortel-c-botsing: k² ≡ c·m² en twee relaties combineren',
  text:'voor k = 1, 2, 3, …: bewaar k² mod n; zoek een eerdere m met k² ≡ c·m² (mod n) voor kleine c (−13 … 13); zodra je voor dezelfde c twee relaties (k₁,m₁), (k₂,m₂) hebt, is (k₁m₂)² ≡ (k₂m₁)², en g = ggd(k₁m₂ − k₂m₁, n) geeft de factor;   f(n) = (g + n/g)/2',
  why:'Doorgeredeneerd vanuit het roosterbeeld (6 dec, 10:25). Een relatie k² ≡ c·m² betekent k ≡ ±√c·m of ±u√c·m (mod n): vier roosters van determinant n, elk met een kortste vector ~√n. Twee relaties uit verschillende tekenklassen (kans ½ per paar) geven een echte kwadraatbotsing. Anders dan bij de machtsbotsing is er geen voorwaarde op q − 1 nodig: gemeten 60/60 op de "moeilijke" n (q ≡ 3 mod 4, (q−1)/2 priem) en 100/100 algemeen, k/√n mediaan 1,0, maximum 1,8. Dus ~√n stappen in plaats van ~n/6, voor zover gemeten altijd. Eerlijk: twee verschillende wortels van c geven een factor — dat is Eulers oude truc (c = −1) in algemene vorm; het nieuwe is het rooster-argument dat voorspelt dat beide relaties al bij ~√n liggen. Constante factoren (09:20 CET): alleen c met Jacobi-symbool (c/n) = +1 worden geprobeerd (c met −1 kan nooit een kwadraat zijn modulo beide priemen; halveert het werk, zelfde stappen), en k³-botsingen lopen mee (−20% stappen): werk ≈ 8·√n hash-opzoekingen i.p.v. 18·√n. Na 30·√n stappen zonder succes valt de kaart terug op de versnelde herhaalregel. Werkt tot n = 10¹² (boven 9·10⁷ met BigInt-vermenigvuldiging; bij 12 cijfers enkele seconden).',
  fn(n){ if(n>1000000000000) return TOO; const inv=(a)=>minv(a,n);
    const C=[]; for(let c=-13;c<=13;c++){ if(c===0||c===1||c===4||c===9||c===-4||c===-9) continue; if(jacobi(((c%n)+n)%n,n)!==1) continue; const ic=inv(((c%n)+n)%n); if(ic!==null) C.push([c,ic]); }
    const A=new Map(); const rels=new Map(); const K=Math.min(Math.floor(n/2), 30*H.isqrt(n)+1000); const C3=new Map(); const big=n>=94906265, nb=BigInt(n); const Cb=C.map(([c,ic])=>[c,ic,BigInt(ic)]);
    for(let k=1;k<=K;k++){ const r=(k*k)%n; const rb=big?BigInt(r):0n;
      if(A.has(r)){ const m=A.get(r); for(const g of [gcd(k-m,n),gcd(k+m,n)]) if(g>1&&g<n) return (g+n/g)/2; }
      { const r3=big?Number((rb*BigInt(k))%nb):(r*k)%n; for(const rr of [r3,(n-r3)%n]){ if(C3.has(rr)){ const m=C3.get(rr); for(const g of [gcd(Math.abs(k-m),n),gcd(k+m,n)]) if(g>1&&g<n) return (g+n/g)/2; } } if(!C3.has(r3)) C3.set(r3,k); }
      for(const [c,ic,icb] of Cb){ const t=big?Number((rb*icb)%nb):(r*ic)%n; if(A.has(t)){ const m=A.get(t); const L=rels.get(c)||[]; for(const [k2,m2] of L){ const g=gcd(Math.abs(k*m2-k2*m),n); if(g>1&&g<n) return (g+n/g)/2; } L.push([k,m]); rels.set(c,L); } }
      if(!A.has(r)) A.set(r,k); }
    return FORMULAS.find(F=>F.id==='herhaling2').fn(n); }},
 {id:'grondtallen',cat:'nieuw',name:'Cijfersommen in alle grondtallen',
  text:'A(m) = Σ_{b=2}^{m} (cijfersom van m in grondtal b);   f(n) = ( n + 1 − (A(n) − A(n−1)) ) / 2',
  why:'Nieuwe identiteit (06:30). Cijfersom s_b(m) = m − (b−1)·Σ_j ⌊m/b^j⌋; in het verschil A(n) − A(n−1) overleven alleen de grondtallen b die n delen, en voor kwadraatvrije n komt er n + 1 − (p + q) uit. In de regel staat geen deler, ggd of wortel: alleen "schrijf n in elk grondtal op en tel de cijfers". 587/587 gecontroleerd (980/980 door de reviewer). De som A(m) zelf is OEIS A043306; de koppeling van het verschil aan p + q is hier nieuw.',
  fn(n){ if(n>1000000) return TOO; const A=m=>{ let s=0; for(let b=2;b<=m;b++){ let x=m; while(x>0){ s+=x%b; x=Math.floor(x/b); } } return s; }; return (n+1-(A(n)-A(n-1)))/2; }},
 {id:'elfproef',cat:'nieuw',name:'Elfproef in elk grondtal',
  text:'Alt(m) = Σ_{b=2}^{m} (alternerende cijfersom van m in grondtal b: d₀ − d₁ + d₂ − …);   f(n) = ( n − 5 − (Alt(n) − Alt(n−1)) ) / 2',
  why:'Gevonden door de grondtallen-agent (6 dec, 10:05), zelf nagerekend: 587/587. De alternerende cijfersom is de "elfproef" (deelbaarheid door b+1). Zelfde mechanisme als de gewone cijfersommen: van m−1 naar m verandert óf alleen het laatste cijfer, óf een blok eind-(b−1)-cijfers, en dat blok verraadt precies de grondtallen b die m delen. Structuurstelling van de agent: elke cijfersgewijs lineaire statistiek geeft zo een delersom Σ_{b|n} g(b); hier g(b) = b, dus p + q.',
  fn(n){ if(n>1000000) return TOO; const Alt=m=>{ let t=0; for(let b=2;b<=m;b++){ let x=m, sg=1; while(x>0){ t+=sg*(x%b); x=Math.floor(x/b); sg=-sg; } } return t; }; return (n-5-(Alt(n)-Alt(n-1)))/2; }},
 {id:'wortelsplitsing',cat:'nieuw',name:'Cijfersommen gesplitst bij √n: p en q apart',
  text:'p = ⌊√n⌋ − Σ_{b=2}^{⌊√n⌋} ( s_b(n) − s_b(n−1) ),   q = n/p,   f(n) = (p + q) / 2',
  why:'Grondtallen-agent (10:05), zelf nagerekend 587/587. Het verschil s_b(n) − s_b(n−1) is 1 − (b−1)·[b | n]; onder √n deelt alleen b = p, dus de som is ⌊√n⌋ − 1 − (p−1) = ⌊√n⌋ − p. Eerlijk gezegd is dit "de enige deler onder √n" in cijferkostuum, maar het leest p af zonder één deeltest: schrijf n en n−1 in de grondtallen tot √n, tel de cijfers, trek af.',
  fn(n){ if(big(n)) return TOO; const r=H.isqrt(n); const sb=(m,b)=>{ let t=0; while(m>0){ t+=m%b; m=Math.floor(m/b); } return t; }; let acc=0; for(let b=2;b<=r;b++) acc+=sb(n,b)-sb(n-1,b); const p=r-acc; if(p<2||n%p!==0) return NaN; return (p+n/p)/2; }},
 {id:'cosinus',cat:'nieuw',name:'Dubbele cosinussom',
  text:'f(n) = ½ · Σ_{k=2}^{n−1} Σ_{j=0}^{k−1} cos( 2π · j · n / k )',
  why:'Zuiver analytisch: geen ⌊⌋, mod, ggd of "deelt". De binnensom is k als k | n en 0 anders (som van alle k-de eenheidswortels tot de macht n), dus de dubbelsom is σ(n) − 1 − n = p + q. O(n²) termen, daarom beperkt tot n ≤ 2500.',
  fn(n){ if(n>2500) return TOO; let s=0; for(let k=2;k<n;k++){ for(let j=0;j<k;j++) s+=Math.cos(2*Math.PI*j*n/k); } return Math.round(s)/2; }},
 {id:'veelhoeken',cat:'nieuw',name:'Regelmatige veelhoeken in de n-hoek',
  text:'tel de verzamelingen van ≥ 3 hoekpunten van een regelmatige n-hoek die zelf een regelmatige veelhoek vormen (een ster met dezelfde hoekpunten telt niet apart);   f(n) = (aantal − 1) / 2',
  why:'Meetkundige formulering (06:30). Zo\'n veelhoek is een baan van de rotatie "stap s"; voor elke deler k ≥ 3 van n zijn er n/k regelmatige k-hoeken, dus het aantal is q + p + 1 = 2f + 1. De pagina telt de banen letterlijk af (zonder delers), daarom beperkt tot n ≤ 1000.',
  fn(n){ if(n>1000) return TOO; const seen=new Set(); for(let s=1;s<n;s++){ const vis=new Uint8Array(n); for(let i=0;i<n;i++){ if(vis[i]) continue; const orb=[]; let x=i; do{ vis[x]=1; orb.push(x); x=(x+s)%n; }while(x!==i); if(orb.length>=3) seen.add(orb.sort((a,b)=>a-b).join(',')); } } return (seen.size-1)/2; }},
 {id:'bitrijtjes',cat:'nieuw',name:'Draaisymmetrische bitrijtjes',
  text:'N = aantal rijtjes van n bits dat gelijk is aan een echte rotatie van zichzelf;   N + 2 = 2^p + 2^q, dus p en q zijn de posities van de twee enen in N + 2;   f(n) = (p + q) / 2',
  why:'Combinatorische formulering (06:30). Er zijn n·L(n) aperiodieke rijtjes met L(n) = (1/n)·Σ_{d|n} μ(d)·2^{n/d} (Gauss), dus N = 2^n − n·L(n) = 2^p + 2^q − 2 voor n = pq. De twee priemgetallen staan letterlijk als bits in N + 2. Voor n ≤ 16 telt de pagina de rijtjes echt af; daarboven via de Möbius-formule. De telling N is OEIS A152061; de lezing "N + 2 = 2^p + 2^q" is een gevolg dat daar niet staat.',
  fn(n){ if(n>4000) return TOO; let Nb; if(n<=16){ let N=0; const mask=(1<<n)-1; for(let s=0;s<=mask;s++){ for(let d=1;d<n;d++){ if((((s>>d)|(s<<(n-d)))&mask)===s){ N++; break; } } } Nb=BigInt(N); } else { const mu=d=>{ let r=1,x=d; for(let k=2;k*k<=x;k++){ if(x%k===0){ x/=k; if(x%k===0) return 0; r=-r; } } if(x>1) r=-r; return r; }; let L=0n; for(let d=1;d<=n;d++) if(n%d===0) L+=BigInt(mu(d))*(1n<<BigInt(n/d)); Nb=(1n<<BigInt(n))-L; } let r=Nb+2n; const bits=[]; for(let i=0;r>0n;i++){ if(r&1n) bits.push(i); r>>=1n; } return bits.length===2? (bits[0]+bits[1])/2 : NaN; }},
 {id:'periode2',cat:'nieuw',name:'Grondtal waarin 1/n periode 2 heeft',
  text:'b = kleinste grondtal ≥ 2 waarin 1/n een zuiver repeterende breuk met periode precies 2 is;   g = ggd(b − 1, n);   f(n) = (g + n/g) / 2',
  why:'Nieuwe formulering (06:40). De periode van 1/n in grondtal b is de orde van b mod n; periode 2 betekent b² ≡ 1 en b ≢ 1 (mod n). Het kleinste zo\'n b ligt onder n − 1 en is een niet-triviale wortel van 1, dus ggd(b − 1, n) is p of q. Je hoeft alleen breukontwikkelingen te bekijken. 587/587 gecontroleerd.',
  fn(n){ if(big(n)) return TOO; for(let b=2;b<n;b++){ if(gcd(b,n)!==1) continue; if(b%n!==1 && (b*b)%n===1){ const g=gcd(b-1,n); return (g>1&&g<n)? (g+n/g)/2 : NaN; } } return NaN; }},
 {id:'eenheidswortels',cat:'nieuw',name:'Afstand tot de primitieve eenheidswortels',
  text:'S = Σ over de primitieve n-de eenheidswortels ζ van 1 / |1 − ζ|²;   f(n) = ½ · √( (n+1)² − 12·S )',
  why:'Meetkundig/analytisch (06:30). |1 − ζ^k|² = 4·sin²(πk/n) en Σ_{ggd(k,n)=1} 1/sin²(πk/n) = J₂(n)/3 met Jordan-totiënt J₂(pq) = (p²−1)(q²−1) = (n+1)² − (p+q)². De som van de inverse kwadraatafstanden van het punt 1 tot de primitieve eenheidswortels legt dus p + q vast. 587/587 gecontroleerd; onafhankelijke controle 980/980 (n ≤ 5000). Numeriek: alleen k < n/2 sommeren en verdubbelen (symmetrie), anders uitdoving bij k dicht bij n.',
  fn(n){ if(n>300000) return TOO; let S=0; for(let k=1;2*k<n;k++) if(gcd(k,n)===1){ const d=2*Math.sin(Math.PI*k/n); S+=1/(d*d); } S*=2; const v=(n+1)*(n+1)-12*S; if(v<0) return NaN; const r=Math.sqrt(v), ri=Math.round(r); return Math.abs(ri-r)<1e-6*Math.max(1,r)? ri/2 : NaN; }},
 {id:'fermat',cat:'echt',name:'Kwadraatverschil (Fermat)',
  text:'f(n) = kleinste a ≥ ⌈√n⌉ waarvoor a² − n een kwadraat is',
  why:'n = a² − b² = (a−b)(a+b). Voor n = p·q zijn er precies twee oplossingen; de kleinste a is (p+q)/2. Dit is de referentie.',
  fn(n){ if(big(n)) return TOO; for(let a=csqrt(n);a<=(n+1)/2;a++) if(issq(a*a-n)) return a; return NaN; }},
 {id:'sq16',cat:'half',name:'Zeef modulo 16',
  text:'f(n) = kleinste a ≥ ⌈√n⌉ met (a² − n) mod 16 ∈ {0, 1, 4, 9}',
  why:'Fermat, maar de kwadraattest alleen modulo 16. Hoogstens 8 stappen, dus een echte formule van begrensde grootte. Raakt alle 15 bekende paren, maar slechts 20% van alle semipriemen onder 5000.',
  fn(n){ const S=new Set([0,1,4,9]); let a=csqrt(n); for(let i=0;i<64;i++,a++) if(S.has(mod(a*a-n,16))) return a; return NaN; }},
 {id:'oneven',cat:'echt',name:'Som van opeenvolgende oneven getallen',
  text:'schrijf n = a + (a+2) + … + L  (≥ 2 termen);   f(n) = (L + 1) / 2',
  why:'15 = 3+5+7, 55 = 7+9+11+13+15, 57 = 17+19+21. Voor n = p·q bestaat zo\'n schrijfwijze precies één keer: p termen met middelste term q, dus L = p + q − 1.',
  fn(n){ if(big(n)) return TOO; for(let k=2;k<n;k++){ if(n%k===0){ const a=n/k-k+1; if(a>0&&a%2===1) return (a+2*(k-1)+1)/2; } } return NaN; }},
 {id:'halftelling',cat:'echt',name:'Telling tot de helft',
  text:'f(n) = 1 + #{ 1 ≤ k ≤ (n−1)/2 : ggd(k, n) > 1 }',
  why:'Onder de helft liggen (p−1)/2 veelvouden van q en (q−1)/2 veelvouden van p, samen (p+q)/2 − 1.',
  fn(n){ if(big(n)) return TOO; let c=0; const h=Math.floor((n-1)/2); for(let k=1;k<=h;k++) if(gcd(k,n)>1) c++; return 1+c; }},
 {id:'jacobi',cat:'echt',name:'Jacobi-symbool',
  text:'f(n) = (n+1)/2 − #{ 1 ≤ k < n : (k/n) = +1 }',
  why:'Het Jacobi-symbool is +1 voor precies φ(n)/2 restklassen, en φ(n) = n + 1 − 2f.',
  fn(n){ if(big(n)) return TOO; if(n%2===0) return NaN; let c=0; for(let k=1;k<n;k++) if(jacobi(k,n)===1) c++; return (n+1)/2-c; }},
 {id:'sigma2',cat:'echt',name:'Kwadraten van de delers',
  text:'f(n) = ½ · √( Σ_{k=1}^{n} k²·(⌊n/k⌋ − ⌊(n−1)/k⌋) − (n−1)² )',
  why:'σ₂(n) = 1 + p² + q² + n² en p² + q² = (p+q)² − 2n, dus σ₂ − (n−1)² = (p+q)².',
  fn(n){ if(big(n)) return TOO; let s=0; for(let k=1;k<=n;k++) s+=k*k*(Math.floor(n/k)-Math.floor((n-1)/k)); const d=s-(n-1)*(n-1); return d<0?NaN:Math.sqrt(d)/2; }},
 {id:'buren',cat:'echt',name:'Buren die beide eenheden zijn',
  text:'f(n) = ( n + 4 − #{ x : ggd(x,n) = 1 en ggd(x+1,n) = 1 } ) / 4',
  why:'Per Chinese reststelling zijn er (p−2)(q−2) zulke x, en (p−2)(q−2) = n − 2(p+q) + 4.',
  fn(n){ if(big(n)) return TOO; let c=0; for(let x=0;x<n;x++) if(gcd(x,n)===1&&gcd(x+1,n)===1) c++; return (n+4-c)/4; }},
 {id:'euler',cat:'echt',name:'Pentagonaalrecursie van Euler (geen delers, geen ggd)',
  text:'σ(m) = Σ_{k≥1} (−1)^{k+1} [ σ(m − k(3k−1)/2) + σ(m − k(3k+1)/2) ],  σ(0) := m ;   f(n) = (σ(n) − n − 1)/2',
  why:'De delersom volgt uit zichzelf via de pentagonaalgetallen 1, 2, 5, 7, 12, 15, …; nergens wordt gedeeld of een deler gezocht. Rekent tot n = 200 000.',
  fn(n){ if(n>200000) return TOO; const s=new Float64Array(n+1); for(let m=1;m<=n;m++){ let t=0; for(let k=1;;k++){ const g1=k*(3*k-1)/2, g2=k*(3*k+1)/2; if(g1>m) break; const sg=(k%2===1)?1:-1; t+=sg*(g1===m?m:s[m-g1]); if(g2<=m) t+=sg*(g2===m?m:s[m-g2]); } s[m]=t; } return (s[n]-n-1)/2; }},
 {id:'r4',cat:'echt',name:'Vier kwadraten (Jacobi)',
  text:'f(n) = ( r₄(n)/8 − n − 1 ) / 2,   r₄(n) = #{ (a,b,c,d) ∈ ℤ⁴ : a²+b²+c²+d² = n }',
  why:'Jacobi: voor oneven n is r₄(n) = 8·σ(n). Hier geteld via r₂ en een convolutie; rekent tot n = 300 000.',
  fn(n){ if(n>300000) return TOO; if(n%2===0) return NaN; const r2=new Float64Array(n+1); const m=Math.floor(Math.sqrt(n)); for(let x=-m;x<=m;x++){ const xx=x*x; for(let y=-m;y<=m;y++){ const v=xx+y*y; if(v<=n) r2[v]++; } } let r4=0; for(let a=0;a<=n;a++) r4+=r2[a]*r2[n-a]; return (r4/8-n-1)/2; }},
 {id:'kwres',cat:'echt',name:'Kwadraatresten',
  text:'f(n) = ( 4·#{ x² mod n : 0 ≤ x < n } − n − 1 ) / 2',
  why:'Het aantal verschillende kwadraten modulo p·q is (p+1)(q+1)/4 (Chinese reststelling).',
  fn(n){ if(big(n)) return TOO; const seen=new Uint8Array(n); let c=0; for(let x=0;x<n;x++){ const r=(x*x)%n; if(!seen[r]){seen[r]=1;c++;} } return (4*c-n-1)/2; }},
 {id:'ggd',cat:'echt',name:'Ggd-som / nulparen',
  text:'f(n) = ( 4n + 1 − Σ_{k=1}^{n} ggd(k, n) ) / 4',
  why:'Σ ggd(k,n) telt ook de paren (x,y) met x·y ≡ 0 (mod n). Voor n = p·q is die som 4n − 2(p+q) + 1.',
  fn(n){ if(big(n)) return TOO; let s=0; for(let k=1;k<=n;k++) s+=gcd(k,n); return (4*n+1-s)/4; }},
 {id:'floorsom',cat:'echt',name:'Floor-som (alleen ⌊⌋ en Σ)',
  text:'f(n) = ( Σ_{k=1}^{n} k·(⌊n/k⌋ − ⌊(n−1)/k⌋) − n − 1 ) / 2',
  why:'⌊n/k⌋ − ⌊(n−1)/k⌋ is 1 precies als k een deler is; de som is dus de delersom σ(n) = 1 + p + q + n.',
  fn(n){ if(big(n)) return TOO; let s=0; for(let k=1;k<=n;k++) s+=k*(Math.floor(n/k)-Math.floor((n-1)/k)); return (s-n-1)/2; }},
 {id:'delers',cat:'echt',name:'Halve som van de echte delers',
  text:'f(n) = ½ · Σ_{d=2}^{n−1} d · [ n mod d = 0 ]',
  why:'De echte delers van p·q zijn p en q. Zelfde inhoud als de floor-som, andere notatie.',
  fn(n){ if(big(n)) return TOO; let s=0; for(let d=2;d<n;d++) if(n%d===0) s+=d; return s/2; }},
 {id:'phi',cat:'echt',name:'Copriem-telling (totiënt)',
  text:'f(n) = ( n + 1 − #{ k ≤ n : ggd(k, n) = 1 } ) / 2',
  why:'φ(pq) = (p−1)(q−1) = n − (p+q) + 1.',
  fn(n){ if(big(n)) return TOO; let c=0; for(let k=1;k<=n;k++) if(gcd(k,n)===1) c++; return (n+1-c)/2; }},
 {id:'nietcopriem',cat:'echt',name:'Niet-copriem telling, afgerond',
  text:'f(n) = ⌈ #{ k ≤ n : ggd(k, n) > 1 } / 2 ⌉',
  why:'Veelvouden van p of q tot n: q + p − 1 stuks; de helft naar boven afgerond is (p+q)/2.',
  fn(n){ if(big(n)) return TOO; let c=0; for(let k=1;k<=n;k++) if(gcd(k,n)>1) c++; return Math.ceil(c/2); }},
 {id:'collisies',cat:'echt',name:'Kwadraatcollisies',
  text:'f(n) = ( 4n + 1 − #{ (x,y) ∈ [0,n)² : x² ≡ y² (mod n) } ) / 4',
  why:'Per restklasse c telt het kwadraat van het aantal x met x² ≡ c; totaal 4φ(n) + 2(p+q) − 3 = 4n − 2(p+q) + 1.',
  fn(n){ if(big(n)) return TOO; const cnt=new Uint32Array(n); for(let x=0;x<n;x++) cnt[(x*x)%n]++; let s=0; for(let c=0;c<n;c++) s+=cnt[c]*cnt[c]; return (4*n+1-s)/4; }},
 {id:'rest',cat:'echt',name:'Restsommen',
  text:'f(n) = ( n − 2 − [ S(n) − S(n−1) ] ) / 2,   S(m) = Σ_{k=1}^{m} (m mod k)',
  why:'S(n) − S(n−1) = (n−1) − (σ(n) − n), dus de sprong in de restsom verraadt de delersom.',
  fn(n){ if(big(n)) return TOO; let a=0,b=0; for(let k=1;k<=n;k++) a+=n%k; for(let k=1;k<n;k++) b+=(n-1)%k; return (n-2-(a-b))/2; }},
 {id:'floorkw',cat:'echt',name:'Floor-kwadraten',
  text:'f(n) = ( Σ_{k=1}^{n} (⌊n/k⌋² − ⌊(n−1)/k⌋²) + 4 ) / 4 − (n+1)/2',
  why:'Σ_k (⌊n/k⌋² − ⌊(n−1)/k⌋²) = Σ_{d|n} (2n/d − 1) = 2σ(n) − 4.',
  fn(n){ if(big(n)) return TOO; let s=0; for(let k=1;k<=n;k++){ const a=Math.floor(n/k), b=Math.floor((n-1)/k); s+=a*a-b*b; } return (s+4)/4-(n+1)/2; }},
 {id:'wortel3',cat:'half',name:'Wortel plus restklasse mod 8',
  text:'f(n) = 4·⌊√n / 3⌋ + ((7 − n) mod 8) / 2',
  why:'Het mod-8-deel is een stelling: voor n ≡ 3 (mod 4) is f ≡ ((7 − n) mod 8)/2 (mod 4). Het wortel-deel is een schatting van de grootte. 7 van 10 hold-out-paren goed.',
  fn(n){ return 4*Math.floor(Math.sqrt(n)/3)+mod(7-n,8)/2; }},
 {id:'stuks',cat:'half',name:'Stuksgewijs lineair',
  text:'f(n) = (n + 9)/6  als 3 | n,   anders (n + 25)/10',
  why:'Voor n = 3q is (n+9)/6 exact; voor n = 5q is (n+25)/10 exact. Vier van de vijf opgaven hebben kleinste factor 3. Faalt zodra de kleinste factor 7 of groter is.',
  fn(n){ return n%3===0 ? (n+9)/6 : (n+25)/10; }},
 {id:'toeval1',cat:'toeval',name:'Toeval: wortel van 60·(n mod 16)',
  text:'f(n) = ⌈√(60 · (n mod 16))⌉ mod 13',
  why:'Gevonden door een enumerator over 4 miljoen uitdrukkingen. Drie constanten, nul inhoud; 0 van 10 hold-out-paren goed.',
  fn(n){ return mod(csqrt(60*mod(n,16)),13); }},
 {id:'toeval2',cat:'toeval',name:'Toeval: binaire omkering',
  text:'f(n) = ⌊ bitrev(n + 30) / 10 ⌋',
  why:'bitrev keert de binaire cijfers om: 45→45, 51→51, 69→81, 85→85, 87→117. Twee constanten; 1 van 10 hold-out-paren goed.',
  fn(n){ return Math.floor(H.bitrev(n+30)/10); }},
 {id:'toeval3',cat:'toeval',name:'Toeval: wortel plus grootste cijfer',
  text:'f(n) = ⌈√n⌉ + ( 10 mod grootste cijfer van (n − 10) )',
  why:'Alles wat "f − ⌈√n⌉ = 0,0,1,0,3" nabootst scoort op kleine getallen redelijk, omdat die stap daar vaak 0 is.',
  fn(n){ const m=H.maxdig(n-10); return m? csqrt(n)+mod(10,m) : NaN; }},
 {id:'toeval4',cat:'toeval',name:'Toeval: wortel plus (−n mod 5) mod 4',
  text:'f(n) = ⌈√n⌉ + ((−n) mod 5) mod 4',
  why:'Kleinste gevonden uitdrukking van deze vorm (grootte 6).',
  fn(n){ return csqrt(n)+mod(mod(-n,5),4); }},
 {id:'toeval5',cat:'toeval',name:'Toeval: cijfersom in basis 5',
  text:'f(n) = cijfersom₅( | 25 − n(n−1)/2 | )',
  why:'25 − n(n−1)/2 = −80, −185, −716, −1460, −1571; in basis 5 is dat 310, 1220, 10331, 21320, 22241 met cijfersommen 4, 5, 8, 8, 11. Leuk, leeg.',
  fn(n){ let v=Math.abs(25-n*(n-1)/2), s=0; while(v>0){ s+=v%5; v=Math.floor(v/5); } return s; }},
 {id:'toeval6',cat:'toeval',name:'Toeval: wortel plus 500500 mod n',
  text:'f(n) = ⌈√n⌉ + ⌊ (500500 mod n) / 13 ⌋',
  why:'500500 is het duizendste driehoeksgetal, een constante die de enumerator toevallig had. 7 van 10 hold-out-paren goed omdat f − ⌈√n⌉ bij kleine n vaak 0 is.',
  fn(n){ return csqrt(n)+Math.floor(mod(500500,n)/13); }},
 {id:'toeval7',cat:'toeval',name:'Toeval: bits van n³ − 171',
  text:'f(n) = aantal enen in de binaire schrijfwijze van n³ − 171',
  why:'Kleinste uitdrukking (6 symbolen) die de enumerator vond voor alle 5 paren. 0 van 10 hold-out-paren goed en 1% van alle 587 oneven semipriemen ≤ 3000: puur toeval.',
  fn(n){ const v=BigInt(n)**3n-171n; return (v<0n?-v:v).toString(2).split('1').length-1; }},
 {id:'toeval8',cat:'toeval',name:'Toeval: b via ⌊√(3n)⌋ en ggd(n², 45)',
  text:'b = ⌊√(3n)⌋ − 14 + cijfersom(ggd(n², 45));   f(n) = √(n + b²)',
  why:'Grootste-hold-out-treffer van de enumerator (alle 15 toetsparen goed), maar op alle 587 oneven semipriemen ≤ 3000 slechts 3,6%: ⌊√(3n)⌋ − 14 benadert b = (q−p)/2 alleen in het bereik 15…120 toevallig goed.',
  fn(n){ const b=H.isqrt(3*n)-14+H.dsum(H.gcd(n*n,45)); const m=n+b*b; return issq(m)? H.isqrt(m) : NaN; }},
 {id:'lagrange',cat:'toeval',name:'Nep: interpolatiepolynoom',
  text:'P(n) = n⁴/16320 − 11n³/1360 + 999n²/2720 − 26887n/4080 + 48315/1088',
  why:'Door vijf punten gaat altijd precies één vierdegraads polynoom. Vijf vrije parameters op vijf punten: past perfect, voorspelt niets (65 → 40,4).',
  fn(n){ return n**4/16320-11*n**3/1360+999*n*n/2720-26887*n/4080+48315/1088; }},
 {id:'lin8',cat:'toeval',name:'Toeval: beste lineaire combinatie',
  text:'f(n) = 15½ − 2·⌊(n mod 19)/6⌋ − ((n mod 64) mod 24)/2',
  why:'Beste van 250 413 exacte passingen van de vorm α·g₁(n) + β·g₂(n) + γ; raakte 8 van 10 hold-out-paren, maar mod 19 en mod 64 betekenen niets.',
  fn(n){ return 15.5-2*Math.floor(mod(n,19)/6)-mod(mod(n,64),24)/2; }},
];

// ---------- state ----------
let tests=GIVEN.map(([n,f])=>({n,f,given:true}));
let customExpr='';
try{ const saved=JSON.parse(localStorage.getItem('getalregel-tests')||'[]'); if(Array.isArray(saved)) saved.forEach(t=>{ if(Number.isInteger(t.n)&&t.n>0) tests.push({n:t.n,f:(t.f===null||t.f===undefined||t.f==='')?null:Number(t.f),given:false}); }); customExpr=localStorage.getItem('getalregel-custom')||''; }catch(e){}
function save(){ try{ localStorage.setItem('getalregel-tests',JSON.stringify(tests.filter(t=>!t.given).map(t=>({n:t.n,f:t.f})))); localStorage.setItem('getalregel-custom',customExpr); }catch(e){} }

const cache=new Map();
function evalF(F,n){ const key=F.id+':'+n; if(F.id!=='custom'&&cache.has(key)) return cache.get(key); let v; try{ v=F.fn(n); }catch(e){ v=NaN; } if(typeof v==='number'&&!Number.isFinite(v)) v=NaN; if(F.id!=='custom') cache.set(key,v); return v; }
function fmt(v){ if(v===TOO) return TOO; if(typeof v!=='number'||Number.isNaN(v)) return '—'; if(Number.isInteger(v)) return String(v); return (Math.round(v*1000)/1000).toString(); }
function same(v,f){ return typeof v==='number'&&Math.abs(v-f)<1e-9; }

// ---------- render ----------
const $=id=>document.getElementById(id);
function renderTests(){
  const tb=$('tests'); tb.innerHTML='';
  tests.forEach((t,i)=>{
    const ref=evalF(FORMULAS[0],t.n);
    const tr=document.createElement('tr');
    tr.innerHTML=`<td class="num">${t.n}</td><td class="num">${t.f===null?'<span class="given">—</span>':t.f}</td><td class="ref">${fmt(ref)}</td><td>${t.given?'<span class="given">gegeven</span>':`<button class="x" type="button" data-i="${i}" aria-label="verwijder ${t.n}">×</button>`}</td>`;
    tb.appendChild(tr);
  });
  tb.querySelectorAll('button.x').forEach(b=>b.addEventListener('click',()=>{ tests.splice(+b.dataset.i,1); save(); renderAll(); }));
}
function cardFor(F){
  const scored=tests.filter(t=>t.f!==null);
  let okc=0, badc=0;
  const chips=tests.map(t=>{ const v=evalF(F,t.n); let cls='na'; if(t.f!==null&&v!==TOO){ if(same(v,t.f)){cls='ok';okc++;} else {cls='bad';badc++;} } return `<span class="chip ${cls}"><b>${t.n}→</b>${fmt(v)}</span>`; }).join('');
  const works= badc===0 && okc>0;
  const status= scored.length===0 ? '<span class="status na">geen verwachtingen</span>' : works ? `<span class="status ok">werkt · ${okc}/${okc+badc}</span>` : `<span class="status bad">faalt · ${okc}/${okc+badc}</span>`;
  const html=`<article class="card" data-works="${works}"><div class="card-head"><span class="name">${F.name}</span><span class="tag ${F.cat}">${F.cat==='echt'?'echt':F.cat==='half'?'half echt':F.cat==='nieuw'?'nieuw':'toeval'}</span>${status}</div><div class="formula">${F.text}</div><div class="why">${F.why}</div><div class="chips">${chips}</div></article>`;
  return {html,works};
}
function renderCards(){
  const only=$('only-working').checked; const box=$('cards'); box.innerHTML='';
  let shown=0, total=FORMULAS.length, working=0;
  FORMULAS.forEach(F=>{ const {html,works}=cardFor(F); if(works) working++; if(!only||works){ box.insertAdjacentHTML('beforeend',html); shown++; } });
  $('counts').textContent=`${working} van ${total} formules kloppen op alle tests${only&&shown<total?` · ${total-shown} verborgen`:''}`;
}
function renderCustom(){
  const box=$('custom-card'); const err=$('custom-err'); box.innerHTML=''; err.hidden=true;
  const expr=customExpr.trim(); if(!expr) return;
  let fn;
  try{ const f=new Function(...Object.keys(H),'n','"use strict"; return ('+expr+');'); fn=n=>{ const v=f(...Object.values(H),n); if(typeof v!=='number') throw new Error('geen getal'); return v; }; fn(15); }
  catch(e){ err.textContent='Kan de formule niet lezen: '+(e.message||e)+(expr.includes('^')?' — gebruik ** voor machten; ^ is XOR.':''); err.hidden=false; return; }
  const F={id:'custom',cat:'eigen',name:'Eigen formule',text:expr,why:'',fn};
  const {html}=cardFor(F); box.innerHTML=html.replace('<span class="tag eigen">eigen</span>','<span class="tag half">eigen</span>');
}
function renderAll(){ renderTests(); renderCards(); renderCustom(); }
function renderSpoor(n){
  const out=$('spoor-out'); if(!Number.isInteger(n)||n<3){ out.innerHTML=''; return; }
  if(n>3000000){ out.innerHTML='<div class="err">n te groot voor het spoor (maximaal 3 000 000).</div>'; return; }
  const seen=new Map(); const rs=[]; let k=1,m=0,r=0;
  for(k=1;k<n;k++){ r=(k*k)%n; if(seen.has(r)){ m=seen.get(r); break; } seen.set(r,k); rs.push(r); }
  if(k>=n){ out.innerHTML='<div class="err">geen herhaling gevonden</div>'; return; }
  let k2=0; for(let kk=k+1;kk<n&&2*kk<n+1;kk++){ if(seen.has((kk*kk)%n)){ k2=kk; break; } seen.set((kk*kk)%n,kk); }
  const chip=(i,v,cls)=>`<span class="chip ${cls}"><b>${i}²</b> ${v}</span>`;
  const show=i=>chip(i+1,rs[i],(i+1)===m?'ok':'');
  let parts;
  if(rs.length<=60){ parts=rs.map((_,i)=>show(i)); }
  else { const head=[...Array(30).keys()].map(show); const tail=[...Array(20).keys()].map(j=>show(rs.length-20+j)); const mid=(m>30&&m<=rs.length-20)?[show(m-1)]:[]; parts=[...head,'<span class="chip na">… '+(rs.length-50-mid.length)+' meer …</span>',...mid,...tail]; }
  parts.push(chip(k,r,'bad'));
  const a=k-m,b=k+m; const root=csqrt(n);
  const verdict=(2*k===n+1)
    ? `<p>Eerste herhaling pas bij k = (n+1)/2 = ${k}: <strong>${n} is priem</strong>, er is geen f.</p>`
    : `<p>Rest ${r} kwam eerder voor bij m = ${m}. Dus k − m = ${a} en k + m = ${b} (product ${a*b}${a*b===n?' = n':' ≠ n: n heeft meer dan twee priemfactoren'}), en <strong>f(${n}) = ${k}</strong> na ${k} stappen, waarvan ${Math.max(0,k-root)} boven ⌈√n⌉ = ${root}.</p>${k2?`<p>Tweede herhaling bij k₂ = ${k2}: het verschil k₂ − k₁ = ${k2-k} is de kleinste priemfactor, en 3k₁ − k₂ = ${3*k-k2} de grootste${(k2-k)*(3*k-k2)===n?'':' (klopt hier niet: n is geen semipriem)'}.</p>`:''}`;
  let stappen='';
  if(2*k!==n+1){ const a1=stepsMachts(n), a2=stepsWortelc(n); const sq=csqrt(n);
    const a3=stepsT(n);
    stappen=`<p><b>Stappen tot de factor</b> (√n ≈ ${sq}): herhaalregel ${k} (vanaf ⌈√n⌉: ${Math.max(0,k-sq)+1}) · machtsbotsing ${a1?a1.k+' (e = '+a1.e+')':'geen botsing binnen 50√n'} · wortel-c ${a2?a2.k+' (c = '+a2.c+', ≈9 opzoekingen/stap)':'geen binnen 30√n'} · t-botsing ${a3?a3.k+' (1 opzoeking/stap)':'geen binnen 40√n'}.</p>`; }
  out.innerHTML=`<div class="chips">${parts.join('')}</div>${verdict}${stappen}`;
}
function stepsMachts(n){ const E=[2,3,5,7,11,13]; const maps=E.map(()=>new Map()); const K=Math.min(Math.floor(n/2), 50*H.isqrt(n)+1000);
  const pw=(k,e)=>{ let r=1,b=k%n,x=e; while(x>0){ if(x&1) r=(r*b)%n; b=(b*b)%n; x>>=1; } return r; };
  for(let k=1;k<=K;k++){ for(let t=0;t<E.length;t++){ const r=pw(k,E[t]); const mp=maps[t]; for(const rr of [r,(n-r)%n]){ if(mp.has(rr)){ const m=mp.get(rr); for(const g of [gcd(Math.abs(k-m),n),gcd(k+m,n)]) if(g>1&&g<n) return {k,e:E[t]}; } } if(!mp.has(r)) mp.set(r,k); } }
  return null; }
function stepsWortelc(n){ const inv=a=>{ let r0=n,r1=((a%n)+n)%n,s0=0,s1=1; while(r1){ const q=Math.floor(r0/r1); [r0,r1]=[r1,r0-q*r1]; [s0,s1]=[s1,s0-q*s1]; } return r0===1?((s0%n)+n)%n:null; };
  const C=[]; for(let c=-13;c<=13;c++){ if(c===0||c===1||Math.abs(c)===4||Math.abs(c)===9) continue; if(jacobi(((c%n)+n)%n,n)!==1) continue; const ic=inv(c); if(ic!==null) C.push([c,ic]); }
  const A=new Map(), rels=new Map(); const K=Math.min(Math.floor(n/2), 30*H.isqrt(n)+1000);
  for(let k=1;k<=K;k++){ const r=(k*k)%n; if(A.has(r)){ const m=A.get(r); for(const g of [gcd(k-m,n),gcd(k+m,n)]) if(g>1&&g<n) return {k,c:1}; }
    for(const [c,ic] of C){ const t=(r*ic)%n; if(A.has(t)){ const m=A.get(t); const L=rels.get(c)||[]; for(const [k2,m2] of L){ const g=gcd(Math.abs(k*m2-k2*m),n); if(g>1&&g<n) return {k,c}; } L.push([k,m]); rels.set(c,L); } }
    if(!A.has(r)) A.set(r,k); }
  return null; }
function stepsT(n){ const seen=new Map(); const K=Math.min(Math.floor(n/2), 40*H.isqrt(n)+1000);
  for(let k=1;k<=K;k++){ const r=(k*k)%n; const t=(r*r+r)%n; if(seen.has(t)){ const [j,rj]=seen.get(t); for(const g of [gcd(Math.abs(r-rj),n),gcd(r+rj+1,n)]) if(g>1&&g<n) return {k,g}; } else seen.set(t,[k,r]); }
  return null; }
function renderRooster(n){
  const cv=$('rooster'); if(!cv||!cv.getContext) return; const ctx=cv.getContext('2d'); const W=cv.width; ctx.clearRect(0,0,W,W);
  if(!Number.isInteger(n)||n<15||n>4000){ ctx.fillStyle='#888'; ctx.font='16px sans-serif'; ctx.fillText('roosterbeeld alleen voor 15 ≤ n ≤ 4000', 20, 40); return; }
  const K=Math.floor(n/2); const sc=(W-20)/K; const X=m=>10+m*sc, Y=k=>W-10-k*sc;
  const sq=new Array(K+1); for(let k=0;k<=K;k++) sq[k]=(k*k)%n;
  const inv=a=>{ let r0=n,r1=((a%n)+n)%n,s0=0,s1=1; while(r1){ const q=Math.floor(r0/r1); [r0,r1]=[r1,r0-q*r1]; [s0,s1]=[s1,s0-q*s1]; } return r0===1?((s0%n)+n)%n:null; };
  const byval=new Map(); for(let m=1;m<=K;m++){ const v=sq[m]; if(!byval.has(v)) byval.set(v,[]); byval.get(v).push(m); }
  const dark=matchMedia&&matchMedia('(prefers-color-scheme: dark)').matches&&document.documentElement.dataset.theme!=='light'||document.documentElement.dataset.theme==='dark';
  ctx.fillStyle=dark?'#777':'#bbb';
  for(const c of [-1,2,-2,3,-3]){ const ic=inv(c); if(ic===null) continue; for(let k=2;k<=K;k++){ const t=(sq[k]*ic)%n; const L=byval.get(t); if(L) for(const m of L) if(m<k) ctx.fillRect(X(m)-1,Y(k)-1,2.4,2.4); } }
  let first=null; ctx.fillStyle=dark?'#6fb0ff':'#1d5fb4';
  for(let k=2;k<=K;k++){ const L=byval.get(sq[k]); if(!L) continue; for(const m of L){ if(m<k){ ctx.fillRect(X(m)-1.5,Y(k)-1.5,3.4,3.4); if(!first) first=[m,k]; } } }
  if(first){ ctx.strokeStyle=dark?'#e3bb4f':'#c0392b'; ctx.lineWidth=2; ctx.beginPath(); ctx.arc(X(first[0]),Y(first[1]),7,0,2*Math.PI); ctx.stroke(); ctx.fillStyle=ctx.strokeStyle; ctx.font='13px sans-serif'; ctx.fillText(`(b, f) = (${first[0]}, ${first[1]})`, Math.min(X(first[0])+10, W-150), Y(first[1])-10); }
  ctx.fillStyle=dark?'#aaa':'#555'; ctx.font='12px sans-serif'; ctx.fillText('m →', W-40, W-14); ctx.save(); ctx.translate(14,60); ctx.rotate(-Math.PI/2); ctx.fillText('k →',0,0); ctx.restore();
}

$('addform').addEventListener('submit',e=>{ e.preventDefault(); const n=parseInt($('in-n').value,10); if(!Number.isInteger(n)||n<1) return; const fs=$('in-f').value.trim(); const f=fs===''?null:Number(fs); if(fs!==''&&!Number.isFinite(f)) return; tests.push({n,f,given:false}); save(); $('in-n').value=''; $('in-f').value=''; renderAll(); $('in-n').focus(); });
$('only-working').addEventListener('change',renderCards);
const ce=$('custom-expr'); ce.value=customExpr; ce.addEventListener('input',()=>{ customExpr=ce.value; save(); renderCustom(); });
$('spoorform').addEventListener('submit',e=>{ e.preventDefault(); const nn=parseInt($('spoor-n').value,10); renderSpoor(nn); renderRooster(nn); });
{ const last=tests.filter(t=>!t.given).slice(-1)[0]; const n0=last?last.n:77; $('spoor-n').value=n0; renderSpoor(n0); renderRooster(n0); }
renderAll();
})();
