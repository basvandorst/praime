'use strict';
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
  text:'zelfde regel, maar: begin bij k = ⌈√n⌉, stop bij (n + 9)/6, en test alleen de k waarvoor k² − n een kwadraat is modulo M = 16·9·5·7·11 = 55440',
  why:'Drie versnellingen zonder nieuw idee (6 dec, 07:40). (1) Onder √n kan geen rest herhalen en boven (n+9)/6 ook niet, want de kleinste factor is ≥ 3. (2) "De rest herhaalt" is hetzelfde als "k² − n is een kwadraat", dus geen geheugen nodig. (3) Stellingen C1–C5 veralgemeend: k² − n moet een kwadraat zijn modulo elk klein getal; dat laat 1–3% van de kandidaten over. Bij n = 3 000 009 daalt het aantal tests van 500 003 naar 11 648. Halveren ("helft van de helft") kan niet: de test is niet monotoon in k. Werkt tot n = 5·10⁸.',
  fn(n){ if(n>500000000) return TOO; const M=55440; const sq=new Uint8Array(M); for(let x=0;x<M;x++) sq[(x*x)%M]=1; const nm=n%M; const ok=[]; for(let k=0;k<M;k++){ if(sq[(((k*k-nm)%M)+M)%M]) ok.push(k); } let k0=H.isqrt(n); if(k0*k0<n) k0++; const kmax=Math.floor((n+9)/6); for(let base=Math.floor(k0/M)*M; base<=kmax; base+=M){ for(const r of ok){ const k=base+r; if(k<k0) continue; if(k>kmax) return NaN; const m2=k*k-n; const b=H.isqrt(m2); if(b*b===m2) return k; } } return NaN; }},
 {id:'grondtallen',cat:'nieuw',name:'Cijfersommen in alle grondtallen',
  text:'A(m) = Σ_{b=2}^{m} (cijfersom van m in grondtal b);   f(n) = ( n + 1 − (A(n) − A(n−1)) ) / 2',
  why:'Nieuwe identiteit (06:30). Cijfersom s_b(m) = m − (b−1)·Σ_j ⌊m/b^j⌋; in het verschil A(n) − A(n−1) overleven alleen de grondtallen b die n delen, en voor kwadraatvrije n komt er n + 1 − (p + q) uit. In de regel staat geen deler, ggd of wortel: alleen "schrijf n in elk grondtal op en tel de cijfers". 587/587 gecontroleerd.',
  fn(n){ if(n>1000000) return TOO; const A=m=>{ let s=0; for(let b=2;b<=m;b++){ let x=m; while(x>0){ s+=x%b; x=Math.floor(x/b); } } return s; }; return (n+1-(A(n)-A(n-1)))/2; }},
 {id:'cosinus',cat:'nieuw',name:'Dubbele cosinussom',
  text:'f(n) = ½ · Σ_{k=2}^{n−1} Σ_{j=0}^{k−1} cos( 2π · j · n / k )',
  why:'Zuiver analytisch: geen ⌊⌋, mod, ggd of "deelt". De binnensom is k als k | n en 0 anders (som van alle k-de eenheidswortels tot de macht n), dus de dubbelsom is σ(n) − 1 − n = p + q. O(n²) termen, daarom beperkt tot n ≤ 2500.',
  fn(n){ if(n>2500) return TOO; let s=0; for(let k=2;k<n;k++){ for(let j=0;j<k;j++) s+=Math.cos(2*Math.PI*j*n/k); } return Math.round(s)/2; }},
 {id:'veelhoeken',cat:'nieuw',name:'Regelmatige veelhoeken in de n-hoek',
  text:'tel de regelmatige veelhoeken (≥ 3 hoekpunten) waarvan alle hoekpunten hoekpunten van een regelmatige n-hoek zijn;   f(n) = (aantal − 1) / 2',
  why:'Meetkundige formulering (06:30). Zo\'n veelhoek is een baan van de rotatie "stap s"; voor elke deler k ≥ 3 van n zijn er n/k regelmatige k-hoeken, dus het aantal is q + p + 1 = 2f + 1. De pagina telt de banen letterlijk af (zonder delers), daarom beperkt tot n ≤ 1000.',
  fn(n){ if(n>1000) return TOO; const seen=new Set(); for(let s=1;s<n;s++){ const vis=new Uint8Array(n); for(let i=0;i<n;i++){ if(vis[i]) continue; const orb=[]; let x=i; do{ vis[x]=1; orb.push(x); x=(x+s)%n; }while(x!==i); if(orb.length>=3) seen.add(orb.sort((a,b)=>a-b).join(',')); } } return (seen.size-1)/2; }},
 {id:'bitrijtjes',cat:'nieuw',name:'Draaisymmetrische bitrijtjes',
  text:'N = aantal rijtjes van n bits dat gelijk is aan een echte rotatie van zichzelf;   N + 2 = 2^p + 2^q, dus p en q zijn de posities van de twee enen in N + 2;   f(n) = (p + q) / 2',
  why:'Combinatorische formulering (06:30). Er zijn n·L(n) aperiodieke rijtjes met L(n) = (1/n)·Σ_{d|n} μ(d)·2^{n/d} (Gauss), dus N = 2^n − n·L(n) = 2^p + 2^q − 2 voor n = pq. De twee priemgetallen staan letterlijk als bits in N + 2. Voor n ≤ 16 telt de pagina de rijtjes echt af; daarboven via de Möbius-formule.',
  fn(n){ if(n>4000) return TOO; let Nb; if(n<=16){ let N=0; const mask=(1<<n)-1; for(let s=0;s<=mask;s++){ for(let d=1;d<n;d++){ if((((s>>d)|(s<<(n-d)))&mask)===s){ N++; break; } } } Nb=BigInt(N); } else { const mu=d=>{ let r=1,x=d; for(let k=2;k*k<=x;k++){ if(x%k===0){ x/=k; if(x%k===0) return 0; r=-r; } } if(x>1) r=-r; return r; }; let L=0n; for(let d=1;d<=n;d++) if(n%d===0) L+=BigInt(mu(d))*(1n<<BigInt(n/d)); Nb=(1n<<BigInt(n))-L; } let r=Nb+2n; const bits=[]; for(let i=0;r>0n;i++){ if(r&1n) bits.push(i); r>>=1n; } return bits.length===2? (bits[0]+bits[1])/2 : NaN; }},
 {id:'periode2',cat:'nieuw',name:'Grondtal waarin 1/n periode 2 heeft',
  text:'b = kleinste grondtal ≥ 2 waarin 1/n een zuiver repeterende breuk met periode precies 2 is;   g = ggd(b − 1, n);   f(n) = (g + n/g) / 2',
  why:'Nieuwe formulering (06:40). De periode van 1/n in grondtal b is de orde van b mod n; periode 2 betekent b² ≡ 1 en b ≢ 1 (mod n). Het kleinste zo\'n b ligt onder n − 1 en is een niet-triviale wortel van 1, dus ggd(b − 1, n) is p of q. Je hoeft alleen breukontwikkelingen te bekijken. 587/587 gecontroleerd.',
  fn(n){ if(big(n)) return TOO; for(let b=2;b<n;b++){ if(gcd(b,n)!==1) continue; if(b%n!==1 && (b*b)%n===1){ const g=gcd(b-1,n); return (g>1&&g<n)? (g+n/g)/2 : NaN; } } return NaN; }},
 {id:'eenheidswortels',cat:'nieuw',name:'Afstand tot de primitieve eenheidswortels',
  text:'S = Σ over de primitieve n-de eenheidswortels ζ van 1 / |1 − ζ|²;   f(n) = ½ · √( (n+1)² − 12·S )',
  why:'Meetkundig/analytisch (06:30). |1 − ζ^k|² = 4·sin²(πk/n) en Σ_{ggd(k,n)=1} 1/sin²(πk/n) = J₂(n)/3 met Jordan-totiënt J₂(pq) = (p²−1)(q²−1) = (n+1)² − (p+q)². De som van de inverse kwadraatafstanden van het punt 1 tot de primitieve eenheidswortels legt dus p + q vast. 587/587 gecontroleerd.',
  fn(n){ if(n>300000) return TOO; let S=0; for(let k=1;k<n;k++) if(gcd(k,n)===1){ const d=2*Math.sin(Math.PI*k/n); S+=1/(d*d); } const v=(n+1)*(n+1)-12*S; if(v<0) return NaN; const r=Math.sqrt(v), ri=Math.round(r); return Math.abs(ri-r)<1e-6*Math.max(1,r)? ri/2 : NaN; }},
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
const F=id=>FORMULAS.find(f=>f.id===id);
const isP=n=>{ if(n<2) return false; for(let d=2;d*d<=n;d++) if(n%d===0) return false; return true; };
const semis=(lo,hi,pmin)=>{ const out=[]; for(let n=lo|1;n<=hi;n+=2){ for(let p=3;p*p<=n;p+=2){ if(n%p===0){ const q=n/p; if(p>=pmin&&isP(p)&&isP(q)&&p<q) out.push([n,p,q]); break; } } } return out; };
function run(id,n,exp){ const t=Date.now(); const v=F(id).fn(n); const dt=Date.now()-t; const ok=(exp===undefined)||(Number.isNaN(exp)&&Number.isNaN(v))||v===exp; console.log(`${id.padEnd(16)} n=${String(n).padStart(10)} -> ${String(v).padStart(8)} verwacht ${String(exp).padStart(8)} ${ok?'OK':'FOUT'} ${dt} ms`); return ok; }
console.log('--- herhaling (origineel) ---');
run('herhaling',2999949,499993); run('herhaling',2985959,1728); run('herhaling',9,NaN===NaN?5:5);
console.log('--- herhaling2 (versneld) ---');
let q=Math.floor(5e8/3); while(!isP(q)) q--; run('herhaling2',3*q,(3+q)/2);
q=Math.floor(5e8/5); while(!isP(q)) q--; run('herhaling2',5*q,(5+q)/2);
let a=22360; while(!isP(a)) a--; let b=22361; while(!isP(b)) b++; run('herhaling2',a*b,(a+b)/2);
a=1009; b=Math.floor(5e8/1009); while(!isP(b)) b--; run('herhaling2',a*b,(a+b)/2);
run('herhaling2',400000003,20218); run('herhaling2',499999993,undefined); run('herhaling2',15,4); run('herhaling2',9,3); run('herhaling2',97,NaN);
const kmax=Math.floor((5e8+9)/6); console.log('kmax voor n=5e8:',kmax,'kmax^2 =',kmax*kmax,'safe integer:',Number.isSafeInteger(kmax*kmax),'(2^53 =',2**53,')');
console.log('--- grondtallen ---');
run('grondtallen',999993,166667); run('grondtallen',999919,1000); run('grondtallen',997393,1033); run('grondtallen',15,4);
console.log('--- cosinus (n<=2500) ---');
let badC=0; for(const [n,p,q] of semis(2300,2500,3)){ if(!run('cosinus',n,(p+q)/2)) badC++; } console.log('cosinus fouten:',badC);
console.log('--- veelhoeken (n<=1000) ---');
for(const [n,p,q] of semis(960,1000,3)) run('veelhoeken',n,(p+q)/2);
console.log('--- bitrijtjes (n<=4000) ---');
run('bitrijtjes',15,4); run('bitrijtjes',3997,289); run('bitrijtjes',3991,160); run('bitrijtjes',3999,NaN); run('bitrijtjes',9,NaN);
let badX=0; for(const [n,p,q] of semis(3900,4000,3)){ if(F('bitrijtjes').fn(n)!==(p+q)/2) badX++; } console.log('bitrijtjes fouten 3900..4000:',badX);
console.log('--- periode2 (n<=3e6) ---');
run('periode2',2999949,499993); run('periode2',2985959,1728); run('periode2',15,4);
console.log('--- eenheidswortels (n<=3e5): alle semipriemen 280000..300000 met p>=300 ---');
let badI=[], cnt=0, t0=Date.now();
for(const [n,p,q] of semis(280000,300000,300)){ cnt++; const v=F('eenheidswortels').fn(n); if(v!==(p+q)/2) badI.push([n,p,q,(p+q)/2,v]); }
console.log('getest:',cnt,'fouten/NaN:',badI.length,JSON.stringify(badI.slice(0,20)),(Date.now()-t0)+' ms');
run('eenheidswortels',297943,572); run('eenheidswortels',299973,49997); run('eenheidswortels',15,4);
// hoe groot is de fout precies bij 297943?
{ const n=297943; let S=0; for(let k=1;k<n;k++) if(gcd(k,n)===1){ const d=2*Math.sin(Math.PI*k/n); S+=1/(d*d); } const J2=(401*401-1)*(743*743-1); console.log('n=297943: 12S-J2 =',12*S-J2,' sqrt(v)-(p+q) =',Math.sqrt((n+1)*(n+1)-12*S)-1144,' tolerantie',1e-6*1144); }
console.log('--- eenheidswortels: alle semipriemen 150001..300000 met p>=200 ---');
{ let bad=[], cnt=0, t0=Date.now(), worst=0;
  for(const [n,p,q] of semis(150001,300000,200)){ cnt++; const v=F('eenheidswortels').fn(n); if(v!==(p+q)/2) bad.push([n,p,q,(p+q)/2,v]); }
  console.log('getest:',cnt,'fouten/NaN:',bad.length,JSON.stringify(bad),(Date.now()-t0)+' ms'); }
console.log('--- eenheidswortels: alle semipriemen 299001..300000 (elke p) ---');
{ let bad=[], cnt=0; for(const [n,p,q] of semis(299001,300000,3)){ cnt++; const v=F('eenheidswortels').fn(n); if(v!==(p+q)/2) bad.push([n,p,q,(p+q)/2,v]); } console.log('getest:',cnt,'fouten/NaN:',bad.length,JSON.stringify(bad)); }
