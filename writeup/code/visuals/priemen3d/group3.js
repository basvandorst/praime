function Omega(n){var c=0;for(var i=0;i<PR.length&&PR[i]*PR[i]<=n;i++){var q=PR[i];while(n%q===0){n/=q;c++;}}if(n>1)c++;return c;}
function factor(n){var f=[];for(var i=0;i<PR.length&&PR[i]*PR[i]<=n;i++){var q=PR[i];while(n%q===0){f.push(q);n/=q;}}if(n>1)f.push(n);return f.join(' · ');}
function rsTheta(t){return t/2*Math.log(t/(2*Math.PI))-t/2-Math.PI/8+1/(48*t)+7/(5760*t*t*t);}
function rsZ(t){var th=rsTheta(t),a=Math.sqrt(t/(2*Math.PI)),N=Math.floor(a),s=0;for(var n=1;n<=N;n++)s+=Math.cos(th-t*Math.log(n))/Math.sqrt(n);var p=a-N,cp=Math.cos(2*Math.PI*p);if(Math.abs(cp)<1e-7)cp=1e-7;
  var C0=Math.cos(2*Math.PI*(p*p-p-1/16))/cp;return 2*s+((N-1)%2===0?1:-1)*Math.pow(t/(2*Math.PI),-0.25)*C0;}
var H3=[
{id:'vier',name:'Viervoudige helix',sub:'eindcijfers 1, 3, 7, 9',
 params:[{id:'x',label:'priemen tot',min:500,max:8000,step:100,value:2500},{id:'twist',label:'draaiing per tiental (graden)',min:0,max:12,step:0.5,value:3},{id:'chords',label:'sprongen naar de volgende priem tonen',type:'check',value:true}],
 text:'<p>Elke priem boven 5 eindigt op 1, 3, 7 of 9: <b>vier strengen</b>. Het tiental bepaalt de hoogte. Dunne lijnen lopen door de helix van elke priem naar de volgende.</p><p>Gouden lijnen blijven op dezelfde streng: de volgende priem heeft hetzelfde eindcijfer. Dat gebeurt opvallend weinig, maar 16 tot 17 procent van de sprongen in plaats van 25: de voorkeur die Lemke Oliver en Soundararajan in 2016 vonden.</p>',
 cam:[90,30,110],build:function(p){var D={1:0,3:1,7:2,9:3},R=30,tw=p.twist*Math.PI/180,N=Math.floor(p.x/10),dz=110/N,pos=[],col=[],lab=[],same=[],other=[],guide=[];
  function P3(n){var k=Math.floor(n/10),a=D[n%10]*Math.PI/2+k*tw;return [R*Math.cos(a),-55+k*dz,R*Math.sin(a)];}
  var prev=null;for(var i=0;i<PR.length&&PR[i]<=p.x;i++){var q=PR[i];if(q<7)continue;var v=P3(q);pos.push(v[0],v[1],v[2]);pushC(col,C['--s1']);lab.push(q);
    if(prev&&p.chords){(prev[1]%10===q%10?same:other).push(prev[0][0],prev[0][1],prev[0][2],v[0],v[1],v[2]);}prev=[v,q];}
  for(var d in D){var pts=[];for(var k=0;k<=N;k+=1){var a=D[d]*Math.PI/2+k*tw;pts.push(R*Math.cos(a),-55+k*dz,R*Math.sin(a));}guide.push(pts);}
  var g=new THREE.Group();guide.forEach(function(pp){g.add(polyline(pp,C['--ink3'],0.35));});g.add(lines(other,C['--ink3'],0.35));g.add(lines(same,C['--s2'],1));g.add(points(pos,col,1.8,{labels:lab}));return g;},
 info:function(n){var i=PR.indexOf(n),nx=PR[i+1];return n+' → '+nx+(nx%10===n%10?' · zelfde eindcijfer':'');}},
{id:'race4',name:'Race van vier',sub:'wie leidt: 1, 3, 7 of 9?',
 params:[{id:'x',label:'getallen tot',min:5000,max:300000,step:5000,value:100000},{id:'per',label:'getallen per ronde',min:500,max:20000,step:500,value:5000}],
 text:'<p>Vier strengen naast elkaar, één per eindcijfer. Een priem staat op de hoek van zijn waarde en op een hoogte die telt <b>hoeveel priemen met hetzelfde eindcijfer</b> er al waren. De streng die voorligt, staat het hoogst.</p><p>Strengen 3 en 7 liggen bijna altijd voor op 1 en 9. Dat is de Chebyshev-voorkeur modulo 10: 3 en 7 zijn geen kwadraten modulo 10, en zulke klassen krijgen een kleine voorsprong. Zoom in op de top om het verschil te zien.</p>',
 cam:[80,40,110],build:function(p){var X=p.x|0,per=p.per,cnt={1:0,3:0,7:0,9:0},ri={1:30,3:33.5,7:37,9:40.5},cl={1:'--c1',3:'--c2',7:'--c3',9:'--c4'},tot=0,i;for(i=0;i<PR.length&&PR[i]<=X;i++)tot++;
  var dz=110/(tot/4),pos=[],col=[],lab=[];
  for(i=3;i<PR.length&&PR[i]<=X;i++){var q=PR[i],d=q%10;cnt[d]++;var t=2*Math.PI*q/per;pos.push(ri[d]*Math.cos(t),-55+cnt[d]*dz,ri[d]*Math.sin(t));pushC(col,C[cl[d]]);lab.push([q,cnt[1],cnt[3],cnt[7],cnt[9]]);}
  return points(pos,col,1.0,{labels:lab});},
 info:function(l){return nl(l[0])+' · …1: '+nl(l[1])+' · …3: '+nl(l[2])+' · …7: '+nl(l[3])+' · …9: '+nl(l[4]);},legend:[['…1','--c1'],['…3','--c2'],['…7','--c3'],['…9','--c4']]},
{id:'zeta',name:'Kritieke-lijnhelix',sub:'ζ(½ + it) rond een as',
 params:[{id:'T',label:'hoogte t tot',min:30,max:120,step:1,value:60},{id:'sc',label:'vergroting',min:4,max:20,step:1,value:10}],
 text:'<p>Langs de verticale as loopt t. Op elke hoogte staat de complexe waarde <b>ζ(½ + it)</b> als punt in het horizontale vlak. De kromme draait om de as en raakt hem precies bij de nulpunten van ζ.</p><p>De gouden punten zijn die nulpunten: 14,13, 21,02, 25,01, 30,42, 32,94, …. Ze bepalen via de expliciete formule de golving in de priemtelling. De Riemann-hypothese zegt dat alle niet-triviale nulpunten op deze ene lijn liggen. Berekend met de formule van Riemann en Siegel, vanaf t = 10.</p>',
 cam:[70,10,90],build:function(p){var T=p.T,sc=p.sc,pts=[],zeros=[],zl=[],lab=[],pp=[],pc=[],prevZ=null,prevT=0,y0=-55,ys=110/(T-10);
  for(var t=10;t<=T;t+=0.01){var Z=rsZ(t),th=rsTheta(t),re=Z*Math.cos(th),im=-Z*Math.sin(th),y=y0+(t-10)*ys;pts.push(re*sc,y,im*sc);
    if(Math.round(t*100)%25===0){pp.push(re*sc,y,im*sc);pushC(pc,C['--s1']);lab.push([t,Math.abs(Z)]);}
    if(prevZ!==null&&(prevZ<0)!==(Z<0)){var tz=prevT+(t-prevT)*prevZ/(prevZ-Z);zeros.push(0,y0+(tz-10)*ys,0);pushC(zl,C['--s2']);lab.push([tz,0]);}prevZ=Z;prevT=t;}
  var g=new THREE.Group();g.add(polyline(pts,C['--s1'],0.95));g.add(lines([0,-58,0,0,58,0],C['--ink2'],0.8));g.add(points(pp,pc,0.01,{labels:lab.filter(function(l){return l[1]>0;})}));
  var zp=points(zeros,zl,2.6,{labels:lab.filter(function(l){return l[1]===0;})});g.add(zp);return g;},
 info:function(l){return l[1]===0?'nulpunt bij t ≈ '+nl(l[0],2):'t = '+nl(l[0],2)+' · |ζ| = '+nl(l[1],3);}},
{id:'crt',name:'CRT-kubus',sub:'modulo 5, 6 en 7 tegelijk',
 params:[{id:'k',label:'aantal keer 210',min:2,max:60,step:1,value:24},{id:'comp',label:'samengestelde getallen tonen',type:'check',value:false}],
 text:'<p>Volgens de Chinese reststelling hoort bij elk getal onder 210 precies één combinatie <b>(n mod 5, n mod 6, n mod 7)</b>: een hokje in een kubus van 5 × 6 × 7. Elk volgend blok van 210 komt in dezelfde hokjes terecht, als een klein torentje.</p><p>Priemen boven 7 kunnen alleen in de hokjes waar n mod 5 ≠ 0, n mod 6 = 1 of 5 en n mod 7 ≠ 0. Dat zijn 4 · 2 · 6 = 48 van de 210 torens, precies φ(210).</p>',
 cam:[90,70,110],build:function(p){var K=p.k|0,s=14,pos=[],col=[],lab=[],cp=[],cc=[];
  for(var n=1;n<210*K;n++){var a=n%5,b=n%6,c=n%7,j=Math.floor(n/210),x=(a-2)*s+((j%4)-1.5)*1.4,z=(c-3)*s+((Math.floor(j/4)%4)-1.5)*1.4,y=(b-2.5)*s*1.2+(Math.floor(j/16))*1.4;
    if(isP[n]){pos.push(x,y,z);pushC(col,n<=7?C['--s2']:C['--s1']);lab.push(n);}else if(p.comp){cp.push(x,y,z);pushC(cc,C['--faint']);}}
  var g=new THREE.Group();if(p.comp)g.add(points(cp,cc,0.6,{opacity:0.35}));g.add(points(pos,col,1.1,{labels:lab}));return g;},
 info:function(n){return n+' → ('+n%5+', '+n%6+', '+n%7+')';}},
{id:'torus',name:'Priemtorus',sub:'twee modulussen om een donut',
 params:[{id:'a',label:'rond de ring (a)',min:4,max:60,step:1,value:30,presets:[[6,'6'],[30,'30'],[42,'42']]},{id:'b',label:'rond de buis (b)',min:3,max:31,step:1,value:7,presets:[[5,'5'],[7,'7'],[11,'11']]},{id:'laps',label:'rondes',min:1,max:30,step:1,value:12}],
 text:'<p>Getal n gaat <b>a stappen rond de ring</b> en <b>b stappen rond de buis</b> van een donut. Na a · b getallen is elk punt van het rooster één keer bezocht; elke volgende ronde ligt iets verder naar buiten.</p><p>Priemen laten lege banen achter: ringposities die een deler met a delen, en de buispositie 0 modulo b. Met a = 30 en b = 7 blijven 8 van de 30 ringbanen en 6 van de 7 buisbanen over.</p>',
 cam:[0,90,110],build:function(p){var a=p.a|0,b=p.b|0,L=p.laps|0,R=40,pos=[],col=[],lab=[],knot=[];
  for(var n=1;n<=a*b*L;n++){var u=2*Math.PI*(n%a)/a,v=2*Math.PI*(n%b)/b,r=6+Math.floor((n-1)/(a*b))*0.5;var x=(R+r*Math.cos(v))*Math.cos(u),z=(R+r*Math.cos(v))*Math.sin(u),y=r*Math.sin(v);
    if(isP[n]){pos.push(x,y,z);pushC(col,C['--s1']);lab.push(n);}}
  for(var m=0;m<=a*b;m++){var u2=2*Math.PI*m/a,v2=2*Math.PI*m/b;knot.push((R+6*Math.cos(v2))*Math.cos(u2),6*Math.sin(v2),(R+6*Math.cos(v2))*Math.sin(u2));}
  var g=new THREE.Group();g.add(polyline(knot,C['--ink3'],0.35));g.add(points(pos,col,1.3,{labels:lab}));return g;},
 info:function(n,p){return n+' · ring '+(n%p.a)+' mod '+p.a+' · buis '+(n%p.b)+' mod '+p.b;}},
{id:'kristal',name:'Priemkristal',sub:'n = x + Ly + L²z',
 params:[{id:'L',label:'ribbe L',min:6,max:40,step:1,value:30,presets:[[6,'6'],[10,'10'],[30,'30'],[31,'31']]}],
 text:'<p>Schrijf n in grondtal L met drie cijfers en gebruik die als coördinaten: <b>n = x + L·y + L²·z</b>. Elk getal onder L³ krijgt een eigen roosterpunt.</p><p>De x-coördinaat is n mod L, dus priemen liggen alleen in φ(L) evenwijdige platen: 8 bij L = 30, 2 bij L = 6. Kies een priem L zoals 31 en het kristal wordt overal gelijk gevuld, op één lege plaat na.</p>',
 cam:[100,60,100],build:function(p){var L=p.L|0,s=90/L,pos=[],col=[],lab=[];for(var n=2;n<L*L*L&&n<=NMAX;n++){if(!isP[n])continue;var x=n%L,y=Math.floor(n/L)%L,z=Math.floor(n/(L*L));pos.push((x-L/2)*s,(z-L/2)*s,(y-L/2)*s);pushC(col,seqC(z/L));lab.push(n);}
  return points(pos,col,Math.max(0.7,s*0.45),{labels:lab});},info:function(n,p){var L=p.L;return n+' = '+(n%L)+' + '+L+'·'+(Math.floor(n/L)%L)+' + '+L+'²·'+Math.floor(n/(L*L));}},
{id:'hecke',name:'Hecke-cilinder',sub:'de hoeken van Gaussische priemen',
 params:[{id:'R',label:'grootste |a + bi|',min:20,max:300,step:5,value:150}],
 text:'<p>Neem van elke Gaussische priem a + bi de versie in het eerste kwadrant. Zet hem op een cilinder: <b>de hoek is vier keer zijn argument</b>, de hoogte zijn norm a² + b².</p><p>Hecke bewees in 1918 dat deze hoeken gelijk verdeeld zijn, net zoals priemen gelijk over restklassen verdeeld zijn. De cilinder vult zich dus overal even dicht, zonder voorkeursrichting.</p>',
 cam:[90,20,110],build:function(p){var R=p.R|0,pos=[],col=[],lab=[],H=R*R;for(var a=1;a<=R;a++)for(var b=0;b<=R;b++){var nn=a*a+b*b;if(nn>H)continue;var gp=b===0?(isP[a]&&a%4===3):(nn<=NMAX&&isP[nn]===1);if(!gp)continue;
    var t=4*Math.atan2(b,a);pos.push(40*Math.cos(t),-55+110*nn/H,40*Math.sin(t));pushC(col,b===0?C['--s2']:seqC(t/(2*Math.PI)));lab.push([a,b]);}
  return points(pos,col,1.1,{labels:lab});},info:function(l){return l[0]+' + '+l[1]+'i · norm '+(l[0]*l[0]+l[1]*l[1])+' · hoek '+nl(Math.atan2(l[1],l[0])*180/Math.PI,1)+'°';}},
{id:'eisen',name:'Eisenstein-kom',sub:'priemen in het zeshoekige rooster',
 params:[{id:'R',label:'straal',min:10,max:80,step:1,value:45},{id:'lift',label:'kromming',min:0,max:1.5,step:0.05,value:0.7}],
 text:'<p>Eisenstein-getallen a + bω, met ω een derdemachtswortel van 1, liggen in een <b>zeshoekig rooster</b>. Hun priemen hebben zesvoudige symmetrie. Elk punt staat op hoogte gelijk aan zijn norm a² − ab + b².</p><p>Gewone priemen ≡ 2 (mod 3) blijven priem en liggen op de zes stralen (goud). Priemen ≡ 1 (mod 3) splitsen en verschijnen als twaalf spiegelbeelden; 3 = −ω²(1 − ω)² is de enige vertakte priem.</p>',
 cam:[0,80,105],build:function(p){var R=p.R|0,s=55/R,pos=[],col=[],lab=[];for(var a=-R;a<=R;a++)for(var b=-R;b<=R;b++){var nn=a*a-a*b+b*b;if(nn<2||nn>R*R)continue;var gp=false,ax=false;
    if(b===0||a===0||a===b){var v=Math.abs(b===0?a:a===0?b:a);gp=isP[v]===1&&v%3===2;ax=true;}if(!gp)gp=nn<=NMAX&&isP[nn]===1;if(!gp)continue;
    var x=a-b/2,y=b*Math.sqrt(3)/2;pos.push(x*s,-30+p.lift*70*nn/(R*R),y*s);pushC(col,ax&&nn%3!==0&&!isP[nn]?C['--s2']:C['--s1']);lab.push([a,b]);}
  return points(pos,col,1.5,{labels:lab});},info:function(l){var a=l[0],b=l[1];return a+(b<0?' − ':' + ')+Math.abs(b)+'ω · norm '+(a*a-a*b+b*b);}},
{id:'keten',name:'Kettingtoren',sub:'p → 2p + 1 recht omhoog',
 params:[{id:'x',label:'priemen tot',min:10000,max:2000000,step:10000,value:500000},{id:'all',label:'alle priemen tonen',type:'check',value:true}],
 text:'<p>Alle getallen liggen op één helix: <b>één ronde per verdubbeling</b>. Getal n staat op hoogte log₂(n + 1) en op de hoek die bij het deel achter de komma hoort.</p><p>Omdat (2p + 1) + 1 = 2(p + 1), staat 2p + 1 precies één ronde recht boven p. Een Cunningham-keten p → 2p + 1 → 4p + 3 → … wordt daardoor een verticale lijn (goud). De langste hier begint bij 89: 89, 179, 359, 719, 1439, 2879.</p>',
 cam:[90,30,110],build:function(p){var X=p.x|0,top=Math.log2(X+1),bot=2,ys=110/(top-bot),R=38,pos=[],col=[],lab=[],ch=[],cp=[],ccol=[],chl=[];
  function P3(n){var h=Math.log2(n+1),t=2*Math.PI*(h-Math.floor(h));return [R*Math.cos(t),-55+(h-bot)*ys,R*Math.sin(t)];}
  for(var i=1;i<PR.length&&PR[i]<=X;i++){var q=PR[i],v=P3(q),inC=(2*q+1<=NMAX&&isP[2*q+1]&&2*q+1<=X)||(q%2===1&&isP[(q-1)/2]&&q>5);
    if(2*q+1<=X&&isP[2*q+1]){var w=P3(2*q+1);ch.push(v[0],v[1],v[2],w[0],w[1],w[2]);}
    var len=1,r=q;while(2*r+1<=NMAX&&isP[2*r+1]){r=2*r+1;len++;}
    if(inC){cp.push(v[0],v[1],v[2]);pushC(ccol,len>=4||((q-1)/2>1&&isP[(q-1)/2]&&len>=1&&chainStart(q)>=4)?C['--s2']:C['--s1']);chl.push([q,len]);}else if(p.all){pos.push(v[0],v[1],v[2]);pushC(col,C['--faint']);lab.push([q,1]);}}
  var g=new THREE.Group();if(p.all)g.add(points(pos,col,0.5,{labels:lab,opacity:0.5}));g.add(lines(ch,C['--s2'],0.9));g.add(points(cp,ccol,1.2,{labels:chl}));return g;},
 info:function(l){var q=l[0],c=[q],r=q;while(2*r+1<=NMAX&&isP[2*r+1]){r=2*r+1;c.push(r);}return c.length>1?'keten vanaf '+q+': '+c.join(' → '):q+' (geen 2p + 1)';}},
{id:'etage',name:'Etagespiraal',sub:'priemen, semipriemen en hoger',
 params:[{id:'n',label:'getallen',min:2000,max:40000,step:1000,value:12000},{id:'gap',label:'afstand tussen etages',min:4,max:30,step:1,value:16}],
 text:'<p>De Sacks-spiraal, maar elk getal staat op de <b>etage van zijn aantal priemfactoren</b> Ω(n), met herhaling. Etage 1 zijn de priemen, etage 2 de semipriemen uit de kwadraatregel, etage 3 de producten van drie priemen, enzovoort.</p><p>De krommen van de priemen op etage 1 keren op de etages erboven terug als hun veelvouden. Volgens Erdős en Kac is Ω(n) ongeveer normaal verdeeld rond ln ln n; hier, tot 12.000, is etage 2 de drukste.</p>',
 cam:[90,70,100],build:function(p){var N=p.n|0,s=50/Math.sqrt(N),pos=[],col=[],lab=[],cl=[C['--s1'],C['--s2'],C['--s3']];
  for(var n=2;n<=N;n++){var o=Omega(n),r=Math.sqrt(n),t=2*Math.PI*r;pos.push(s*r*Math.cos(t),-50+(o-1)*p.gap,s*r*Math.sin(t));pushC(col,o<=3?cl[o-1]:seqC(0.3+0.12*o));lab.push(n);}
  return points(pos,col,0.85,{labels:lab});},info:function(n){return n+' = '+factor(n)+' · Ω = '+Omega(n);},legend:[['Ω = 1, priem','--s1'],['Ω = 2','--s2'],['Ω = 3','--s3']]}
];
function chainStart(q){var len=1,r=q;while(2*r+1<=NMAX&&isP[2*r+1]){r=2*r+1;len++;}var s=q;while(s>2&&s%2===1&&isP[(s-1)/2]){s=(s-1)/2;len++;}return len;}
H3.forEach(function(h){h.group=3;});V=V.concat(H3);
