const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1425});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,zeroSum,ZS};')($);
const G=m.zetaZeros(500000);let worst=0,seed=7;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
for(const K of [3000,20000,100000,500000]){let w=0;for(let it=0;it<300;it++){const x=Math.floor(50+rnd()*G[K-1]*2.2),L=Math.log(x+(it%7?0:0.5)),T=G[K-1]*rnd()*1.1;let sr=0,si=0,i=0;for(;i<K&&G[i]<=T;i++){sr+=Math.cos(G[i]*L);si+=Math.sin(G[i]*L);}
 m.zeroSum(G,K,T,L);w=Math.max(w,Math.abs(sr-m.ZS.sr),Math.abs(si-m.ZS.si));if(i!==m.ZS.i)console.log('index mismatch',K,x,T,i,m.ZS.i);}
 let w2=0;const x0=Math.floor(G[K-1]*1.5);for(let x=x0;x<x0+3000;x+=3){const L=Math.log(x),T=0.52*x;let sr=0;for(let i=0;i<K&&G[i]<=T;i++)sr+=Math.cos(G[i]*L);w2=Math.max(w2,Math.abs(sr-m.zeroSum(G,K,T,L)));}
 console.log(`K=${K}: largest error, random jumps ${w.toExponential(2)}, sequential ${w2.toExponential(2)}, blocks ${m.ZS.nb}, width ${m.ZS.W.toFixed(0)}`);}
