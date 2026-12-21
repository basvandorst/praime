const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,zeroCount,riemannDecode,riemannAuto};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const N=T=>T/(2*Math.PI)*Math.log(T/(2*Math.PI*Math.E))+7/8;
let t=Date.now();const K=m.zeroCount(),G=m.zetaZeros(K);console.log(`slider at the top: ${K} zeros in ${Date.now()-t} ms, last ${G[K-1].toFixed(3)}, counting formula ${N(G[K-1]).toFixed(1)}`);
let ord=0;for(let k=1;k<K;k++)if(G[k]<=G[k-1])ord++;console.log('out of order',ord);
let seed=808;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const top=Math.floor(G[K-1]/(0.13*Math.PI))-500;let B=0,T=0,BA=0;t=Date.now();
for(let i=0;i<40;i++){const S=Math.floor(1000000+rnd()*(top-1000000));for(let p=S;p<=S+400;p++)if(isP(p)){T++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,S,K,4,true)!==q)B++;if(m.riemannAuto(p,S,K)!==q)BA++;}}
console.log(`40 random circles 1,000,000-${top}: 139 ${B} wrong of ${T}, automatic ${BA} wrong [${Date.now()-t} ms]`);
B=0;T=0;for(let p=top;p<=top+400;p++)if(isP(p)){T++;let q=p+1;while(!isP(q))q++;if(m.riemannAuto(p,top,K)!==q)B++;}console.log(`top circle ${top}: ${B} wrong of ${T}`);
