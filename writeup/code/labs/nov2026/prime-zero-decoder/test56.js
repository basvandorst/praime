const fs=require('fs');
const html=fs.readFileSync(process.argv[2],'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1576});const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannAuto};')($);
const isP=n=>{if(n<2)return false;if(n%2===0)return n===2;for(let q=3;q*q<=n;q+=2)if(n%q===0)return false;return true};
const G=m.zetaZeros(2000000),K=G.length;let seed=8088;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
for(const [lo,hi,n,Kc] of [[1,4200,12,K],[3500,82000,40,K],[3500,80000,25,22],[78000,84000,10,K],[80000,6500000,25,K]]){let B=0,T=0,w=[];const t=Date.now();
 for(let i=0;i<n;i++){const S=Math.floor(lo+rnd()*(hi-lo));let b0=B;for(let p=S;p<=S+350;p++)if(isP(p)){T++;let q=p+1;while(!isP(q))q++;if(m.riemannAuto(p,S,Kc)!==q)B++;}if(B>b0)w.push(S);}
 console.log(`automatic, ${n} circles ${lo}-${hi}, ${Kc} zeta zeros: ${B} wrong of ${T} ${w.slice(0,6)} [${Date.now()-t} ms]`);}
