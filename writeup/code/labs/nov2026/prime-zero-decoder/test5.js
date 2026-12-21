const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];new Function(js.replace(/^"use strict";/,''));
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');let zval=1000;const $=id=>({value:zval});
const m=new Function('$',js.slice(a,b)+';return {zetaZeros,riemannNext,riemannPoint,riemannWheel6,riemannDecode,zeroCount};')($);
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const G=m.zetaZeros(10000);const cnt=T=>{let k=0;while(k<G.length&&G[k]<=T)k++;return k;};
for(const [S,N,frac] of [[1,1000,0.2],[1,3000,0.2],[5000,6000,0.2],[9000,10000,0.2],[12000,13000,0.2],[14500,15500,0.2],[5000,6000,0.5],[5000,6000,0.15],[5000,6000,0.1]]){
 const K=Math.min(10000,cnt(frac*Math.PI*(N+60))+1);let t=Date.now(),s=[0,0,0],tot=0,bad=[];
 for(let p=Math.max(2,S);p<=N;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannPoint(p,K)===q)s[0]++;if(m.riemannWheel6(p,K)===q)s[1]++;const y=m.riemannDecode(p,S,K);if(y===q)s[2]++;else if(bad.length<4)bad.push(p+'->'+y);}
 console.log(`circle ${S}-${N}, ${String(K).padStart(5)} zeros (gamma <= ${frac} pi n): odd ${s[0]}/${tot}  6k±1 ${s[1]}/${tot}  decoder ${s[2]}/${tot} ${bad.join(' ')} [${Date.now()-t} ms incl. all three]`);}
