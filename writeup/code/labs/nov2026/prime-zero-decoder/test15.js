const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const src0=js.slice(a,b);
const base=new Function('$',src0+';return {zetaZeros,thetaRS};')($);const G=base.zetaZeros(4000).slice();
const gram=n=>{let t=Math.max(10,G[Math.max(0,Math.min(G.length-1,n+1))]);for(let i=0;i<60;i++){const f=base.thetaRS(t)-n*Math.PI,d=0.5*Math.log(t/(2*Math.PI));t-=f/d;}return t;};
const GR=G.map((g,i)=>(gram(i-1)+gram(i))/2);
let dev=0;for(let i=0;i<G.length;i++)dev+=Math.abs(G[i]-GR[i]);
console.log('mean |true zero - smooth position| =',(dev/G.length).toFixed(3),' (mean spacing near the top:',((G[3999]-G[3899])/100).toFixed(3)+')','first five smooth positions:',GR.slice(0,5).map(x=>x.toFixed(2)).join(' '),'true:',G.slice(0,5).map(x=>x.toFixed(2)).join(' '));
function mk(Z){return new Function('$',src0.replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(Z)+';const Z30=')+';return {riemannDecode,riemannRecursion};')($);}
function test(label,Z){const m=mk(Z);let ok=0,ok2=0,tot=0;for(let p=5000;p<=5400;p++)if(isP(p)){tot++;let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,5000,3400)===q)ok++;if(m.riemannRecursion(p,5000,3400)===q)ok2++;}
 let p=1,n=0;const m2=mk(Z);while(p<3000){let q=p+1;while(!isP(q))q++;if(m2.riemannDecode(p,1,200)!==q)break;p=q;n++;}
 console.log(label.padEnd(40),'decoder at 5000-5400:',ok+'/'+tot,' recursion:',ok2+'/'+tot,' chain from 1 with 200 zeros right up to',p);}
test('true zeros',G);test('smooth positions (Gram midpoints)',GR);
test('true zeros rounded to 2 decimals',G.map(g=>Math.round(g*100)/100));test('true zeros rounded to 1 decimal',G.map(g=>Math.round(g*10)/10));
test('halfway between true and smooth',G.map((g,i)=>(g+GR[i])/2));
