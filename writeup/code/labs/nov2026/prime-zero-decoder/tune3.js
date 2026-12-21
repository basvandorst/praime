const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
const src0=js.slice(a,b);
const G=new Function('$',src0+';return zetaZeros(5000);')($).slice();
const i0=src0.indexOf(' const res=Float64Array.from(base,v=>-v);'),i1=src0.indexOf(' decCommit(st,c,bestBit?Math.log(c):0);');
if(i0<0||i1<0)throw new Error('markers');
const BLS=(sweeps)=>` const gm=[],h=new Float64Array(J),u=new Float64Array(J).fill(0.3);
 for(let j=0;j<J;j++){const row=new Float64Array(J);for(let k2=0;k2<J;k2++){let sacc=0;for(let i=0;i<n;i++)sacc+=w[i]*A[j][i]*A[k2][i];row[k2]=sacc;}gm.push(row);let hh=0;for(let i=0;i<n;i++)hh+=w[i]*A[j][i]*base[i];h[j]=hh;}
 for(let it=0;it<${sweeps};it++){let ch=0;for(let j=0;j<J;j++){let v=h[j];const row=gm[j];for(let k2=0;k2<J;k2++)if(k2!==j)v-=row[k2]*u[k2];v=row[j]>1e-12?v/row[j]:0;v=v<0?0:v>1?1:v;ch+=Math.abs(v-u[j]);u[j]=v;}if(ch<1e-9)break;}
 const bestBit=u[0]>0.5?1:0;
`;
function build(J,sweeps){let src=src0.replace(/function zetaZeros\(K\)\{[\s\S]*?\n\}\n/,'function zetaZeros(K){return ZZ;}\n').replace('const Z30=','const ZZ='+JSON.stringify(G)+';const Z30=').replace('DEC_J=12','DEC_J='+J);
 if(sweeps)src=src.slice(0,src.indexOf(' const res=Float64Array.from(base,v=>-v);'))+BLS(sweeps)+src.slice(src.indexOf(' decCommit(st,c,bestBit?Math.log(c):0);'));
 return new Function('$',src+';return {riemannDecode};')($);}
function reach(m,K,lim=14000){let p=1;while(p<lim){let q=p+1;while(!isP(q))q++;if(m.riemannDecode(p,1,K)!==q)return q;p=q;}return lim;}
const Ks=[100,200,300,500,700,1000,1500,2500,4000];
for(const cfg of process.argv.slice(3)){const [J,sw]=cfg.split(',').map(Number);const t=Date.now();const m=build(J,sw);const r=Ks.map(K=>reach(m,K));
 console.log(`${sw?'least squares, '+sw+' sweeps':'pattern search'}, window ${J}: mean n/γ ${(r.reduce((s,v,i)=>s+v/G[Ks[i]-1],0)/Ks.length).toFixed(2)}   ${r.join(' ')}  [${Date.now()-t} ms]`);}
