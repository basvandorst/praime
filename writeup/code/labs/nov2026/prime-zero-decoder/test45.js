const fs=require('fs');
const load=f=>{const html=fs.readFileSync(f,'utf8');const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:1500});return new Function('$',js.slice(a,b)+';return {zetaZeros};')($)};
const o=load(process.argv[2]),n=load(process.argv[3]);let t=Date.now();const A=o.zetaZeros(1000000);const ta=Date.now()-t;t=Date.now();const B=n.zetaZeros(1000000);const tb=Date.now()-t;
console.log(`before ${A.length} zeros in ${ta} ms; now ${B.length} zeros in ${tb} ms`);
const bins=[1e-9,1e-8,1e-7,1e-6,1e-5,1e-4,1e-3,1],cnt=bins.map(()=>0);let md=0,at=0;for(let i=0;i<Math.min(A.length,B.length);i++){const d=Math.abs(A[i]-B[i]);if(d>md){md=d;at=i;}for(let k=0;k<bins.length;k++)if(d<=bins[k]){cnt[k]++;break;}}
console.log('differences by size (≤):',bins.map((b,k)=>`${b}: ${cnt[k]}`).join('  '));console.log('largest',md,'at index',at,'height',A[at]);
