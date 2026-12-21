const fs=require('fs');const html=fs.readFileSync(process.argv[2],'utf8');
const js=html.match(/<script>\n([\s\S]*)<\/script>/)[1];
const a=js.indexOf('const Z30='),b=js.indexOf('let sieveCache');const $=id=>({value:575});
const isP=n=>{if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true};
function run(z30,K,steps=40){const src=js.slice(a,b).replace(/const Z30=\[[^\]]*\];/,'const Z30='+JSON.stringify(z30)+';');
 const m=new Function('$',src+';return {riemannDecode};')($);let x=1,seq=[],ok=0;for(let i=0;i<steps;i++){x=m.riemannDecode(x,1,K);if(x===null)break;seq.push(x);}
 let first=null,p=1;for(const y of seq){let q=p+1;while(!isP(q))q++;if(y!==q){first=q;break;}p=y;}return {seq,first};}
const real=JSON.parse(js.slice(a,b).match(/const Z30=(\[[^\]]*\]);/)[1]);
const show=(label,z,K)=>{const r=run(z,K);console.log(`${label.padEnd(46)} first wrong at ${r.first===null?'none in 40 steps':r.first}   ${r.seq.slice(0,16).join(' ')}`);};
show('real zeros, K=1 (14.1347)',real,1);show('real zeros, K=2 (14.1347, 21.0220)',real,2);
for(const g of [12,13,13.5,14,14.3,15,16,18]){const z=real.slice();z[0]=g;show(`fake first zero ${g}, K=1`,z,1);}
for(const g of [19,20,20.5,21.5,22,23]){const z=real.slice();z[1]=g;show(`real first, fake second zero ${g}, K=2`,z,2);}
{const z=real.map(x=>x*1.03);show('all zeros stretched by 3 %, K=10',z,10);show('real zeros, K=10',real,10);}
