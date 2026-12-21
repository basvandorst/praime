const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
let seed=20261111;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const circles=[26654,49518,49695,38625,27015,16325];while(circles.length<36)circles.push(Math.floor(3000+rnd()*108000));
const om=Number(process.argv[2]),o=JSON.parse(process.argv[3]||'{}');let shown=0;
for(const S of circles){const d=new Dec(S,Object.assign({om:om*Math.PI,fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80,dbg:1},o));
 for(let n=d.lo;n<=S+400;n++){if(!d.cand(n))continue;const got=d.isPrime(n);if(got!==isP(n)){const i=d.info;const k=i.U.length;let diff='';for(let j=0;j<k;j++)diff+=i.best[j]===i.truth[j]?'.':'x';
   console.log(`S=${S} first error at ${n} (true ${isP(n)?1:0}), window from ${i.U[0]} (${k} cand.)\n   truth ${i.truth} cost ${i.truthCost.toFixed(2)}\n   best  ${i.best} cost ${i.bestCost.toFixed(2)}   differs ${diff}  nodes ${i.nodes}\n   gaps  ${i.U.map((u,j)=>j?u-i.U[j-1]:0).join(' ')}`);shown++;break;}}
 if(shown>=6)break;}
