const B=require('./core.js');const K=60000;B.zeros(K);const {Dec,isP}=B;
let seed=20261111;const rnd=()=>{seed=(seed*1103515245+12345)%2147483648;return seed/2147483648;};
const circles=[26654,49518,49695,38625,27015,16325];while(circles.length<36)circles.push(Math.floor(3000+rnd()*108000));
let shown=0;
for(const S of circles){const d=new Dec(S,{om:0.055*Math.PI,fill:'mu',taper:'tukey7',P:1000,sig2:0.01,ml:80,dbg:1});
 for(let n=d.lo;n<=S+400;n++){if(!d.cand(n))continue;const before=d.c;const got=d.isPrime(n);if(got!==isP(n)){const i=d.info;console.log(`S=${S} first error at ${n} (true ${isP(n)?1:0}); window of ${i.U.length} from ${i.U[0]}: best ${i.best} cost ${i.bestCost.toFixed(1)}; truth ${i.truth} cost ${i.truthCost.toFixed(1)}; nodes ${i.nodes}`);console.log('   R diagonal (first candidate first): '+i.diag);shown++;break;}}
 if(shown>=5)break;}
