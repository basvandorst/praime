"use strict";
const experiments = [
["Left shift","p << k","bit-left"],
["Right shift","p >> k","bit-right"],
["XOR","p XOR k","xor"],
["AND","p AND k","and"],
["OR","p OR k","or"],
["Masked NOT","(~p) AND N","not"],
["Reverse binary bits","reverse the binary digits of p","bit-reverse"],
["Count set bits","number of 1 bits in p","popcount"],
["Binary digit sum","sum of binary digits of p","bitsum"],
["Gray code","p XOR (p >> 1)","gray"],
["Modulo k","p mod k","mod-k"],
["Modular square","p² mod N","square-mod"],
["Modular cube","p³ mod N","cube-mod"],
["Modular multiplication","k·p mod N","multiply-mod"],
["Modular inverse","p⁻¹ mod N","inverse"],
["Modular exponentiation","2ᵖ mod N","power-mod"],
["Fibonacci modulo N","F(p) mod N","fib-mod"],
["Factorial modulo N","p! mod N","fact-mod"],
["Add k","p + k","add"],
["Subtract k","p − k","subtract"],
["Multiply by k","k·p","multiply"],
["Integer divide by k","floor(p / k)","divide"],
["Square","p²","square"],
["Integer square root","floor(√p)","sqrt"],
["Cube modulo N","p³ mod N","cube"],
["Double plus one","2p + 1","double-one"],
["Prime gap","nextPrime(p) − p","prime-gap"],
["Reciprocal mapping","floor(N / p)","reciprocal"],
["Reverse decimal digits","reverseDecimal(p)","reverse-dec"],
["Decimal digit sum","sum of decimal digits","digit-sum"],
["Product of decimal digits","product of decimal digits","digit-product"],
["Rotate decimal digits","move first digit to the end","rotate"],
["Swap first and last digit","swapEnds(p)","swap-ends"],
["Remove first decimal digit","removeFirst(p)","remove-first"],
["Remove last decimal digit","floor(p / 10)","remove-last"],
["Digit sum squared","digitSum(p)²","digit-square"],
["Binary digits as decimal","parse binary representation as decimal","binary-decimal"],
["Decimal digit reverse (alias)","reverseDecimal(p)","reverse-dec2"],
["Digit sum cubed","digitSum(p)³","digit-cube"],
["Digital root","repeated decimal digit sum","digital-root"],
["Prime index","π(p), the index of p among primes","prime-index"],
["Euler totient","φ(p)","totient"],
["Collatz step","3p + 1 (odd prime)","collatz"],
["Collatz even/odd step","p/2 if even, otherwise 3p+1","collatz-step"],
["Triangular number","p(p + 1)/2 mod N","triangular"],
["Fibonacci index","F(p) mod N","fib-index"],
["Sum of proper divisors","σ(p) − p","proper-divisors"],
["Distance to nearest square","min |p − m²|","square-distance"],
["Least quadratic non-residue","n₀(p): least a that is not a square mod p","nonres","1304"],
["Least primitive root","g(p): least primitive root mod p","primroot","1404"],
["Number of primitive roots","φ(p − 1)","phi-pm1","1401"],
["Decimal period of 1/p","ord_p(10): period length of 1/p","period10","1111"],
["Fermat quotient","(2^(p−1) − 1)/p mod N","fermat-q","1207"],
["Sum of two squares","a + b, where p = a² + b² (p ≡ 1 mod 4)","two-squares","1306"],
["Largest prime factor of p − 1","gpf(p − 1)","gpf-pm1","6201"],
["Largest prime factor of 3p + 1","gpf(3p + 1)","gpf-3p1","9409"],
["Goldbach partner of 2p","least prime q with 2p − q prime","goldbach","2022"],
["Twenty-fourth of p² − 1","(p² − 1)/24","p2m1-24","1104"],
["Mersenne number modulo N","(2ᵖ − 1) mod N","mersenne-mod","1501"],
["Euler's polynomial","p² + p + 41 mod N","euler41","5002"],
["Bertrand count","π(2p) − π(p)","bertrand","3003"],
["Cunningham chain length","number of primes in p, 2p+1, 4p+3, …","cunningham-len","6201"],
["Half of p − 1","(p − 1)/2","half","1110"],
["Smith sum of p + 1","digit sum of the prime factors of p + 1","smith-sum","6218"],
["Home-prime step of p + 1","prime factors of p + 1 written one after another","home-prime","6218"],
["Smallest factor of 2ᵖ − 1","least q = 2kp + 1 dividing 2ᵖ − 1 (k ≤ 2000)","mersenne-factor","1503"],
["Order of 2 mod p","ord_p(2)","ord2","1402"],
["Collatz stopping time","steps from p to 1","collatz-steps","9115"],
["Sum of divisors of p − 1","σ(p − 1)","sigma-pm1","9201"],
["p plus its reversal","p + reverse(p)","plus-reverse","6212"],
["Piatetski-Shapiro","⌊p^1.161⌋","piatetski","5013"],
["Wagstaff number modulo N","(2ᵖ + 1)/3 mod N","wagstaff","1107"],
["Repunit modulo N","R_p = (10ᵖ − 1)/9 mod N","repunit","1506"],
["Cullen number modulo N","p·2ᵖ + 1 mod N","cullen","6208"],
["Lucas number modulo N","L_p mod N","lucas","1514"],
["Pell number modulo N","P_p mod N","pell","1213"],
["Least prime ≡ 1 (mod p)","least prime of the form kp + 1","least-1modp","1510"],
["Product of two-square roots","a·b, where p = a² + b² (p ≡ 1 mod 4)","two-squares-prod","1306"],
["Fermat power","kᵖ mod N","k-power-mod","1201"],
["Wilson quotient","((p − 1)! + 1)/p mod N (p ≤ 200000)","wilson-q","1202"],
["Square root of −1 mod p","n₀^((p−1)/4) mod p (p ≡ 1 mod 4)","sqrt-minus1","1203"],
["2-adic valuation of p!","p − popcount(p)","v2-fact","1205"],
["Fibonacci quotient","F(p − (p/5))/p mod N","fib-quotient","1206"],
["Fermat quotient to base k","(k^(p−1) − 1)/p mod N","fermat-qk","1211"],
["Kempner function of p + 1","S(p + 1): least m with (p + 1) | m!","kempner","1214"],
["Representation x² + 2y²","x + y, where p = x² + 2y² (p ≡ 1, 3 mod 8)","x2-2y2","1307"],
["Consecutive primitive roots","least g with g and g + 1 both primitive roots mod p","consec-primroot","1403"],
["Romanov exponent","least k ≥ 1 with p + 2ᵏ prime (k ≤ 60)","romanov","1515"],
["Lucas–Lehmer residue","s_(p−2) mod N, s₀ = 4, s_(k+1) = s_k² − 2 (p ≤ 100000)","lucas-lehmer","6101"],
["Prime number theorem estimate","⌊p / ln p⌋","pnt","2003"],
["Logarithmic integral","⌊li(p)⌋","li","2005"],
["Littlewood difference","⌊li(p)⌋ − π(p)","li-minus-pi","2013"],
["Distinct prime factors of p + 1","ω(p + 1)","omega-p1","2024"],
["Goldbach partitions of 2p","r(2p): number of ways 2p = q + r with primes q ≤ r (p ≤ 50000)","goldbach-count","2037"],
["Gap merit","⌊100·g / ln p⌋, g = gap after p","gap-merit","3012"],
["Capelle floor","⌊p′·p″ / p⌋ with p′, p″ the next two primes","capelle","3017"],
["Gap difference","g(p′) − g(p): next gap minus this gap","gap-diff","3010"],
["Euler–Rodríguez chain length","number of x = 0, 1, 2, … with p + x(x+1) prime in a row","er-chain","4009"],
["Residue run length mod 4","consecutive primes from p with the same residue mod 4","run-mod4","4012"],
["Mean of neighbouring primes","(p₋ + p₊)/2","neighbour-mean","4014"],
["Pierpont distance","min |p − 2ᵘ·3ᵛ|","pierpont","6207"],
["Next palindrome","smallest palindrome ≥ p","palindrome","6211"],
["Happy steps","iterations of the digit-square sum until 1 or the 4-cycle","happy","6218"],
["Multiplicative persistence","steps of the digit product until one digit","persistence","6222"],
["Pillai witness","least m < p − 1 with m! ≡ −1 (mod p) (p ≤ 50000)","pillai","6221"],
["Proth exponent","least n ≥ 1 with p·2ⁿ + 1 prime (n ≤ 60)","proth","6203"],
["Riesel exponent","least n ≥ 1 with p·2ⁿ − 1 prime (n ≤ 60)","riesel","6203"],
["Least odd prime factor of p² + 1","least odd prime dividing p² + 1 (searched up to 10⁶; always ≡ 1 mod 4)","lpf-p2-1","1308"],
["Anti-divisor sum","SAD(p) = σ(2p − 1) + σ(2p + 1) − 4p","antidivisor","9205"],
["Largest prime factor of p + k","gpf(p + k)","gpf-pk","9207"],
["Digit product plus its prime count","P(p) + π(P(p))","digitprod-pi","9510"],
["The number before the prime","p − 1, and which small primes it contains","before","6206"],
["Order of p in the circle","ord_N(p): least e with pᵉ ≡ 1 (mod N)","ord-n","1402"],
["Remainder of N","N mod p","n-mod-p",""],
["Fibonacci entry point","α(p): least n with p | F(n)","fib-entry","1206"],
["Zeckendorf shift","write p as a sum of Fibonacci numbers, move each one up a step","zeckendorf-shift","1514"],
["Josephus survivor","J(p) = 2(p − 2^⌊log₂ p⌋) + 1","josephus",""],
["Stern diatomic value","fusc(p): Stern–Brocot / Calkin–Wilf sequence","fusc",""],
["Continued fraction period of √p","period length of the continued fraction of √p","cf-period","1307"],
["Emirp distance","|p − reverse(p)|","emirp-dist","6212"],
["Ulam spiral opposite","number on the opposite side of the same ring of the Ulam spiral","ulam-opposite",""],
["Kaprekar step","digits sorted descending minus digits sorted ascending","kaprekar",""],
["Prime modulo its index","p mod π(p)","p-mod-pi","2003"],
["Self-number step","p + digit sum of p","self-step",""]
];
const $ = id => document.getElementById(id);
const svg = $("graph"), NS = "http://www.w3.org/2000/svg";
const state = { selected:null, edges:[], nodes:{}, positions:{} };
document.querySelectorAll(".expCount").forEach(x=>x.textContent=experiments.length);document.title="Prime Connection Laboratory — "+experiments.length+" Experiments";
experiments.forEach((e,i)=>{const o=document.createElement("option");o.value=e[2];o.textContent=String(i+1).padStart(2,"0")+". "+e[0];$("experiment").appendChild(o);});
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function primesInRange(a,b){const r=[];for(let i=Math.max(2,a);i<=b;i++)if(prime(i))r.push(i);return r;}
function primePi(n){
 if(n<2)return 0;
 let r=Math.floor(Math.sqrt(n));while(r*r>n)r--;while((r+1)*(r+1)<=n)r++;
 const lo=new Float64Array(r+2),hi=new Float64Array(r+2);
 for(let i=1;i<=r;i++){lo[i]=i-1;hi[i]=Math.floor(n/i)-1;}
 for(let p=2;p<=r;p++){
   if(lo[p]===lo[p-1])continue;
   const sp=lo[p-1],p2=p*p,end=Math.min(r,Math.floor(n/p2));
   for(let i=1;i<=end;i++){const d=i*p;hi[i]-=(d<=r?hi[d]:lo[Math.floor(n/d)])-sp;}
   for(let v=r;v>=p2;v--)lo[v]-=lo[Math.floor(v/p)]-sp;
 }
 return hi[1];
}
let piCache=null;
function primeCount(n){
 if(n<2)return 0;
 if(!piCache||n<piCache.from||n>piCache.from+1100){
   const from=Math.max(2,n-50);piCache={from,base:primePi(from-1),list:primesInRange(from,from+1100)};
 }
 let c=piCache.base;for(const q of piCache.list){if(q>n)break;c++;}
 return c;
}
function digitSum(n){return String(Math.abs(n)).split("").reduce((s,d)=>s+Number(d),0);}
function digitProduct(n){return String(Math.abs(n)).split("").reduce((s,d)=>s*Number(d),1);}
function reverseDecimal(n){return Number(String(n).split("").reverse().join(""));}
const FIBS=(()=>{const s=new Set([0,1]);let a=1,b=2;while(a<=2.2e9){s.add(a);[a,b]=[b,a+b];}return s;})();
function isFib(n){return FIBS.has(n);}
function gcd(a,b){while(b){[a,b]=[b,a%b];}return a;}
function modPow(a,e,m){const M=BigInt(m);let r=1n%M,b=BigInt(a)%M,x=BigInt(e);while(x>0n){if(x&1n)r=r*b%M;b=b*b%M;x>>=1n;}return Number(r);}
function fibMod(n,m){const M=BigInt(m);function fd(k){if(k===0n)return[0n,1n];const[a,b]=fd(k>>1n);const c=a*((2n*b-a+M)%M)%M,d=(a*a+b*b)%M;return k&1n?[d,(c+d)%M]:[c,d];}return Number(fd(BigInt(n))[0]);}
function factorialMod(n,m){
 if(n>=m)return 0;
 if(n<=200000){let r=1%m;for(let i=2;i<=n;i++)r=Number(BigInt(r)*BigInt(i)%BigInt(m));return r;}
 if(prime(m)){
   const M=BigInt(m);let t=1n;for(let i=n+1;i<m;i++)t=t*BigInt(i)%M;
   return Number(((M-1n)*BigInt(inverseMod(Number(t),m)))%M);
 }
 let x=m,ok=true;
 for(let q=2;q*q<=x&&ok;q++){if(x%q)continue;let e=0;while(x%q===0){x/=q;e++;}let v=0;for(let t=q;t<=n;t*=q)v+=Math.floor(n/t);if(v<e)ok=false;}
 if(ok&&x>1&&x>n)ok=false;
 if(ok)return 0;
 const M=BigInt(m);let r=1n;for(let i=2;i<=n;i++)r=r*BigInt(i)%M;return Number(r);
}
function inverseMod(a,m){if(m===1||gcd(a,m)!==1)return null;let[r0,r1]=[m,a%m],[t0,t1]=[0,1];while(r1){const q=Math.floor(r0/r1);[r0,r1]=[r1,r0-q*r1];[t0,t1]=[t1,t0-q*t1];}return((t0%m)+m)%m;}
function nextPrime(n){let x=n+1;while(!prime(x))x++;return x;}
function modPowBig(a,e,m){let r=1n%m,b=a%m,x=e;while(x>0n){if(x&1n)r=r*b%m;b=b*b%m;x>>=1n;}return r;}
function factorize(n){const f=new Map();let x=n;for(let d=2;d*d<=x;d++){while(x%d===0){f.set(d,(f.get(d)||0)+1);x/=d;}}if(x>1)f.set(x,(f.get(x)||0)+1);return f;}
function gpf(n){if(n<2)return null;let x=n,g=1;for(let d=2;d*d<=x;d++){while(x%d===0){g=d;x/=d;}}return x>1?x:g;}
function jacobi(a,n){a%=n;let r=1;while(a){while(a%2===0){a/=2;const m=n%8;if(m===3||m===5)r=-r;}[a,n]=[n,a];if(a%4===3&&n%4===3)r=-r;a%=n;}return n===1?r:0;}
function leastNonResidue(p){if(p<3||p%2===0)return null;for(let a=2;a<p;a++){if(jacobi(a,p)===-1)return a;}return null;}
function leastPrimitiveRoot(p){if(p===2)return 1;if(!prime(p))return null;const qs=[...factorize(p-1).keys()];for(let g=2;g<p;g++){if(qs.every(q=>modPow(g,(p-1)/q,p)!==1))return g;}return null;}
function phiOf(n){let r=n;for(const q of factorize(n).keys())r=r/q*(q-1);return r;}
function ord10(p){if(p<2||gcd(p,10)!==1)return null;let n=phiOf(p);for(const [q,e] of factorize(n)){for(let i=0;i<e;i++){if(n%q===0&&modPow(10,n/q,p)===1)n/=q;else break;}}return n;}
function fermatQuotient(p,N){if(p<3||p%2===0)return null;const m=BigInt(p)*BigInt(N),r=modPowBig(2n,BigInt(p-1),m),t=(r-1n+m)%m;if(t%BigInt(p)!==0n)return null;return Number(t/BigInt(p)%BigInt(N));}
function twoSquares(p){if(p===2)return 2;if(p%4!==1)return null;for(let a=Math.floor(Math.sqrt(p));a*a*2>=p;a--){const b2=p-a*a,b=Math.round(Math.sqrt(b2));if(b*b===b2)return a+b;}return null;}
function goldbachPartner(p){if(p<2)return null;const n=2*p;for(let q=2;q<=p;q=nextPrime(q)){if(prime(n-q))return q;}return null;}
function cunninghamLen(p){if(!prime(p))return null;let x=p,c=1;while(2*x+1<4e15&&prime(2*x+1)){x=2*x+1;c++;}return c;}
function digitSum(n){let s=0;for(const ch of String(n))s+=+ch;return s;}
function smithSum(n){if(n<2)return null;let s=0;for(const [q,e] of factorize(n))s+=digitSum(q)*e;return s;}
function homePrimeStep(n){if(n<2)return null;let t="";for(const [q,e] of [...factorize(n)].sort((a,b)=>a[0]-b[0]))for(let i=0;i<e;i++)t+=String(q);return BigInt(t);}
function mersenneFactor(p){if(p<2)return null;if(p===2)return 3;for(let k=1;k<=2000;k++){const q=2*k*p+1;if(modPowBig(2n,BigInt(p),BigInt(q))===1n)return q;}return null;}
function ordBase(a,p){if(p<2||gcd(p,a)!==1)return null;let n=phiOf(p);for(const [q,e] of factorize(n)){for(let i=0;i<e;i++){if(n%q===0&&modPow(a,n/q,p)===1)n/=q;else break;}}return n;}
function collatzSteps(p){if(p<1)return null;let x=BigInt(p),c=0;while(x!==1n){x=(x&1n)?3n*x+1n:x/2n;c++;if(c>100000)return null;}return c;}
function sigmaOf(n){if(n<1)return null;let r=1;for(const [q,e] of factorize(n)){let t=1,pw=1;for(let i=0;i<e;i++){pw*=q;t+=pw;}r*=t;}return r;}
function isPrimeMR(n){if(n<2n)return false;for(const q of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){if(n===q)return true;if(n%q===0n)return false;}let d=n-1n,r=0;while((d&1n)===0n){d>>=1n;r++;}
 outer:for(const a of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n]){let x=modPowBig(a,d,n);if(x===1n||x===n-1n)continue;for(let i=1;i<r;i++){x=x*x%n;if(x===n-1n)continue outer;}return false;}return true;}
function leastPrime1ModP(p){if(p<2)return null;for(let k=1;k<=20000;k++){const q=BigInt(k)*BigInt(p)+1n;if(isPrimeMR(q))return Number(q);}return null;}
function matPowPell(n,N){const M=BigInt(N);let a=1n,b=0n,c=0n,d=1n,x=2n,y=1n,z=1n,w=0n,e=BigInt(n);
 while(e>0n){if(e&1n){[a,b,c,d]=[(a*x+b*z)%M,(a*y+b*w)%M,(c*x+d*z)%M,(c*y+d*w)%M];}[x,y,z,w]=[(x*x+y*z)%M,(x*y+y*w)%M,(z*x+w*z)%M,(z*y+w*w)%M];e>>=1n;}return Number(b);}
function lucasMod(n,N){const M=BigInt(N);function fd(k){if(k===0n)return[0n,1n];const[a,b]=fd(k>>1n);const c=a*((2n*b-a+M)%M)%M,d=(a*a+b*b)%M;return k&1n?[d,(c+d)%M]:[c,d];}const[f,g]=fd(BigInt(n));return Number(((2n*g-f)%M+M)%M);}
function twoSquaresPair(p){if(p===2)return[1,1];if(p%4!==1)return null;for(let a=Math.floor(Math.sqrt(p));a*a*2>=p;a--){const b2=p-a*a,b=Math.round(Math.sqrt(b2));if(b*b===b2)return[a,b];}return null;}
function wilsonQuotient(p,N){if(p<2||p>200000||!prime(p))return null;const m=p*N;let r=1;for(let i=2;i<p;i++)r=r*i%m;r=(r+1)%m;return r%p===0?Math.round(r/p)%N:null;}
function sqrtMinus1(p){if(p%4!==1||!prime(p))return null;const n0=leastNonResidue(p);return modPow(n0,(p-1)/4,p);}
function popcount(n){let c=0;while(n){c+=n&1;n=Math.floor(n/2);}return c;}
function fibQuotient(p,N){if(p<2||p===5||!prime(p))return null;const l=[1,4].includes(p%5)?1:-1,n=BigInt(p-l),M=BigInt(p)*BigInt(N);
 function fd(k){if(k===0n)return[0n,1n];const[a,b]=fd(k>>1n);const c=a*((2n*b-a+M)%M)%M,d=(a*a+b*b)%M;return k&1n?[d,(c+d)%M]:[c,d];}
 const F=fd(n)[0];return F%BigInt(p)===0n?Number(F/BigInt(p)%BigInt(N)):null;}
function fermatQuotientBase(p,N,base){if(p<3||gcd(p,base)!==1)return null;const m=BigInt(p)*BigInt(N),r=modPowBig(BigInt(base),BigInt(p-1),m),t=(r-1n+m)%m;return t%BigInt(p)===0n?Number(t/BigInt(p)%BigInt(N)):null;}
function kempner(n){if(n<2)return null;let best=1;for(const [q,e] of factorize(n)){let m=q,v=0;while(true){let t=m,c=0;while(t%q===0){t/=q;c++;}v+=c;if(v>=e)break;m+=q;}if(m>best)best=m;}return best;}
function x2plus2y2(p){if(p===2)return 1;if(!(p%8===1||p%8===3))return null;for(let y=1;2*y*y<p;y++){const x2=p-2*y*y,x=Math.round(Math.sqrt(x2));if(x*x===x2)return x+y;}return null;}
function consecPrimRoots(p){if(!prime(p)||p<3)return null;const qs=[...factorize(p-1).keys()],isPR=g=>qs.every(q=>modPow(g,(p-1)/q,p)!==1);let prev=isPR(1%p);for(let g=2;g<p;g++){const cur=isPR(g);if(prev&&cur)return g-1;prev=cur;}return null;}
function romanov(p){if(p<2)return null;for(let k=1;k<=60;k++){const q=BigInt(p)+(1n<<BigInt(k));if(isPrimeMR(q))return k;}return null;}
function lucasLehmer(p,N){if(p<3||p>100000)return null;const M=BigInt(N);let s=4n%M;for(let i=0;i<p-2;i++)s=(s*s-2n+M)%M;return Number(s);}
function li(x){if(x<2)return null;const L=Math.log(x);let sum=0,term=1;for(let n=1;n<200;n++){term*=L/n;const t=term/n;sum+=t;if(t<1e-12*sum&&n>L)break;}return 0.5772156649015329+Math.log(L)+sum;}
function omega(n){if(n<2)return 0;return factorize(n).size;}
let gbCache=null;
function goldbachCount(p){if(p<2||p>50000)return null;const lim=2*p;if(!gbCache||gbCache.lim<lim){const L=Math.max(lim,2000),sv=new Uint8Array(L+1);sv[0]=sv[1]=1;for(let i=2;i*i<=L;i++)if(!sv[i])for(let j=i*i;j<=L;j+=i)sv[j]=1;gbCache={lim:L,sv};}
 const sv=gbCache.sv;let c=0;for(let q=2;q<=p;q++)if(!sv[q]&&!sv[2*p-q])c++;return c;}
function erChain(p){let c=0;for(let x=0;;x++){const v=p+x*(x+1);if(v>4e15||!prime(v))break;c++;}return c;}
function runMod4(p){if(!prime(p))return null;const r=p%4;let c=1,x=p;while(c<200){x=nextPrime(x);if(x%4!==r)break;c++;}return c;}
function pierpontDist(p){let best=Infinity;for(let a=1;a<=p*2;a*=2){for(let b=a;b<=p*2;b*=3){const d=Math.abs(p-b);if(d<best)best=d;}if(a>p*2)break;}return best;}
function nextPalindrome(n){if(n<0)return null;for(let x=n;;x++){const t=String(x);if(t===t.split("").reverse().join(""))return x;}}
function happySteps(n){if(n<1)return null;let x=n,c=0;while(x!==1&&x!==4){let s=0;while(x){const d=x%10;s+=d*d;x=Math.floor(x/10);}x=s;c++;if(c>1000)return null;}return c;}
function persistence(n){let x=n,c=0;while(x>=10){let p=1;for(const ch of String(x))p*=+ch;x=p;c++;}return c;}
function pillaiWitness(p){if(!prime(p)||p>50000||p<3)return null;let f=1;for(let m=2;m<p-1;m++){f=f*m%p;if(f===p-1)return m;}return null;}
function protheExp(p,sign){if(p<1)return null;for(let n=1;n<=60;n++){const q=BigInt(p)*(1n<<BigInt(n))+BigInt(sign);if(q>1n&&isPrimeMR(q))return n;}return null;}
function lpfP2plus1(p){let v=BigInt(p)*BigInt(p)+1n;while(v%2n===0n)v/=2n;if(v===1n)return null;for(let d=3;d<=1000000;d+=2){if(v%BigInt(d)===0n)return d;if(BigInt(d)*BigInt(d)>v)return Number(v);}return null;}
function digitProduct(n){let r=1;for(const ch of String(n))r*=+ch;return r;}
function beforeInfo(p){const n=p-1;if(n<2)return null;const small=[2,3,5,7,11,13,17,19,23,29].filter(q=>n%q===0);
 let boost=1;for(const q of small)boost*=q/(q-1);
 const f=[...factorize(n)].map(([q,e])=>e>1?`${q}^${e}`:String(q)).join(" · ");
 return {n,small,boost,f};}
function fibPair(n,m){const M=BigInt(m);function fd(k){if(k===0n)return[0n,1n];const[a,b]=fd(k>>1n);const c=a*((2n*b-a+M)%M)%M,d=(a*a+b*b)%M;return k&1n?[d,(c+d)%M]:[c,d];}const[f,g]=fd(BigInt(n));return[Number(f),Number(g)];}
function divisorsOf(n){const f=factorize(n);let ds=[1];for(const [q,e] of f){const cur=ds.slice();let pw=1;for(let i=1;i<=e;i++){pw*=q;for(const d of cur)ds.push(d*pw);}}return ds.sort((a,b)=>a-b);}
function pisanoPrime(q){if(q===2)return 3;if(q===5)return 20;const bound=(q%5===1||q%5===4)?q-1:2*(q+1);for(const d of divisorsOf(bound)){const [a,b]=fibPair(d,q);if(a===0&&b===1)return d;}return null;}
function pisano(n){if(n<2)return 1;let r=1;for(const [q,e] of factorize(n)){let pq=pisanoPrime(q);if(pq===null)return null;for(let i=1;i<e;i++)pq*=q;r=r/gcd(r,pq)*pq;}return r;}
function fibEntry(p){if(p<2)return null;if(p===2)return 3;if(p===5)return 5;
 if(prime(p)){const bound=(p%5===1||p%5===4)?p-1:p+1;for(const d of divisorsOf(bound)){if(fibPair(d,p)[0]===0)return d;}return null;}
 if(p>200000)return null;let a=0,b=1;for(let n=1;n<=2*p+2;n++){[a,b]=[b,(a+b)%p];if(a===0)return n;}return null;}
function zeckShift(n){if(n<1)return null;const F=[1,2];while(F[F.length-1]<=n)F.push(F[F.length-1]+F[F.length-2]);F.push(F[F.length-1]+F[F.length-2]);
 let r=n,out=0;for(let i=F.length-2;i>=0;i--){if(F[i]<=r){r-=F[i];out+=F[i+1];}}return out;}
function fusc(n){if(n<0)return null;let a=1,b=0;while(n>0){if(n%2===0)a+=b;else b+=a;n=Math.floor(n/2);}return b;}
function cfPeriod(n){const a0=Math.floor(Math.sqrt(n));if(a0*a0===n||n<2)return null;let m=0,d=1,a=a0,c=0;do{m=d*a-m;d=(n-m*m)/d;a=Math.floor((a0+m)/d);c++;}while(a!==2*a0&&c<5000000);return c;}
function ulamOpposite(n){if(n<2)return null;const k=Math.ceil((Math.sqrt(n)-1)/2),top=(2*k+1)*(2*k+1);return n+4*k<=top?n+4*k:n-4*k;}
function kaprekar(n){const d=String(n).split("");const hi=Number(d.slice().sort().reverse().join("")),lo=Number(d.slice().sort().join(""));return hi-lo;}
let bertCache=null;
function bertrandCount(p,S,N){
 if(!bertCache||bertCache.S!==S||bertCache.N!==N){
   const lo=[],hi=[];for(let x=S;x<=N;x++)if(prime(x))lo.push(x);for(let x=2*S;x<=2*N;x++)if(prime(x))hi.push(x);
   bertCache={S,N,base:primePi(2*S-1)-primePi(S-1),lo,hi};
 }
 const c=bertCache;let a=0,b=0;for(const q of c.hi){if(q>2*p)break;a++;}for(const q of c.lo){if(q>p)break;b++;}
 return c.base+a-b;
}
function previousPrime(n){let x=n-1;while(x>=2&&!prime(x))x--;return x<2?null:x;}
function phi(n){let r=n;for(let p=2;p*p<=n;p++)if(n%p===0){while(n%p===0)n/=p;r-=r/p;}if(n>1)r-=r/n;return Math.round(r);}
function binaryReverse(n){const bits=n.toString(2);return parseInt([...bits].reverse().join(""),2);}
function binaryAsDecimal(n){return Number(n.toString(2));}
function triangularMod(n,N){return ((n*(n+1)/2)%N);}
function properDivisorSum(n){let s=1;for(let d=2;d*d<=n;d++)if(n%d===0){s+=d;if(d*d!==n)s+=n/d;}return n===1?0:s;}
function transform(p,code,k,N,S,C){
 let y=null;
 switch(code){
 case "bit-left": y=p*2**k;break;
 case "bit-right": y=Math.floor(p/2**k);break;
 case "xor": y=p^k;break;
 case "and": y=p&k;break;
 case "or": y=p|k;break;
 case "not": y=(~p)&N;break;
 case "bit-reverse": y=binaryReverse(p);break;
 case "popcount": y=p.toString(2).replace(/0/g,"").length;break;
 case "bitsum": y=p.toString(2).split("").reduce((s,d)=>s+Number(d),0);break;
 case "gray": y=p^(p>>1);break;
 case "mod-k": y=p%k;break;
 case "square-mod": y=modPow(p,2,N);break;
 case "cube-mod": y=modPow(p,3,N);break;
 case "multiply-mod": y=(p*k)%N;break;
 case "inverse": y=inverseMod(p,N);break;
 case "power-mod": y=modPow(2,p,N);break;
 case "fib-mod": case "fib-index": y=fibMod(p,N);break;
 case "fact-mod": y=factorialMod(p,N);break;
 case "add": y=p+k;break;
 case "subtract": y=p-k;break;
 case "multiply": y=p*k;break;
 case "divide": y=Math.floor(p/k);break;
 case "square": y=BigInt(p)*BigInt(p);break;
 case "sqrt": y=Math.floor(Math.sqrt(p));break;
 case "cube": y=modPow(p,3,N);break;
 case "double-one": y=2*p+1;break;
 case "prime-gap": y=nextPrime(p)-p;break;
 case "reciprocal": y=Math.floor(N/p);break;
 case "reverse-dec": case "reverse-dec2": y=reverseDecimal(p);break;
 case "digit-sum": y=digitSum(p);break;
 case "digit-product": y=digitProduct(p);break;
 case "rotate": {const s=String(p);y=Number(s.slice(1)+s[0]);break;}
 case "swap-ends": {const s=String(p);y=Number(s.length<2?s:s.at(-1)+s.slice(1,-1)+s[0]);break;}
 case "remove-first": y=Number(String(p).slice(1))||0;break;
 case "remove-last": y=Math.floor(p/10);break;
 case "digit-square": y=digitSum(p)**2;break;
 case "binary-decimal": y=BigInt(p.toString(2));break;
 case "digit-cube": y=digitSum(p)**3;break;
 case "digital-root": y=1+(p-1)%9;break;
 case "next-prime": y=nextPrime(p);break;
 case "previous-prime": y=previousPrime(p);break;
 case "prime-index": y=primeCount(p);break;
 case "totient": y=phi(p);break;
 case "collatz": y=3*p+1;break;
 case "collatz-step": y=p%2===0?p/2:3*p+1;break;
 case "triangular": y=Number(BigInt(p)*BigInt(p+1)/2n%BigInt(N));break;
 case "proper-divisors": y=properDivisorSum(p);break;
 case "square-distance": {const m=Math.round(Math.sqrt(p));y=Math.min(Math.abs(p-m*m),Math.abs(p-(m-1)*(m-1)),Math.abs(p-(m+1)*(m+1)));break;}
 case "nonres": y=leastNonResidue(p);break;
 case "primroot": y=leastPrimitiveRoot(p);break;
 case "phi-pm1": y=p>2?phiOf(p-1):(p===2?1:null);break;
 case "period10": y=ord10(p);break;
 case "fermat-q": y=fermatQuotient(p,N);break;
 case "two-squares": y=twoSquares(p);break;
 case "gpf-pm1": y=gpf(p-1);break;
 case "gpf-3p1": y=gpf(3*p+1);break;
 case "goldbach": y=goldbachPartner(p);break;
 case "p2m1-24": {const t=BigInt(p)*BigInt(p)-1n;y=p>3&&t%24n===0n?t/24n:null;break;}
 case "mersenne-mod": y=(modPow(2,p,N)-1+N)%N;break;
 case "euler41": y=Number((BigInt(p)*BigInt(p)+BigInt(p)+41n)%BigInt(N));break;
 case "bertrand": y=bertrandCount(p,S,N);break;
 case "cunningham-len": y=cunninghamLen(p);break;
 case "half": y=Math.floor((p-1)/2);break;
 case "smith-sum": y=smithSum(p+1);break;
 case "home-prime": y=homePrimeStep(p+1);break;
 case "mersenne-factor": y=mersenneFactor(p);break;
 case "ord2": y=ordBase(2,p);break;
 case "collatz-steps": y=collatzSteps(p);break;
 case "sigma-pm1": y=sigmaOf(p-1);break;
 case "plus-reverse": y=p+Number(String(p).split("").reverse().join(""));break;
 case "piatetski": y=Math.floor(Math.pow(p,1.161));break;
 case "wagstaff": {if(p%2===0){y=null;break;}const m=3n*BigInt(N),r=(modPowBig(2n,BigInt(p),m)+1n)%m;y=r%3n===0n?Number(r/3n%BigInt(N)):null;break;}
 case "repunit": {const m=9n*BigInt(N),r=(modPowBig(10n,BigInt(p),m)-1n+m)%m;y=Number(r/9n%BigInt(N));break;}
 case "cullen": y=Number((BigInt(p)*modPowBig(2n,BigInt(p),BigInt(N))+1n)%BigInt(N));break;
 case "lucas": y=lucasMod(p,N);break;
 case "pell": y=matPowPell(p,N);break;
 case "least-1modp": y=leastPrime1ModP(p);break;
 case "two-squares-prod": {const t=twoSquaresPair(p);y=t?t[0]*t[1]:null;break;}
 case "k-power-mod": y=modPow(k,p,N);break;
 case "wilson-q": y=wilsonQuotient(p,N);break;
 case "sqrt-minus1": y=sqrtMinus1(p);break;
 case "v2-fact": y=p-popcount(p);break;
 case "fib-quotient": y=fibQuotient(p,N);break;
 case "fermat-qk": y=fermatQuotientBase(p,N,k);break;
 case "kempner": y=kempner(p+1);break;
 case "x2-2y2": y=x2plus2y2(p);break;
 case "consec-primroot": y=consecPrimRoots(p);break;
 case "romanov": y=romanov(p);break;
 case "lucas-lehmer": y=lucasLehmer(p,N);break;
 case "pnt": y=p>1?Math.floor(p/Math.log(p)):null;break;
 case "li": {const v=li(p);y=v===null?null:Math.floor(v);break;}
 case "li-minus-pi": {const v=li(p);y=v===null?null:Math.floor(v)-primeCount(p);break;}
 case "omega-p1": y=omega(p+1);break;
 case "goldbach-count": y=goldbachCount(p);break;
 case "gap-merit": {if(p<3){y=null;break;}const g=nextPrime(p)-p;y=Math.floor(100*g/Math.log(p));break;}
 case "capelle": {const q=nextPrime(p),r=nextPrime(q);y=BigInt(q)*BigInt(r)/BigInt(p);break;}
 case "gap-diff": {const q=nextPrime(p),r=nextPrime(q);y=(r-q)-(q-p);break;}
 case "er-chain": y=erChain(p);break;
 case "run-mod4": y=runMod4(p);break;
 case "neighbour-mean": {const a=previousPrime(p),b=nextPrime(p);y=a===null?null:Math.floor((a+b)/2);break;}
 case "pierpont": y=pierpontDist(p);break;
 case "palindrome": y=nextPalindrome(p);break;
 case "happy": y=happySteps(p);break;
 case "persistence": y=persistence(p);break;
 case "pillai": y=pillaiWitness(p);break;
 case "proth": y=protheExp(p,1);break;
 case "riesel": y=protheExp(p,-1);break;
 case "lpf-p2-1": y=lpfP2plus1(p);break;
 case "antidivisor": y=p>1?sigmaOf(2*p-1)+sigmaOf(2*p+1)-4*p:null;break;
 case "gpf-pk": y=gpf(p+k);break;
 case "digitprod-pi": {const d=digitProduct(p);y=d+(d>=2?primeCount(d):0);break;}
 case "before": y=p>1?p-1:null;break;
 case "ord-n": y=N>1?ordBase(p%N,N):null;break;
 case "n-mod-p": y=p>0?N%p:null;break;
 case "fib-entry": y=fibEntry(p);break;
 case "zeckendorf-shift": y=zeckShift(p);break;
 case "josephus": y=p>=1?2*(p-2**Math.floor(Math.log2(p)))+1:null;break;
 case "fusc": y=fusc(p);break;
 case "cf-period": y=cfPeriod(p);break;
 case "emirp-dist": y=Math.abs(p-Number(String(p).split("").reverse().join("")));break;
 case "ulam-opposite": y=ulamOpposite(p);break;
 case "kaprekar": y=kaprekar(p);break;
 case "p-mod-pi": {const c=primeCount(p);y=c>0?p%c:null;break;}
 case "self-step": y=p+digitSum(p);break;
 }
 if(y===null)return null;
 if(typeof y!=="bigint"){if(!Number.isFinite(y))return null;y=BigInt(Math.trunc(y));}
 transform.lastRaw=y;
 const bS=BigInt(S),bC=BigInt(C),bE=bS+bC-1n;
 if($("overflow").value==="wrap"){
   y=((y-bS)%bC+bC)%bC+bS;
 } else if(y<bS||y>bE) return null;
 return Number(y);
}
function el(tag,attrs){const e=document.createElementNS(NS,tag);Object.entries(attrs).forEach(([k,v])=>e.setAttribute(k,v));return e;}
function render(){
 if($("sourceMode").value==="chain"&&$("doubleWheel").checked)$("doubleWheel").checked=false;
 const C=Number($("limit").value),k=Number($("parameter").value),code=$("experiment").value;
 const S=readStart(),N=S+C-1,dbl=$("doubleWheel").checked,W=dbl?2*C:C,E=S+W-1;state.range={S,N,primes:0};
 $("limitLabel").textContent=C;$("kLabel").textContent=k;$("rangeLabel").textContent="("+S+"–"+N+(dbl?", wheel to "+E:"")+")";
 const exp=experiments.find(e=>e[2]===code);
 const srcMode=$("sourceMode").value;$("experiment").disabled=srcMode==="start-all";$("chainOpts").hidden=srcMode!=="chain";
 const chain=srcMode==="chain";$("doubleWheel").disabled=chain;$("lineFilter").disabled=chain;
 const srcTxt=srcMode==="primes"?"Sources are primes from "+S+" to "+N:srcMode==="start-one"?"Source is the start number "+S:chain?"Chain from the start number "+S+", each destination is the next source":"Source is the start number "+S+", one arrow per transformation";
 $("formula").textContent=(srcMode==="start-all"?"All "+experiments.length+" rules":"Rule: "+exp[1])+" · "+srcTxt+" · N = "+N+"."+(chain&&state.chain?" Stopped after "+state.chain.steps+" step"+(state.chain.steps===1?"":"s")+": "+state.chain.reason+".":"")+(dbl?" Double wheel: "+S+"–"+E+", destinations continue into the next lap.":"");
 svg.innerHTML="";state.edges=[];state.nodes={};state.positions={};state.selected=null;
 const cx=400,cy=400,r=345,ps=srcMode==="primes"?primesInRange(S,N):[S];state.range.primes=ps.length;
 const sp=2*Math.PI*r/W,nodeR=Math.min(14,Math.max(0.9,sp*0.425)),inside=nodeR>=9;
 const fontSize=Math.min(11,nodeR*(String(E).length>3?0.7:1));
 state.labels=[];state.dots=[];state.labelMeta={sp,inside,nodeR,r,cx,cy,baseDr:Math.min(Math.max(2.6,nodeR*0.3),Math.max(1.1,sp*0.45))};
 for(let n=S;n<=E;n++){const a=-Math.PI/2+2*Math.PI*(n-S)/W;state.positions[n]={x:cx+r*Math.cos(a),y:cy+r*Math.sin(a),a};}
 const marker=el("marker",{id:"arrow",viewBox:"0 0 10 10",refX:"8",refY:"5",markerUnits:"userSpaceOnUse",markerWidth:"5.75",markerHeight:"5.75",orient:"auto-start-reverse"});
 marker.appendChild(el("path",{d:"M 0 0 L 10 5 L 0 10 z",fill:"#9ab0cc"}));svg.appendChild(marker);
 [["arrow-out","#facc15"],["arrow-in","#22d3ee"],["arrow-near","#4ade80"]].forEach(([id,c])=>{const m=el("marker",{id,viewBox:"0 0 10 10",refX:"8",refY:"5",markerUnits:"userSpaceOnUse",markerWidth:"10.4",markerHeight:"10.4",orient:"auto-start-reverse"});m.appendChild(el("path",{d:"M 0 0 L 10 5 L 0 10 z",fill:c}));svg.appendChild(m);});
 const addEdge=(p,cd,ex,xi)=>{const y=transform(p,cd,k,N,S,C);if(y!==null&&y!==p){const raw=transform.lastRaw,base=dbl?{from:p,to:p+(((y-p)%C)+C)%C,lap1:y,raw}:{from:p,to:y,raw};if(ex){base.rule=ex[1];base.expName=ex[0];base.expNr=xi+1;}state.edges.push(base);}};
 state.chain=null;
 if(srcMode==="start-all")experiments.forEach((ex,xi)=>addEdge(S,ex[2],ex,xi));
 else if(chain){
   const max=Math.min(1000,Math.max(1,Math.round(Number($("chainMax").value))||50)),stopMiss=$("chainStop").value==="miss",{lo,hi}=win();
   const hitAt=y=>{for(let q=y-lo;q<=y+hi;q++)if(q>=2&&isInd(q))return true;return false;};
   let x=S,reason=`reached the maximum of ${max} steps`;const seen=new Set([S]);
   for(let step=1;step<=max;step++){
     const y=transform(x,code,k,N,S,C);
     if(y===null){reason=`step ${step} is undefined or falls outside the circle`;break;}
     if(y===x){reason=`${x} maps to itself (fixed point)`;break;}
     state.edges.push({from:x,to:y,raw:transform.lastRaw,step});
     if(seen.has(y)){reason=`${y} was already visited, so the chain repeats from here`;break;}
     if(stopMiss&&!hitAt(y)){reason=`step ${step} (→ ${y}) is not a hit`;break;}
     seen.add(y);x=y;
   }
   state.chain={reason,steps:state.edges.length,visited:new Set([S,...state.edges.map(e=>e.to)])};
 }
 else ps.forEach(p=>addEdge(p,code,null,0));
 state.primeNr=new Map(ps.map((q,i)=>[q,i+1]));state.srcMode=srcMode;
 if((code==="fib-mod"||code==="fib-index")&&!chain){const pi=pisano(N);if(pi!==null){const Lp=pi<C?` Short period: F(p) mod N repeats every ${pi} numbers, so the ${ps.length} primes can reach at most ${Math.min(pi,C)} destinations${pi<=C/5?" (expect hubs)":""}.`:"";$("formula").textContent+=` Pisano period π(N) = ${pi}.`+Lp;}}
 if(chain)$("formula").textContent="Rule: "+exp[1]+" · "+srcTxt+" · N = "+N+". Stopped after "+state.chain.steps+" step"+(state.chain.steps===1?"":"s")+": "+state.chain.reason+".";
 state.circle={S,C,N,W,E,dbl};computeNear();
 state.params={code,k,S,C,N,W,E,dbl,rule:exp[1]};
 const hitLayer=el("g",{class:"hit-layer"});
 state.edges.forEach(edge=>{
   const a=state.positions[edge.from],b=state.positions[edge.to];
   const dx=b.x-a.x,dy=b.y-a.y,len=Math.hypot(dx,dy)||1;
   edge.geo={ax:a.x,ay:a.y,bx:b.x,by:b.y,ux:dx/len,uy:dy/len};
   const line=el("line",{class:"edge","marker-end":"url(#arrow)","data-from":edge.from,"data-to":edge.to});
   svg.appendChild(line);edge.element=line;
   const hit=el("line",{class:"edge-hit"});hitLayer.appendChild(hit);edge.hit=hit;
   if(edge.step){const t=el("text",{class:"step-label"});t.textContent=edge.step;edge.label=t;}
   hit.addEventListener("pointerenter",ev=>showTip(edge,ev));
   hit.addEventListener("pointermove",ev=>moveTip(ev));
   hit.addEventListener("pointerleave",()=>hideTip(edge));
   hit.addEventListener("click",ev=>{if(!view.moved){ev.stopPropagation();showTip(edge,ev);tipPinned=edge;}});
 });
 svg.appendChild(hitLayer);hideTip();
 state.edges.forEach(e=>{if(e.label)svg.appendChild(e.label);});
 for(let n=S;n<=E;n++){
   const p=state.positions[n],g=el("g",{class:"node"+(prime(n)?" prime":"")+(MERSENNE.has(n)&&mersMode()?" mersenne":"")+(MEXP.has(n)&&mersMode()?" mexp":"")+(srcMode!=="primes"&&n===S?" source":"")+(n>N?" lap2":"")});
   g.appendChild(el("circle",{class:"hit",cx:p.x,cy:p.y,r:Math.max(nodeR,sp*0.5)}));
   g.appendChild(el("circle",{class:"body",cx:p.x,cy:p.y,r:nodeR}));
   if($("showLabels").checked){
     let t;
     if(inside){t=el("text",{x:p.x,y:p.y});t.style.fontSize=fontSize+"px";}
     else{
       const flip=Math.cos(p.a)<0;
       t=el("text",{"text-anchor":flip?"end":"start"});
       state.labels.push({n,el:t,a:p.a,deg:p.a*180/Math.PI+(flip?180:0)});
     }
     t.textContent=n;g.appendChild(t);
   }
   g.addEventListener("click",()=>{if(!view.moved)selectNode(n);});
   svg.appendChild(g);state.nodes[n]=g;
 }
 $("stats").innerHTML=`<div class="stat"><b>${C}</b><span>Numbers on circle${dbl?" (+"+C+" next lap)":""}</span></div><div class="stat"><b>${chain&&state.chain?state.chain.visited.size:ps.length}</b><span>${srcMode==="primes"?"Prime sources":chain?"Numbers visited in chain":"Source (start number)"}</span></div><div class="stat"><b>${state.edges.length}</b><span>Valid connections</span></div><div class="stat"><b>${new Set(state.edges.map(e=>e.to)).size}</b><span>Unique destinations</span></div><div class="stat"><b>${(()=>{let c=0;for(let n=S;n<=N;n++)if(isFib(n))c++;return c;})()}</b><span>Fibonacci numbers on circle</span></div><div class="stat"><b id="shownCount">${state.edges.length}</b><span>Lines after filter</span></div><div class="stat"><b id="nearCount">0</b><span>Land <span class="winPhrase">within ±2 of a prime</span></span></div><div class="stat"><b id="nearExp">0</b><span>Expected by chance</span></div><div class="stat"><b id="nearMatched">0</b><span>Expected, matched on residue mod 30</span></div>`;
 $("details").textContent="Click any number to see its lines.";
 applyView();
 applyHighlight();
}
function selectNode(n){
 state.selected=n;
 Object.values(state.nodes).forEach(g=>g.classList.remove("selected"));
 state.nodes[n].classList.add("selected");
 applyHighlight();
 const outgoing=state.edges.filter(e=>e.from===n),incoming=state.edges.filter(e=>e.to===n);
 const isSrc=state.srcMode==="primes"?prime(n):state.srcMode==="chain"?state.edges.some(e=>e.from===n):n===state.params.S;
 const dest=state.params.dbl&&n>state.params.N?"none (next lap, not a source)":!isSrc?(state.srcMode==="primes"?"none (not prime, so not a source)":state.srcMode==="chain"?"none (the chain does not pass through it)":"none (only the start number is a source)"):outgoing.length?outgoing.map(e=>e.to).join(", "):"no valid destination (undefined, outside range, or self-loop)";
 const nearTxt=outgoing.length===1?(()=>{const a=state.near.primesAround(outgoing[0].to);return `<br><span class="key-near">Lands ${winPhrase()}</span>: <b>${a.length?"yes ("+a.join(", ")+")":"no"}</b>`;})():"";
 const beforeTxt=(state.params.code==="before"&&outgoing.length===1)?(()=>{const bi=beforeInfo(n);return bi?`<br><span class="muted">p − 1 = ${bi.f}; small primes in it: ${bi.small.length?bi.small.join(", "):"none"} → prime chance of p was ×${bi.boost.toFixed(2)}</span>`:"";})():"";
 $("details").innerHTML=`<b>${prime(n)?"Prime":"Number"} ${n}</b><br><span class="key-out">Outgoing</span> to: <b>${dest}</b>${nearTxt}${beforeTxt}<br><span class="key-in">Incoming</span> from: <b>${incoming.length?incoming.map(e=>e.from).join(", "):"none"}</b>`;
}
function applyHighlight(){
 const n=state.selected,dir=$("direction").value,showAll=$("showAll").checked,lf=state.srcMode==="chain"?"all":$("lineFilter").value;
 let passed=0,nearN=0,nearE=0,nearM=0;const hn=$("highlightNear").checked;
 state.edges.forEach(e=>{
   const pass=lf==="all"||(lf==="up"?e.to>e.from:e.to<e.from);if(pass)passed++;
   const isOut=pass&&n!==null&&e.from===n&&dir!=="in",isIn=pass&&n!==null&&e.to===n&&dir!=="out";
   e.element.classList.toggle("out",isOut);
   e.element.classList.toggle("in",isIn&&!isOut);
   const nearOn=pass&&hn&&e.near&&!isOut&&!isIn;
   if(pass&&e.near)nearN++;
   if(pass){nearE+=chanceFor(e,lf,state.near.nf,state.near.pre);nearM+=chanceMatched(e,lf,state.near.nf,state.near.pre30);}
   e.element.classList.toggle("near",nearOn);
   e.element.classList.toggle("dim",n!==null&&!isOut&&!isIn);
   e.element.setAttribute("marker-end",isOut?"url(#arrow-out)":isIn?"url(#arrow-in)":nearOn?"url(#arrow-near)":"url(#arrow)");
   e.element.style.display=pass&&(showAll||isOut||isIn)?"":"none";
   if(e.hit)e.hit.style.display=e.element.style.display;
   if(e.label)e.label.style.display=e.element.style.display;
   if(isOut||isIn||nearOn)svg.insertBefore(e.element,svg.querySelector(".node"));
 });
 const sc=$("shownCount");if(sc)sc.textContent=passed;
 const nc=$("nearCount");if(nc){nc.textContent=passed?`${nearN} (${Math.round(nearN/passed*100)}%)`:"0";$("nearExp").textContent=passed?`${nearE.toFixed(1)} (${Math.round(nearE/passed*100)}%)`:"0";const nm=$("nearMatched");if(nm)nm.textContent=passed?`${nearM.toFixed(1)} (${Math.round(nearM/passed*100)}%)`:"0";}
 const h=$("emptyHint"),R=state.range;let msg="";
 if(R&&R.primes&&!state.edges.length)msg=$("overflow").value==="skip"
   ?`No lines: every destination falls outside ${R.S}–${R.N}. Choose “Wrap around (mod N)” under “Destinations outside circle” to fold them back onto the circle.`
   :"This transformation gives no lines in this range.";
 else if(R&&R.primes&&!passed)msg="All lines are hidden by the line filter. Set “Line filter” to “All lines” to see them again.";
 else if(R&&!R.primes)msg=`There are no primes between ${R.S} and ${R.N}, so there are no lines.`;
 h.textContent=msg;h.hidden=!msg;
 updateWinText();
 renderTable();
}
function updateVisibility(){applyHighlight();}
const MERSENNE=new Set([3,7,31,127,8191,131071,524287,2147483647]);
const MEXP=new Set([2,3,5,7,13,17,19,31,61,89,107,127,521,607,1279,2203,2281,3217,4253,4423,9689,9941,11213,19937,21701,23209,44497,86243,110503,132049,216091,756839,859433,1257787,1398269,2976221,3021377,6972593,13466917,20996011,24036583,25964951,30402457,32582657,37156667,42643801,43112609,57885161,74207281,77232917,82589933,136279841]);
function indMode(){return $("indicator").value;}
function mersMode(){return indMode()!=="prime";}
function isInd(n){const m=indMode();return m==="mersenne"?MERSENNE.has(n):m==="mexp"?MEXP.has(n):prime(n);}
function noun(){const m=indMode();return m==="mersenne"?"Mersenne prime":m==="mexp"?"Mersenne exponent":"prime";}
function nounCap(){const m=indMode();return m==="mersenne"?"Mersenne prime":m==="mexp"?"Mersenne exponent":"Prime";}
function win(){return {lo:Number($("nearMinus").value),hi:Number($("nearPlus").value)};}
function winLabel(){const {lo,hi}=win();return lo===0&&hi===0?"exact":lo===hi?`±${lo}`:`−${lo}/+${hi}`;}
function winPhrase(){const {lo,hi}=win();return lo===0&&hi===0?`exactly on a ${noun()}`:`within ${winLabel()} of a ${noun()}`;}
function updateWinText(){document.querySelectorAll(".nounLabel").forEach(x=>x.textContent=noun());document.querySelectorAll(".nounCap").forEach(x=>x.textContent=nounCap());document.querySelectorAll(".mers-pill").forEach(x=>x.hidden=!mersMode());document.querySelectorAll(".mexp-pill").forEach(x=>x.hidden=!mersMode());document.querySelectorAll(".winPhrase").forEach(x=>x.textContent=winPhrase());document.querySelectorAll(".winLabel").forEach(x=>x.textContent=lo0()?"(exact hit)":"within "+winLabel());}
function lo0(){const {lo,hi}=win();return lo===0&&hi===0;}
function computeNear(){
 const {S,C,N,W,E,dbl}=state.circle,{lo,hi}=win(),pad=10;
 const pr=new Uint8Array(W+2*pad);for(let x=S-pad;x<=E+pad;x++)pr[x-S+pad]=x>=2&&isInd(x)?1:0;
 const nf=new Uint8Array(W),pre=new Uint32Array(W+1),pf=new Uint8Array(W),preP=new Uint32Array(W+1);
 for(let i=0;i<W;i++){let f=0;for(let d=-lo;d<=hi;d++)if(pr[i+pad+d]){f=1;break;}nf[i]=f;pre[i+1]=pre[i]+f;pf[i]=pr[i+pad];preP[i+1]=preP[i]+pf[i];}
 const K=30,pre30=[],preP30=[],cnt30=[];
 for(let r=0;r<K;r++){pre30.push(new Uint32Array(W+1));preP30.push(new Uint32Array(W+1));cnt30.push(new Uint32Array(W+1));}
 for(let i=0;i<W;i++){const r=(S+i)%K;for(let c=0;c<K;c++){pre30[c][i+1]=pre30[c][i]+(c===r?nf[i]:0);preP30[c][i+1]=preP30[c][i]+(c===r?pf[i]:0);cnt30[c][i+1]=cnt30[c][i]+(c===r?1:0);}}
 state.near={S,C,N,W,E,dbl,nf,pre,pf,preP,lo,hi,K,pre30,preP30,cnt30,primesAround:y=>{const a=[];for(let q=y-lo;q<=y+hi;q++)if(q>=2&&isInd(q))a.push(q);return a;}};
 state.edges.forEach(e=>{e.near=nf[e.to-S]===1;});
 updateWinText();
}
function chanceMatched(e,lf,flags,pre30){const M=state.near,i=e.from-M.S,r=e.to%M.K,P=pre30[r],Q=M.cnt30[r];
 const seg=(a,b)=>{const h=P[b]-P[a],c=Q[b]-Q[a];return c>0?h/c:0;};
 if(M.dbl)return seg(i+1,i+M.C);
 if(lf==="up")return seg(i+1,M.C);
 if(lf==="down")return seg(0,i);
 const own=(e.from%M.K===r)?1:0,h=P[M.C]-own*flags[i],c=Q[M.C]-own;return c>0?h/c:0;}
function chanceFor(e,lf,flags,pre){const M=state.near,i=e.from-M.S;
 if(M.dbl)return (pre[i+M.C]-pre[i+1])/(M.C-1);
 if(lf==="up"){const c=M.N-e.from;return c>0?(pre[M.C]-pre[i+1])/c:0;}
 if(lf==="down")return i>0?pre[i]/i:0;
 return (pre[M.C]-flags[i])/(M.C-1);}
function neverNear(y){if(y<=7)return false;const {lo,hi}=win();for(let q=y-lo;q<=y+hi;q++)if(q%2&&q%3&&q%5)return false;return true;}
function tableRows(){const lf=state.srcMode==="chain"?"all":$("lineFilter").value;
 return state.edges.filter(e=>lf==="all"||(lf==="up"?e.to>e.from:e.to<e.from)).sort((a,b)=>(a.step&&b.step)?a.step-b.step:a.from-b.from||(a.expNr||0)-(b.expNr||0)).map(e=>({e,nr:e.step||e.expNr||state.primeNr.get(e.from),destPrime:isInd(e.to),around:state.near.primesAround(e.to)}));}
function renderTable(){
 if(!state.near)return;const lf=state.srcMode==="chain"?"all":$("lineFilter").value,rows=tableRows(),M=state.near,n=rows.length;
 let ep=0,en=0,dp=0,dn=0,imp=0,p6=0,epm=0,enm=0;
 rows.forEach(r=>{ep+=chanceFor(r.e,lf,M.pf,M.preP);en+=chanceFor(r.e,lf,M.nf,M.pre);epm+=chanceMatched(r.e,lf,M.pf,M.preP30);enm+=chanceMatched(r.e,lf,M.nf,M.pre30);if(r.destPrime)dp++;if(r.around.length)dn++;if(neverNear(r.e.to))imp++;if(prime(r.e.from+6))p6++;});
 const pc=(a,b)=>b?Math.round(a/b*100)+"%":"–";
 const sd=(e)=>Math.sqrt(Math.max(0,e*(1-(n?e/n:0)))).toFixed(1);
 $("summary").innerHTML=n?`<div class="stat"><b>${n}</b><span>Lines in table</span><small>${state.srcMode==="chain"?"chain steps (line filter not used)":{all:"all lines",up:"only to a higher number",down:"only to a lower number"}[lf]}</small></div>
${lo0()?"":`<div class="stat"><b>${dp} (${pc(dp,n)})</b><span>Destination is a ${noun()}</span><small>expected by chance ${ep.toFixed(1)} ± ${sd(ep)} (${pc(ep,n)}) · matched on residue mod 30: ${epm.toFixed(1)} (${pc(epm,n)})</small></div>`}
<div class="stat"><b>${dn} (${pc(dn,n)})</b><span>${lo0()?"Destination is a "+noun()+" (exact hit)":nounCap()+" within "+winLabel()+" (incl. destination)"}</span><small>expected by chance ${en.toFixed(1)} ± ${sd(en)} (${pc(en,n)}) · matched on residue mod 30: ${enm.toFixed(1)} (${pc(enm,n)})</small></div>
${mersMode()||state.srcMode!=="primes"?"":`<div class="stat"><b>${imp}</b><span>Landed where a nearby prime is impossible</span><small>${lo0()?"the destination is":"every number in the window is"} divisible by 2, 3 or 5</small></div>
<div class="stat"><b>${p6} (${pc(p6,n)})</b><span>Simple rule: p + 6 is prime</span><small>for the same source primes, as a comparison</small></div>`}`:"";
 const fmt=d=>(d>0?"+":"")+d;
 $("srcTable").querySelector("tbody").innerHTML=rows.map(r=>`<tr data-p="${r.e.from}"${state.selected===r.e.from?' class="sel"':""}><td>${r.nr}</td>${r.e.expName?`<td>${r.e.expName}</td>`:""}<td>${r.e.from}</td><td>${r.e.to}</td><td>${fmt(r.e.to-r.e.from)}</td><td class="${r.destPrime?"yes":"no"}">${r.destPrime?"yes":"no"}</td><td class="${r.around.length?"yes":"no"}">${r.around.length?"yes ("+r.around.join(", ")+")":"no"}</td></tr>`).join("")||`<tr><td colspan="7" class="no">No lines with the current settings.</td></tr>`;
 const hasExp=state.srcMode==="start-all",thr=$("srcTable").querySelector("thead tr");
 if(hasExp!==!!thr.querySelector(".th-exp")){if(hasExp){const th=document.createElement("th");th.className="th-exp";th.textContent="Transformation";thr.insertBefore(th,thr.children[1]);}else thr.querySelector(".th-exp").remove();}
 thr.children[hasExp?2:1].textContent=state.srcMode==="primes"?"Prime":"Source";thr.children[0].textContent=state.srcMode==="chain"?"Step":"Nr";
}
function downloadCSV(){
 const rows=tableRows(),P=state.params;
 const W=win(),hasExp=state.srcMode==="start-all",lines=[["nr",...(hasExp?["transformation"]:[]),"source","destination","difference","destination_hit",`hits_in_window_minus${W.lo}_plus${W.hi}`].join(",")];
 rows.forEach(r=>lines.push([r.nr,...(hasExp?['"'+r.e.expName+'"']:[]),r.e.from,r.e.to,r.e.to-r.e.from,r.destPrime?"yes":"no",r.around.join(" ")].join(",")));
 const text=lines.join("\n")+"\n",filename=`primes_${P.code}_start${P.S}_size${P.C}_${P.dbl?"doublewheel":$("lineFilter").value}.csv`;
 const local=()=>{const blob=new Blob([text],{type:"text/csv"}),a=document.createElement("a");a.href=URL.createObjectURL(blob);a.download=filename;document.body.appendChild(a);a.click();setTimeout(()=>{URL.revokeObjectURL(a.href);a.remove();},500);};
 if(window.claude&&typeof window.claude.use==="function"){
   window.claude.use("downloads").then(d=>{if(!d){local();return;}return d.save({filename,data:text});}).catch(()=>{});
 }else local();
}
function clearSelection(){state.selected=null;Object.values(state.nodes).forEach(g=>g.classList.remove("selected"));applyHighlight();$("details").textContent="Click any number to see its lines.";}
const view={x:0,y:0,w:800,moved:false},MINW=800/40;
let tipPinned=null,tipEdge=null;
const esc=t=>String(t).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;");
function short(v){const t=String(v);return t.length>40?t.slice(0,18)+"…"+t.slice(-18)+` (${t.length} digits)`:t;}
function tipHTML(e){
 const P=state.params,d=e.to-e.from,raw=e.raw,cd=e.lap1??e.to,wrapped=raw!==undefined&&raw!==BigInt(cd);
 const near=state.near.primesAround(e.to);
 let h=`<b>${e.from} → ${e.to}</b> <span class="muted">(${d>0?"+":""}${d}, ${d>0?"higher":"lower"})</span><br>`;
 const rule=e.rule||P.rule;
 if(e.step)h+=`<span class="muted">Chain step ${e.step}:</span> ${e.from} is the source because ${e.step===1?"it is the start number":"step "+(e.step-1)+" landed on it"}.<br>`;
 if(e.expName)h+=`<span class="muted">Transformation:</span> ${String(e.expNr).padStart(2,"0")}. ${esc(e.expName)}<br>`;
 h+=`<span class="muted">Rule:</span> <code>${esc(rule)}</code><br>`;
 {const ex=e.expName?experiments[e.expNr-1]:experiments.find(x=>x[2]===P.code);if(ex&&ex[3])h+=`<span class="muted">From FACTS.md, fact ${ex[3]}</span><br>`;}
 h+=`<span class="muted">With</span> <code>p = ${e.from}, N = ${P.N}${/\bk\b/.test(rule)?", k = "+P.k:""}</code><br>`;
 h+=`<code>${esc(rule)} = ${short(raw)}</code><br>`;
 if(wrapped)h+=`<span class="muted">Wrap onto circle:</span><br><code>${P.S} + ((${short(raw)} − ${P.S}) mod ${P.C}) = ${cd}</code><br>`;
 else h+=`<span class="muted">Already on the circle, no wrap needed.</span><br>`;
 if(e.lap1!==undefined)h+=e.lap1>e.from?`<span class="muted">Already higher, stays in this lap.</span><br>`:`<span class="muted">Continue clockwise into the next lap:</span><br><code>${e.lap1} + ${P.C} = ${e.to}</code><br>`;
 if((e.rule||P.rule)==="p − 1, and which small primes it contains"){const bi=beforeInfo(e.from);if(bi){h+=`<span class="muted">p − 1 = ${bi.f}</span><br>`;
   h+=`<span class="muted">Small primes dividing p − 1:</span> ${bi.small.length?bi.small.join(", "):"none"}<br>`;
   h+=`<span class="muted">So p could not be divisible by them: chance of being prime ×${bi.boost.toFixed(2)} over a random number of this size (≈ ${(100*bi.boost/Math.log(e.from)).toFixed(1)}% instead of ${(100/Math.log(e.from)).toFixed(1)}%).</span><br>`;}}
 h+=`<span class="key-near">${lo0()?"Destination is a "+noun():nounCap()+" within "+winLabel()}:</span> <b>${near.length?"yes ("+near.join(", ")+")":"no"}</b>`;
 return h;
}
function moveTip(ev){const t=$("lineTip");if(t.hidden)return;const box=t.parentElement.getBoundingClientRect();
 let x=ev.clientX-box.left+14,y=ev.clientY-box.top+14;const w=t.offsetWidth,hh=t.offsetHeight;
 if(x+w>box.width-8)x=ev.clientX-box.left-w-14;if(y+hh>box.height-8)y=ev.clientY-box.top-hh-14;
 t.style.left=Math.max(8,x)+"px";t.style.top=Math.max(8,y)+"px";}
function showTip(e,ev){if(tipPinned&&tipPinned!==e)return;if(tipEdge&&tipEdge!==e)tipEdge.element.classList.remove("hover");
 tipEdge=e;e.element.classList.add("hover");const t=$("lineTip");t.innerHTML=tipHTML(e);t.hidden=false;moveTip(ev);}
function hideTip(e){if(e&&tipPinned===e)return;if(e&&tipEdge!==e)return;if(tipEdge)tipEdge.element.classList.remove("hover");tipEdge=null;tipPinned=null;const t=$("lineTip");if(t)t.hidden=true;}
function updateLabels(){
 const M=state.labelMeta;if(!M)return;
 const z=800/view.w,{sp,inside,nodeR,r,cx,cy,baseDr}=M;
 const inset=nodeR+Math.min(3,2/z+nodeR*0.2);
 state.edges.forEach(e=>{if(!e.label)return;const g=e.geo,f=0.42,lx=g.ax+(g.bx-g.ax)*f,ly=g.ay+(g.by-g.ay)*f;e.label.setAttribute("x",lx);e.label.setAttribute("y",ly);e.label.style.fontSize=(12/z)+"px";e.label.style.strokeWidth=(3/z)+"px";});
 state.edges.forEach(({element:l,hit:h,geo:g})=>{const c=[g.ax+g.ux*inset,g.ay+g.uy*inset,g.bx-g.ux*inset,g.by-g.uy*inset];
   for(const t of [l,h]){if(!t)continue;t.setAttribute("x1",c[0]);t.setAttribute("y1",c[1]);t.setAttribute("x2",c[2]);t.setAttribute("y2",c[3]);}});
 if(inside)return;
 const step=[1,2,5,10,20,25,50,100,200,500].find(t=>t*sp*z>=14)||1000,fs=Math.min(9,sp*step*0.55);
 const lr=r+nodeR+Math.min(4,nodeR*0.5+3/z);
 state.labels.forEach(L=>{const on=L.n%step===0;L.el.style.display=on?"":"none";if(!on)return;
   const lx=cx+lr*Math.cos(L.a),ly=cy+lr*Math.sin(L.a);
   L.el.setAttribute("x",lx);L.el.setAttribute("y",ly);L.el.setAttribute("transform",`rotate(${L.deg} ${lx} ${ly})`);L.el.style.fontSize=fs+"px";});
}
function applyView(){
 view.w=Math.min(800,Math.max(MINW,view.w));
 const pad=(800-view.w)*0.25;
 view.x=Math.min(800-view.w+pad,Math.max(-pad,view.x));view.y=Math.min(800-view.w+pad,Math.max(-pad,view.y));
 svg.setAttribute("viewBox",`${view.x} ${view.y} ${view.w} ${view.w}`);
 const z=800/view.w;
 svg.style.touchAction=z>1.01?"none":"pan-y";
 $("zoomLevel").textContent=Math.round(z*100)+"%";
 const a=svg.querySelector("#arrow");if(a){a.setAttribute("markerWidth",5.75/z);a.setAttribute("markerHeight",5.75/z);}
{const an=svg.querySelector("#arrow-near");if(an){an.setAttribute("markerWidth",7/z);an.setAttribute("markerHeight",7/z);}}
 svg.querySelectorAll("#arrow-out,#arrow-in").forEach(m=>{m.setAttribute("markerWidth",10.4/z);m.setAttribute("markerHeight",10.4/z);});
 updateLabels();
}
function toSvg(cxp,cyp){const pt=svg.createSVGPoint();pt.x=cxp;pt.y=cyp;return pt.matrixTransform(svg.getScreenCTM().inverse());}
function zoomAt(px,py,factor){const nw=Math.min(800,Math.max(MINW,view.w/factor)),f=nw/view.w;view.x=px-(px-view.x)*f;view.y=py-(py-view.y)*f;view.w=nw;applyView();}
function zoomCenter(factor){zoomAt(view.x+view.w/2,view.y+view.w/2,factor);}
svg.addEventListener("wheel",e=>{
 if(e.deltaY>0&&view.w>=800)return;
 e.preventDefault();const p=toSvg(e.clientX,e.clientY);zoomAt(p.x,p.y,Math.exp(-e.deltaY*(e.deltaMode===1?0.05:0.0015)));
},{passive:false});
const pointers=new Map();let pinch=null,dragStart=null;
svg.addEventListener("pointerdown",e=>{
 if(tipPinned&&!(e.target.classList&&e.target.classList.contains("edge-hit"))){tipPinned=null;hideTip();}
 if(e.pointerType==="mouse"&&e.button!==0)return;
 pointers.set(e.pointerId,{x:e.clientX,y:e.clientY});
 if(pointers.size===1){view.moved=false;dragStart={x:e.clientX,y:e.clientY};}
 if(pointers.size===2){const[a,b]=[...pointers.values()];pinch={d:Math.hypot(a.x-b.x,a.y-b.y),mx:(a.x+b.x)/2,my:(a.y+b.y)/2};view.moved=true;}
});
svg.addEventListener("pointermove",e=>{
 if(!pointers.has(e.pointerId))return;
 const prev=pointers.get(e.pointerId);pointers.set(e.pointerId,{x:e.clientX,y:e.clientY});
 const k=1/svg.getScreenCTM().a;
 if(pointers.size===1){
   if(!view.moved&&Math.hypot(e.clientX-dragStart.x,e.clientY-dragStart.y)>4){view.moved=true;svg.setPointerCapture(e.pointerId);svg.classList.add("dragging");}
   if(view.moved){view.x-=(e.clientX-prev.x)*k;view.y-=(e.clientY-prev.y)*k;applyView();}
 }else if(pointers.size===2&&pinch){
   const[a,b]=[...pointers.values()],d=Math.hypot(a.x-b.x,a.y-b.y),mx=(a.x+b.x)/2,my=(a.y+b.y)/2;
   view.x-=(mx-pinch.mx)*k;view.y-=(my-pinch.my)*k;
   const p=toSvg(mx,my);if(pinch.d>0)zoomAt(p.x,p.y,d/pinch.d);else applyView();
   pinch={d,mx,my};
 }
});
function endPointer(e){pointers.delete(e.pointerId);if(pointers.size<2)pinch=null;if(pointers.size===1){const[a]=[...pointers.values()];dragStart=a;}if(!pointers.size)svg.classList.remove("dragging");}
["pointerup","pointercancel","pointerleave"].forEach(t=>svg.addEventListener(t,endPointer));
$("zoomIn").addEventListener("click",()=>zoomCenter(1.6));
$("zoomOut").addEventListener("click",()=>zoomCenter(1/1.6));
$("zoomReset").addEventListener("click",()=>{view.x=0;view.y=0;view.w=800;applyView();});
function readStart(){let v=Math.floor(Number($("start").value));if(!Number.isFinite(v)||v<1)v=1;if(v>1000000000)v=1000000000;return v;}
["experiment","limit","parameter","overflow","start"].forEach(id=>$(id).addEventListener("input",render));
$("limit").addEventListener("input",()=>{$("limitNum").value=$("limit").value;});
function readSize(){let v=Math.round(Number($("limitNum").value));if(!Number.isFinite(v))v=100;return Math.min(1000,Math.max(2,v));}
$("limitNum").addEventListener("input",()=>{const v=Math.round(Number($("limitNum").value));if(v>=2&&v<=1000){$("limit").value=v;render();}});
$("limitNum").addEventListener("change",()=>{const v=readSize();$("limitNum").value=v;if(Number($("limit").value)!==v){$("limit").value=v;render();}});
$("start").addEventListener("change",()=>{const v=String(readStart());if($("start").value!==v){$("start").value=v;render();}});
$("showLabels").addEventListener("change",render);
$("doubleWheel").addEventListener("change",render);
$("indicator").addEventListener("change",render);
$("sourceMode").addEventListener("change",render);
$("chainMax").addEventListener("change",render);$("chainStop").addEventListener("change",render);
$("showAll").addEventListener("change",updateVisibility);
$("direction").addEventListener("change",applyHighlight);
$("lineFilter").addEventListener("change",applyHighlight);
$("highlightNear").addEventListener("change",applyHighlight);
["nearMinus","nearPlus"].forEach(id=>$(id).addEventListener("change",()=>{if(!state.circle)return;if(state.srcMode==="chain"&&$("chainStop").value==="miss"){render();return;}computeNear();applyHighlight();if(state.selected!==null)selectNode(state.selected);}));
$("csvBtn").addEventListener("click",downloadCSV);
$("srcTable").addEventListener("click",ev=>{const tr=ev.target.closest("tr[data-p]");if(tr)selectNode(Number(tr.dataset.p));});
$("reset").addEventListener("click",clearSelection);
function computeAtlas(){
 const C=Number($("limit").value),k=Number($("parameter").value),S0=readStart(),ov=$("overflow").value,nw=Number($("atlasWin").value);
 document.getElementById("overflow").value="wrap";
 const wins=[];for(let w=0;w<nw;w++){const S=S0+w*C;if(S+C-1>1000000999)break;const N=S+C-1,ps=primesInRange(S,N),f0=new Uint8Array(C),cls=Array.from({length:30},()=>[0,0]);
   for(let i=0;i<C;i++){const x=S+i;f0[i]=prime(x)?1:0;cls[x%30][0]++;cls[x%30][1]+=f0[i];}wins.push({S,N,ps,f0,cls});}
 const rows=[];const st=$("atlasStatus");st.hidden=false;
 let idx=0;
 function step(){
   const t=performance.now();
   while(idx<experiments.length&&performance.now()-t<120){
     const ex=experiments[idx],code=ex[2];let n=0,hit=0,m=0,cop=0,distinct=0,expD=0;
     for(const w of wins){const {S,N,ps,f0,cls}=w;const seen=new Set();let nn=0;
       for(const p of ps){let y;try{y=transform(p,code,k,N,S,C);}catch(e){y=null;}if(y===null||y===p)continue;
         nn++;seen.add(y);if(y%2&&y%3&&y%5)cop++;hit+=f0[y-S];const c=cls[y%30],own=(p%30===y%30)?1:0;m+=(c[0]-own)>0?(c[1]-own)/(c[0]-own):0;}
       n+=nn;distinct+=seen.size;expD+=C*(1-Math.pow(1-1/C,nn));}
     const sig=(n&&m>0)?(hit-m)/Math.sqrt(m*(1-m/n)||1):0;
     rows.push({nr:idx+1,name:ex[0],fact:ex[3]||"",code,n,sieve:n?(cop/n)/(8/30):null,mixing:n&&expD?distinct/expD:null,hit,m,bits:(n&&hit>0&&m>0)?Math.log2(hit/m):null,sig});
     idx++;
   }
   st.textContent=`Computing… ${idx} of ${experiments.length}`;
   if(idx<experiments.length)setTimeout(step,0);else{st.hidden=true;document.getElementById("overflow").value=ov;drawAtlas(rows,{S:S0,C,k,windows:wins.length});}
 }
 step();
}
function drawAtlas(rows,P){
 const W=800,H=420,ml=50,mr=20,mt=20,mb=40,xmax=3.9,ymax=1.1;
 const X=v=>ml+(W-ml-mr)*Math.min(v,xmax)/xmax,Y=v=>mt+(H-mt-mb)*(1-Math.min(v,ymax)/ymax);
 const cur=$("experiment").value;
 let h=`<svg viewBox="0 0 ${W} ${H}" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Atlas of transformations">`;
 for(const v of [0,1,2,3,3.75])h+=`<line class="grid" x1="${X(v)}" y1="${mt}" x2="${X(v)}" y2="${H-mb}"/><text x="${X(v)}" y="${H-mb+16}" text-anchor="middle">${v}</text>`;
 for(const v of [0,0.25,0.5,0.75,1])h+=`<line class="grid" x1="${ml}" y1="${Y(v)}" x2="${W-mr}" y2="${Y(v)}"/><text x="${ml-6}" y="${Y(v)+4}" text-anchor="end">${v}</text>`;
 h+=`<line class="ax" x1="${ml}" y1="${H-mb}" x2="${W-mr}" y2="${H-mb}"/><line class="ax" x1="${ml}" y1="${mt}" x2="${ml}" y2="${H-mb}"/>`;
 h+=`<text x="${(ml+W-mr)/2}" y="${H-6}" text-anchor="middle">sieve score (1 = random, 3.75 = max for 2·3·5)</text>`;
 h+=`<text transform="translate(14 ${(mt+H-mb)/2}) rotate(-90)" text-anchor="middle">mixing (1 = random mapping)</text>`;
 h+=`<text x="${X(1)+4}" y="${mt+12}">no sieve</text><text x="${ml+4}" y="${mt-6}">${P.windows} circle${P.windows===1?"":"s"} of ${P.C} from ${P.S}; pink = hits differ from the fair expectation by more than 3 sd with mixing > 0.8</text><text x="${X(3.75)-4}" y="${mt+12}" text-anchor="end">sieve limit</text>`;
 const valid=rows.filter(r=>r.sieve!==null&&r.n>=20);
 for(const r of valid){const big=Math.abs(r.sig)>3&&r.mixing>0.8;const cls="pt"+(r.code===cur?" cur":big?" bits":r.n<50?" zero":"");
   const rad=r.code===cur?7:5;
   h+=`<circle class="${cls}" cx="${X(r.sieve)}" cy="${Y(r.mixing)}" r="${rad}" data-code="${r.code}"><title>${r.nr}. ${r.name}${r.fact?" (fact "+r.fact+")":""}\narrows ${r.n}, sieve ${r.sieve.toFixed(2)}, mixing ${r.mixing.toFixed(2)}\nhits ${r.hit}, fair expected ${r.m.toFixed(1)}, bits ${r.bits===null?"–":r.bits.toFixed(2)}, ${r.sig.toFixed(1)} sd</title></circle>`;
   if(r.code===cur||big)h+=`<text class="lbl" x="${X(r.sieve)+8}" y="${Y(r.mixing)+4}">${r.nr}. ${r.name}</text>`;}
 h+=`</svg>`;
 $("atlasPlot").innerHTML=h;
 $("atlasPlot").querySelectorAll("circle.pt").forEach(c=>c.addEventListener("click",()=>{$("experiment").value=c.dataset.code;render();drawAtlas(rows,P);}));
 const tb=$("atlasTable").querySelector("tbody");
 tb.innerHTML=rows.slice().sort((a,b)=>(b.sieve??-1)-(a.sieve??-1)).map(r=>`<tr data-code="${r.code}"${r.code===cur?' class="cur"':""}><td>${r.nr}</td><td>${r.name}</td><td>${r.fact}</td><td>${r.n}</td><td>${r.sieve===null?"–":r.sieve.toFixed(2)}</td><td>${r.mixing===null?"–":r.mixing.toFixed(2)}</td><td>${r.hit}</td><td>${r.m.toFixed(1)}</td><td>${r.bits===null?"–":r.bits.toFixed(2)}</td><td>${r.sig.toFixed(1)}</td></tr>`).join("");
 $("atlasWrap").hidden=false;
 tb.querySelectorAll("tr").forEach(tr=>tr.addEventListener("click",()=>{$("experiment").value=tr.dataset.code;render();drawAtlas(rows,P);}));
}
$("atlasBtn").addEventListener("click",computeAtlas);
function applyDefaults(){$("sourceMode").value="primes";$("indicator").value="prime";$("experiment").value="fib-mod";$("lineFilter").value="up";$("nearMinus").value="2";$("nearPlus").value="2";}
applyDefaults();
render();
window.addEventListener("pageshow",ev=>{if(ev.persisted)return;if($("indicator").value!=="prime"||$("lineFilter").value!=="up"||$("experiment").value!=="fib-mod"||$("nearMinus").value!=="2"||$("nearPlus").value!=="2"){applyDefaults();render();}});
