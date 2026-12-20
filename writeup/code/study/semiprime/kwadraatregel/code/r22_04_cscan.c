/* Ronde 22, idee 4: C-scan voor SIQS-kandidaten. Python berekent Q = ((ax+b)^2 - kN)/a als bignum en geeft de 32-bit limbs door;
   C deelt de treffer-priemen (en de q's van a) uit met korte deling, classificeert de cofactor (vol / een grote priem / twee grote priemen via
   64-bit Montgomery-rho / onbruikbaar). gcc -O2 -shared -fPIC -o code/libr22scan.so code/r22_04_cscan.c */
#include <stdint.h>
#include <string.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 mulmod(u64 a,u64 b,u64 m){ return (u64)((u128)a*b%m); }
static u64 powmod(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static int isprime(u64 n){ if(n<2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; } u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  for(int i=0;i<12;i++){ u64 x=powmod(B[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 gcd(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
static u64 N, Ninv, R1;
static inline u64 mmul(u64 a,u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*Ninv; u128 mN=(u128)m*N; u64 lo=(u64)t; u64 c=(lo+(u64)mN)<lo; u64 r=(u64)(t>>64)+(u64)(mN>>64)+c; return r>=N? r-N : r; }
static inline u64 madd(u64 a,u64 b){ u64 s=a+b; if(s>=N||s<a) s-=N; return s; }
static u64 to_mont(u64 x){ return (u64)((((u128)(x%N))<<64)%N); }
static u64 from_mont(u64 x){ return mmul(x,1); }
static void mont_init(u64 n){ N=n; u64 inv=1; for(int i=0;i<7;i++) inv*=2-N*inv; Ninv=(u64)0-inv; R1=((u128)1<<64)%N; }
static u64 rho(u64 n, u64 c, long cap){
  mont_init(n); u64 cm=to_mont(c); u64 y=to_mont(2), x=y, ys=y, q=R1, g=1; long r=1, it=0; const int m=64;
  do{ x=y; for(long i=0;i<r;i++) y=madd(mmul(y,y),cm); long k=0;
    do{ ys=y; long lim=(m<r-k)?m:(r-k); for(long i=0;i<lim;i++){ y=madd(mmul(y,y),cm); q=mmul(q, x>y?x-y:y-x); } it+=lim; g=gcd(from_mont(q),n); k+=m; } while(k<r && g==1);
    r*=2; if(it>cap) return 0; } while(g==1);
  if(g==n){ do{ ys=madd(mmul(ys,ys),cm); g=gcd(from_mont(x>ys?x-ys:ys-x),n); it++; } while(g==1); }
  if(g==n||g==1) return 0; return g;
}
/* korte deling: L (little-endian limbs, nl) door p; geeft rest, en schrijft quotient in L als do_div */
static uint32_t divrem(uint32_t *L, int nl, uint32_t p, int do_div){
  u64 rem=0;
  for(int i=nl-1;i>=0;i--){ u64 cur=(rem<<32)|L[i]; if(do_div) L[i]=(uint32_t)(cur/p); rem=cur%p; }
  return (uint32_t)rem;
}
/* process: deelt primes[idx[k]] uit (k < nidx); exps_out: paren (idx, count), geeft aantal paren terug via *nexp.
   Classificatie in cof[0]: 0 = vol (cofactor 1), 1 = een grote priem < lp1 (cof[1]), 2 = twee grote priemen < lp1 (cof[1], cof[2]),
   -1 = onbruikbaar. lp1 = grens enkelvoudige grote priem, lp2 = bovengrens van de cofactor die nog bekeken wordt. */
int process(uint32_t *L, int nl, const int32_t *primes, const int32_t *idx, int nidx, int32_t *exps_out, int *nexp, u64 lp1, u64 lp2, u64 *cof){
  int ne=0;
  while(nl>0 && L[nl-1]==0) nl--;
  for(int k=0;k<nidx;k++){ uint32_t p=(uint32_t)primes[idx[k]]; int cnt=0;
    while(nl>0 && divrem(L,nl,p,0)==0){ divrem(L,nl,p,1); cnt++; while(nl>0 && L[nl-1]==0) nl--; }
    if(cnt){ exps_out[2*ne]=idx[k]; exps_out[2*ne+1]=cnt; ne++; } }
  *nexp=ne;
  if(nl>2){ cof[0]=-1; return nl; }
  u64 c = nl==0? 0 : (nl==1? L[0] : ((u64)L[1]<<32)|L[0]);
  if(c==1){ cof[0]=0; return nl; }
  if(c<lp1){ cof[0]=1; cof[1]=c; return nl; }
  if(c>=lp2){ cof[0]=-1; return nl; }
  if(isprime(c)){ cof[0]=-1; return nl; }   /* priem boven lp1: onbruikbaar */
  u64 g=rho(c,1,200000); if(!g) g=rho(c,3,200000); if(!g){ cof[0]=-1; return nl; }
  u64 h=c/g; if(g<lp1 && h<lp1){ cof[0]=2; cof[1]=g<h?g:h; cof[2]=g<h?h:g; return nl; }
  cof[0]=-1; return nl;
}
