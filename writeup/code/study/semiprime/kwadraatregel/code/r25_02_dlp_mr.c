/* Ronde 25, idee 2 (kopie van r23_03_resieve.c + process_all2 met snelle Montgomery-Miller-Rabin op de cofactor en compacte lijst van geaccepteerde kandidaten). Origineel: Ronde 23, idee 3: resieving + volledige kandidaatverwerking in C voor de eigen SIQS.
   resieve(): tweede zeefpas die per kandidaatpositie de delende factorbasispriemen registreert (O(som L/p) i.p.v. O(F) per kandidaat).
   process_all(): per kandidaat Q = a x^2 + 2b x + c in 640-bit two's-complement limbs (c = (b^2 - kN)/a, door Python geleverd),
   teken, machten van 2, proefdeling kleine priemen (index < first), resieve-treffers, q's van a; cofactor-classificatie als r22_04
   (0 vol, 1 een grote priem < lp1, 2 twee grote priemen < lp1 via 64-bit rho, -1 onbruikbaar).
   gcc -O2 -shared -fPIC -o code/libr23resieve.so code/r23_03_resieve.c */
#include <stdint.h>
#include <string.h>
typedef uint32_t u32; typedef uint64_t u64; typedef unsigned __int128 u128;
#define NL 20
static u64 mulmod(u64 a,u64 b,u64 m){ return (u64)((u128)a*b%m); }
static u64 powmod(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static int isprime(u64 n){ if(n<2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; } u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  int nb = n < 341550071728321ULL ? 7 : 12;   /* 7 grondtallen volstaan onder 3,4e14 (Jaeschke), 12 onder 2^64 */
  for(int i=0;i<nb;i++){ u64 x=powmod(B[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
#include <time.h>
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
double T_Q=0, T_DIV=0, T_PRIME=0, T_RHO=0; long C_BIG=0, C_PRIME=0, C_RHO=0, C_RHOFAIL=0;
void stats(double *t, long *c){ t[0]=T_Q; t[1]=T_DIV; t[2]=T_PRIME; t[3]=T_RHO; c[0]=C_BIG; c[1]=C_PRIME; c[2]=C_RHO; c[3]=C_RHOFAIL; T_Q=T_DIV=T_PRIME=T_RHO=0; C_BIG=C_PRIME=C_RHO=C_RHOFAIL=0; }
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
/* ---- limbs ---- */
static void add_ip(u32 *r, const u32 *s){ u64 c=0; for(int i=0;i<NL;i++){ u64 t=(u64)r[i]+s[i]+c; r[i]=(u32)t; c=t>>32; } }
static void neg_ip(u32 *r){ u64 c=1; for(int i=0;i<NL;i++){ u64 t=(u64)(u32)(~r[i])+c; r[i]=(u32)t; c=t>>32; } }
static void mul_small(u32 *r, const u32 *s, u32 w){ u64 c=0; for(int i=0;i<NL;i++){ u64 t=(u64)s[i]*w+c; r[i]=(u32)t; c=t>>32; } }
static u32 divrem(u32 *L, int nl, u32 p, int do_div){ u64 rem=0; for(int i=nl-1;i>=0;i--){ u64 cur=(rem<<32)|L[i]; if(do_div) L[i]=(u32)(cur/p); rem=cur%p; } return (u32)rem; }
static int trim(const u32 *L, int nl){ while(nl>0 && L[nl-1]==0) nl--; return nl; }
static int divide_out(u32 *L, int *nl, u32 p){ int cnt=0; while(*nl>0 && divrem(L,*nl,p,0)==0){ divrem(L,*nl,p,1); cnt++; *nl=trim(L,*nl); } return cnt; }
/* ---- resieve ---- */
/* mark: int16 array van lengte L, overal -1 (door de aanroeper eenmalig gevuld); wordt na afloop weer op -1 gezet. */
void resieve(const int32_t *cand, int nc, int16_t *mark, int L, const int32_t *primes, const int32_t *r1, const int32_t *r2,
             int nprimes, int first, int M, int32_t *lists, int32_t *counts, int maxper)
{
  for(int k=0;k<nc;k++){ mark[cand[k]]=(int16_t)k; counts[k]=0; }
  for(int i=first;i<nprimes;i++){
    if(r1[i]<0) continue;
    int32_t p=primes[i];
    int32_t s1=(int32_t)(((int64_t)r1[i]+M)%p), s2=(int32_t)(((int64_t)r2[i]+M)%p);
    for(int32_t j=s1;j<L;j+=p){ int k=mark[j]; if(k>=0 && counts[k]<maxper) lists[k*maxper+counts[k]++]=i; }
    if(s2!=s1) for(int32_t j=s2;j<L;j+=p){ int k=mark[j]; if(k>=0 && counts[k]<maxper) lists[k*maxper+counts[k]++]=i; }
  }
  for(int k=0;k<nc;k++) mark[cand[k]]=-1;
}
/* ---- volledige verwerking ----
   a_l, b2_l, c_l: NL limbs two's complement (a > 0, 2b, c = (b^2 - kN)/a).
   typ[k], f1[k], f2[k]; exps: per kandidaat maxe paren (index, aantal) vanaf exps[k*2*maxe], nexp[k]; index -1 = teken.
   Teruggegeven: aantal kandidaten met typ >= 0. */
int process_all(const int32_t *cand, int nc, int M, const u32 *a_l, const u32 *b2_l, const u32 *c_l,
                const int32_t *primes, const int32_t *r1, int first, const int32_t *lists, const int32_t *counts, int maxper,
                const int32_t *qi, int nq, u64 lp1, u64 lp2, int32_t *typ, u64 *f1, u64 *f2, int32_t *exps, int32_t *nexp, int maxe)
{
  int nacc=0;
  for(int k=0;k<nc;k++){
    int64_t x=(int64_t)cand[k]-M; u32 ax=(u32)(x<0? -x : x);
    u32 t[NL], u[NL]; double tq=now();
    mul_small(t,a_l,ax); mul_small(t,t,ax);
    mul_small(u,b2_l,ax); if(x<0) neg_ip(u);
    add_ip(t,u); add_ip(t,c_l);
    int ne=0; int32_t *E=exps+(size_t)k*2*maxe;
    if(t[NL-1]&0x80000000u){ neg_ip(t); E[2*ne]=-1; E[2*ne+1]=1; ne++; }
    int nl=trim(t,NL); double td=now(); T_Q+=td-tq;
    if(nl==0){ typ[k]=-1; nexp[k]=0; continue; }
    /* machten van 2 */
    { int tz=0; while(nl>0 && (t[0]&1)==0){ /* shift right 1 */ u32 carry=0; for(int i=nl-1;i>=0;i--){ u32 nc_=t[i]&1; t[i]=(t[i]>>1)|(carry<<31); carry=nc_; } tz++; nl=trim(t,nl); }
      if(tz){ E[2*ne]=0; E[2*ne+1]=tz; ne++; } }
    /* kleine priemen: index 1..first-1 met r1 >= 0 */
    for(int i=1;i<first;i++){ if(r1[i]<0) continue; int c=divide_out(t,&nl,(u32)primes[i]); if(c && ne<maxe){ E[2*ne]=i; E[2*ne+1]=c; ne++; } }
    /* resieve-treffers */
    const int32_t *Lk=lists+(size_t)k*maxper;
    for(int h=0;h<counts[k];h++){ int i=Lk[h]; int c=divide_out(t,&nl,(u32)primes[i]); if(c && ne<maxe){ E[2*ne]=i; E[2*ne+1]=c; ne++; } }
    /* q's van a */
    for(int h=0;h<nq;h++){ int i=qi[h]; int c=divide_out(t,&nl,(u32)primes[i]); if(c && ne<maxe){ E[2*ne]=i; E[2*ne+1]=c; ne++; } }
    nexp[k]=ne; double tc=now(); T_DIV+=tc-td;
    if(nl>2){ typ[k]=-1; C_BIG++; continue; }
    u64 c = nl==0? 0 : (nl==1? t[0] : ((u64)t[1]<<32)|t[0]);
    if(c==1){ typ[k]=0; nacc++; continue; }
    if(c<lp1){ typ[k]=1; f1[k]=c; nacc++; continue; }
    if(c>=lp2){ typ[k]=-1; C_BIG++; continue; }
    if(isprime(c)){ typ[k]=-1; C_PRIME++; T_PRIME+=now()-tc; continue; }
    double tr=now(); T_PRIME+=tr-tc; C_RHO++;
    u64 g=rho(c,1,200000); if(!g) g=rho(c,3,200000); T_RHO+=now()-tr; if(!g){ typ[k]=-1; C_RHOFAIL++; continue; }
    u64 h=c/g; if(g<lp1 && h<lp1){ typ[k]=2; f1[k]=g<h?g:h; f2[k]=g<h?h:g; nacc++; } else typ[k]=-1;
  }
  return nacc;
}

/* ---- Ronde 25 idee 2 ---- */
/* Snelle samengesteldheidstoets: Miller-Rabin met één basis (2) in 64-bit Montgomery-vorm; 1 = waarschijnlijk priem (verwerp), 0 = samengesteld. */
double T_MR=0; long C_MR=0;
static int mr_fast(u64 n){
  mont_init(n); u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  u64 m1 = N - R1; u64 x=R1, base=to_mont(2), e=d;
  while(e){ if(e&1) x=mmul(x,base); base=mmul(base,base); e>>=1; }
  if(x==R1||x==m1) return 1;
  for(int r=1;r<s;r++){ x=mmul(x,x); if(x==m1) return 1; }
  return 0;
}
void stats2(double *t, long *c){ t[0]=T_MR; c[0]=C_MR; T_MR=0; C_MR=0; }
int process_all2(const int32_t *cand, int nc, int M, const u32 *a_l, const u32 *b2_l, const u32 *c_l,
                const int32_t *primes, const int32_t *r1, int first, const int32_t *lists, const int32_t *counts, int maxper,
                const int32_t *qi, int nq, u64 lp1, u64 lp2, int32_t *typ, u64 *f1, u64 *f2, int32_t *exps, int32_t *nexp, int maxe,
                int32_t *acc, int mrfast)
{
  int nacc=0;
  for(int k=0;k<nc;k++){
    int64_t x=(int64_t)cand[k]-M; u32 ax=(u32)(x<0? -x : x);
    u32 t[NL], u[NL]; double tq=now();
    mul_small(t,a_l,ax); mul_small(t,t,ax);
    mul_small(u,b2_l,ax); if(x<0) neg_ip(u);
    add_ip(t,u); add_ip(t,c_l);
    int ne=0; int32_t *E=exps+(size_t)k*2*maxe;
    if(t[NL-1]&0x80000000u){ neg_ip(t); E[2*ne]=-1; E[2*ne+1]=1; ne++; }
    int nl=trim(t,NL); double td=now(); T_Q+=td-tq;
    if(nl==0){ typ[k]=-1; nexp[k]=0; continue; }
    { int tz=0; while(nl>0 && (t[0]&1)==0){ u32 carry=0; for(int i=nl-1;i>=0;i--){ u32 nc_=t[i]&1; t[i]=(t[i]>>1)|(carry<<31); carry=nc_; } tz++; nl=trim(t,nl); }
      if(tz){ E[2*ne]=0; E[2*ne+1]=tz; ne++; } }
    for(int i=1;i<first;i++){ if(r1[i]<0) continue; int c=divide_out(t,&nl,(u32)primes[i]); if(c && ne<maxe){ E[2*ne]=i; E[2*ne+1]=c; ne++; } }
    const int32_t *Lk=lists+(size_t)k*maxper;
    for(int h=0;h<counts[k];h++){ int i=Lk[h]; int c=divide_out(t,&nl,(u32)primes[i]); if(c && ne<maxe){ E[2*ne]=i; E[2*ne+1]=c; ne++; } }
    for(int h=0;h<nq;h++){ int i=qi[h]; int c=divide_out(t,&nl,(u32)primes[i]); if(c && ne<maxe){ E[2*ne]=i; E[2*ne+1]=c; ne++; } }
    nexp[k]=ne; double tc=now(); T_DIV+=tc-td;
    if(nl>2){ typ[k]=-1; C_BIG++; continue; }
    u64 c = nl==0? 0 : (nl==1? t[0] : ((u64)t[1]<<32)|t[0]);
    if(c==1){ typ[k]=0; acc[nacc++]=k; continue; }
    if(c<lp1){ typ[k]=1; f1[k]=c; acc[nacc++]=k; continue; }
    if(c>=lp2){ typ[k]=-1; C_BIG++; continue; }
    if(mrfast){ C_MR++; if(mr_fast(c)){ typ[k]=-1; C_PRIME++; T_MR+=now()-tc; T_PRIME+=now()-tc; continue; } T_MR+=now()-tc; }
    else if(isprime(c)){ typ[k]=-1; C_PRIME++; T_PRIME+=now()-tc; continue; }
    double tr=now(); T_PRIME+=tr-tc; C_RHO++;
    u64 g=rho(c,1,200000); if(!g) g=rho(c,3,200000); T_RHO+=now()-tr; if(!g){ typ[k]=-1; C_RHOFAIL++; continue; }
    u64 h=c/g; if(g<lp1 && h<lp1){ typ[k]=2; f1[k]=g<h?g:h; f2[k]=g<h?h:g; acc[nacc++]=k; } else typ[k]=-1;
  }
  return nacc;
}
