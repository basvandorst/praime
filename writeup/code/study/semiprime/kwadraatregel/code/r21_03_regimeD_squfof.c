/* Ronde 21, idee 3: SQUFOF, Pollard p-1, Williams p+1 en Pollard-Brent-rho in regime D (p ~ 1e7, q ~ 1e8, n ~ 1e15), 64-bit, 20 getallen.
   Alle methoden zijn bekende technieken (Shanks 1975, Pollard 1974, Williams 1982, Brent 1980); nieuw is alleen de eerlijke meting in µs op dezelfde getallen.
   gcc -O2 -o code/r21_03_regimeD_squfof code/r21_03_regimeD_squfof.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128; typedef int64_t i64;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static u64 mulmod(u64 a,u64 b,u64 m){ return (u64)((u128)a*b%m); }
static u64 powmod(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static int isprime(u64 n){ if(n<2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; } u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  for(int i=0;i<12;i++){ u64 x=powmod(B[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 nextprime(u64 n){ n|=1; while(!isprime(n)) n+=2; return n; }
static u64 gcd(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
static u64 isqrt(u64 n){ u64 r=(u64)sqrtl((long double)n); while(r*r>n) r--; while((r+1)*(r+1)<=n) r++; return r; }
/* ---- 64-bit Montgomery (voor rho, p-1, p+1) ---- */
static u64 N, Ninv, R1, R2;
static inline u64 mmul(u64 a,u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*Ninv; u128 mN=(u128)m*N; u64 lo=(u64)t; u64 c=(lo+(u64)mN)<lo; u64 r=(u64)(t>>64)+(u64)(mN>>64)+c; return r>=N? r-N : r; }  /* N < 2^63 */
static inline u64 madd(u64 a,u64 b){ u64 s=a+b; if(s>=N||s<a) s-=N; return s; }
static inline u64 msub(u64 a,u64 b){ return a>=b? a-b : a+(N-b); }
static u64 to_mont(u64 x){ return (u64)((((u128)(x%N))<<64)%N); }
static u64 from_mont(u64 x){ return mmul(x,1); }
static void mont_init(u64 n){ N=n; u64 inv=1; for(int i=0;i<7;i++) inv*=2-N*inv; Ninv=(u64)0-inv; R1=((u128)1<<64)%N; R2=(u64)(((u128)R1*R1)%N); }
/* ---- priemen ---- */
static unsigned char *sv; static void zeef(int n){ sv=calloc(n+1,1); for(int i=2;i<=n;i++) sv[i]=1; for(int i=2;(long)i*i<=n;i++) if(sv[i]) for(int j=i*i;j<=n;j+=i) sv[j]=0; }
/* ---- rho (Brent), Montgomery ---- */
static long rho(u64 n, u64 c, long cap, u64 *fac){
  mont_init(n); u64 cm=to_mont(c); u64 y=to_mont(2), x=y, ys=y, q=R1, g=1; long r=1, it=0; const int m=64;
  do{ x=y; for(long i=0;i<r;i++) y=madd(mmul(y,y),cm); long k=0;
    do{ ys=y; long lim=(m<r-k)?m:(r-k); for(long i=0;i<lim;i++){ y=madd(mmul(y,y),cm); q=mmul(q, x>y?x-y:y-x); } it+=lim; g=gcd(from_mont(q),n); k+=m; } while(k<r && g==1);
    r*=2; if(it>cap) return -1; } while(g==1);
  if(g==n){ do{ ys=madd(mmul(ys,ys),cm); g=gcd(from_mont(x>ys?x-ys:ys-x),n); it++; } while(g==1); }
  if(g==n||g==1) return -1; *fac=g; return it;
}
/* ---- SQUFOF (Shanks), vermenigvuldigers, telt iteraties; eenvoudige versie zonder wachtrij ---- */
static const int MULT[]={1,3,5,7,11,15,21,33};
static long squfof_simpel(u64 n, u64 *fac){
  long it=0;
  for(int mi=0;mi<8;mi++){ u64 k=MULT[mi]; u64 kN=k*n; u64 s=isqrt(kN); if(s*s==kN){ u64 g=gcd(s,n); if(g>1&&g<n){*fac=g; return it;} continue; }
    u64 P=s, Q0=1, Q1=kN-s*s; long cap=it+30*isqrt(isqrt(n))+300; long i=0;
    while(it<cap){ i++; it++; u64 b=(s+P)/Q1; u64 Pn=b*Q1-P; u64 Qn=(u64)((i64)Q0 + (i64)b*((i64)P-(i64)Pn)); Q0=Q1; Q1=Qn; P=Pn;
      if(i&1){ u64 r=isqrt(Q1); if(r*r==Q1){ u64 bb=(s-P)/r; u64 P2=bb*r+P; u64 Qa=r; u64 Qb=(kN-P2*P2)/r; if(Qb==0) break;
          while(it<cap){ it++; u64 b2=(s+P2)/Qb; u64 Pn2=b2*Qb-P2; u64 Qn2=(u64)((i64)Qa+(i64)b2*((i64)P2-(i64)Pn2)); if(Pn2==P2) break; Qa=Qb; Qb=Qn2; P2=Pn2; }
          u64 g=gcd(n,P2); if(g>1&&g<n){ *fac=g; return it; } } } } }
  return -1;
}
/* ---- SQUFOF met de wachtrij van Shanks (Gower-Wagstaff 2008): onechte kwadraten (die een triviale factor geven) worden overgeslagen ---- */
static long squfof(u64 n, u64 *fac){
  long it=0;
  for(int mi=0;mi<8;mi++){ u64 k=MULT[mi]; u64 kN=k*n; u64 P0=isqrt(kN); if(P0*P0==kN){ u64 g=gcd(P0,n); if(g>1&&g<n){*fac=g; return it;} continue; }
    u64 L=2*isqrt(2*P0); long B=4*(long)L; u64 Q0=1, Q1=kN-P0*P0, Pprev=P0;
    u64 qq[64], qp[64]; int qn=0;  /* wachtrij: (q, Pprev mod q) */
    long i; int found=0; u64 r=0;
    for(i=1;i<=B;i++){ it++;
      u64 b=(P0+Pprev)/Q1; u64 P=b*Q1-Pprev; u64 Q2=(u64)((i64)Q0+(i64)b*((i64)Pprev-(i64)P));
      if(Q1<=L){ if(!(Q1&1)){ if(qn<64){ qq[qn]=Q1/2; qp[qn]=Pprev%(Q1/2); qn++; } } else if(2*Q1<=L){ if(qn<64){ qq[qn]=Q1; qp[qn]=Pprev%Q1; qn++; } } }
      Q0=Q1; Q1=Q2; Pprev=P;
      if(i&1){ r=isqrt(Q1); if(r*r==Q1){ int improper=0; for(int t=0;t<qn;t++){ if(qq[t]==r && (Pprev%r)==qp[t]){ improper=1; /* verwijder tot en met t */ int m=0; for(int u=t+1;u<qn;u++){ qq[m]=qq[u]; qp[m]=qp[u]; m++; } qn=m; break; } }
          if(r==1) break; /* triviaal: volgende vermenigvuldiger */
          if(!improper){ found=1; break; } } }
    }
    if(!found) continue;
    /* omgekeerde cyclus */
    u64 b=(P0-Pprev)/r; u64 Pp=b*r+Pprev; u64 Qa=r; u64 Qb=(kN-Pp*Pp)/r; if(Qb==0) continue;
    for(long j=0;j<B;j++){ it++; u64 b2=(P0+Pp)/Qb; u64 Pn=b2*Qb-Pp; u64 Qn=(u64)((i64)Qa+(i64)b2*((i64)Pp-(i64)Pn)); if(Pn==Pp){ break; } Qa=Qb; Qb=Qn; Pp=Pn; }
    u64 f=Qb; if(!(f&1)) f/=2; u64 g=gcd(n,f); if(g>1&&g<n){ *fac=g; return it; } g=gcd(n,Pp); if(g>1&&g<n){ *fac=g; return it; }
  }
  return -1;
}
/* ---- Pollard p-1, stage 1 tot B1 (priemmachten), ggd aan het eind; bij ggd = n stapsgewijs terug ---- */
static long pm1(u64 n, u64 B1, u64 *fac){
  mont_init(n); u64 a=to_mont(3); long muls=0;
  for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; /* a = a^pe */ u64 r=a, e=pe; u64 base=a; r=R1; while(e){ if(e&1) r=mmul(r,base); base=mmul(base,base); e>>=1; muls+=2; } a=r; }
  u64 g=gcd(from_mont(msub(a,R1)),n); if(g==1) return -muls-1; /* niets */
  if(g==n){ /* herhaal met ggd per priem */ a=to_mont(3); for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; u64 r=R1, base=a, e=pe; while(e){ if(e&1) r=mmul(r,base); base=mmul(base,base); e>>=1; } a=r; g=gcd(from_mont(msub(a,R1)),n); if(g>1){ if(g<n){*fac=g; return muls;} return -muls-1; } } return -muls-1; }
  *fac=g; return muls;
}
/* ---- Williams p+1: Lucas V_k(A) via ladder (V_{2j}=V_j^2-2, V_{2j+1}=V_j V_{j+1} - A) ---- */
static u64 lucasV(u64 A, u64 k){ /* A in Montgomery-vorm, geeft V_k(A) mod N */
  u64 two=madd(R1,R1); if(k==0) return two; if(k==1) return A;
  u64 v0=A, v1=msub(mmul(A,A),two); int top=63; while(!((k>>top)&1)) top--;
  for(int i=top-1;i>=0;i--){ if((k>>i)&1){ v0=msub(mmul(v0,v1),A); v1=msub(mmul(v1,v1),two); } else { v1=msub(mmul(v0,v1),A); v0=msub(mmul(v0,v0),two); } }
  return v0;
}
static long pp1(u64 n, u64 B1, u64 A0, u64 *fac){
  mont_init(n); u64 A=to_mont(A0); long muls=0; u64 two=madd(R1,R1);
  for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; A=lucasV(A,pe); muls+=2*(64-__builtin_clzll(pe)); }
  u64 g=gcd(from_mont(msub(A,two)),n); if(g>1&&g<n){ *fac=g; return muls; } return -muls-1;
}
/* ---- tijdmeting: herhaal tot >= 20 ms ---- */
#define TIMEIT(expr, tvar) do{ int reps=1; double t0=now(); for(;;){ for(int rr=0;rr<reps;rr++){ expr; } double dt=now()-t0; if(dt>0.02){ tvar=dt/reps; break;} reps*=4; t0=now(); } }while(0)
int main(){
  zeef(200000);
  /* controle Montgomery */
  { mont_init(1000000007ULL*100000007ULL); u64 a=to_mont(123456789), b=to_mont(987654321); u64 c=from_mont(mmul(a,b)); u64 d=mulmod(123456789,987654321,N); if(c!=d){ printf("Montgomery FOUT %llu %llu\n",(unsigned long long)c,(unsigned long long)d); return 1; } }
  printf("# Ronde 21 idee 3: regime D (p ~ 1e7, q ~ 1e8, n ~ 1e15), 20 getallen, 64-bit C; tijd per getal (gemiddeld, herhaald tot >= 20 ms), slaagkans, verwachte tijd met rho als terugval\n");
  printf("# rho: Brent, Montgomery, c = 1 dan 3; SQUFOF: vermenigvuldigers 1,3,5,7,11,15,21,33, met Shanks-wachtrij (B = 4L) en zonder (cap 30 n^(1/4)+300); p-1: stage 1 priemmachten <= B1, grondtal 3; p+1: Lucas-ladder, zaden A = 5, 7, 11\n\n");
  u64 P[20],Q[20],Nn[20];
  for(int j=0;j<20;j++){ P[j]=nextprime((u64)(1e7*(1+0.0137*j+0.00371*j*j))); Q[j]=nextprime((u64)(1e8*(1+0.0731*(j+1)+0.0119*j*j))); Nn[j]=P[j]*Q[j]; }
  double t_rho=0,t_sq=0,t_ss=0; long it_rho=0,it_sq=0,it_ss=0; int ok_rho=0, ok_sq=0, ok_ss=0;
  double t_pm1[3]={0,0,0}; int ok_pm1[3]={0,0,0}; long mu_pm1[3]={0,0,0};
  double t_pp1[3]={0,0,0}; int ok_pp1[3]={0,0,0};
  u64 B1s[3]={1000,10000,100000};
  printf("%-3s %-10s %-10s | %-12s | %-12s | %-13s %-13s %-13s | %-13s %-13s %-13s\n","j","p","q","rho us/it","SQUFOF us/it","p-1 1e3","p-1 1e4","p-1 1e5","p+1 1e3","p+1 1e4","p+1 1e5");
  for(int j=0;j<20;j++){ u64 n=Nn[j], f; double t; long it;
    it=rho(n,1,100000000,&f); if(it<0||(f!=P[j]&&f!=Q[j])) it=rho(n,3,100000000,&f);
    TIMEIT({ long i2=rho(n,1,100000000,&f); if(i2<0) rho(n,3,100000000,&f); }, t); int okr=(f==P[j]||f==Q[j]); if(okr){ ok_rho++; t_rho+=t; it_rho+=it; }
    long is=squfof(n,&f); double ts; TIMEIT(squfof(n,&f), ts); int oks=(is>0&&(f==P[j]||f==Q[j])); if(oks){ ok_sq++; t_sq+=ts; it_sq+=is; }
    { u64 f2; long i3=squfof_simpel(n,&f2); double t3; TIMEIT(squfof_simpel(n,&f2), t3); if(i3>0&&(f2==P[j]||f2==Q[j])){ ok_ss++; t_ss+=t3; it_ss+=i3; } }
    printf("%-3d %-10llu %-10llu | %6.1f %5ld | %6.1f %5ld |", j,(unsigned long long)P[j],(unsigned long long)Q[j], 1e6*t, it, 1e6*ts, is);
    for(int k=0;k<3;k++){ long mu=pm1(n,B1s[k],&f); double tp; TIMEIT(pm1(n,B1s[k],&f), tp); int ok=(mu>0&&(f==P[j]||f==Q[j])); t_pm1[k]+=tp; if(ok){ ok_pm1[k]++; } mu_pm1[k]+= (mu>0?mu:-mu-1);
      printf(" %7.1f %c%4s", 1e6*tp, ok?'+':'-', ok?(f==P[j]?"p":"q"):"  "); }
    printf(" |");
    for(int k=0;k<3;k++){ u64 As[3]={5,7,11}; int ok=0; double tp=0; u64 ff=0; long mu=0;
      for(int a=0;a<3&&!ok;a++){ double t1; mu=pp1(n,B1s[k],As[a],&f); TIMEIT(pp1(n,B1s[k],As[a],&f), t1); tp+=t1; if(mu>0&&(f==P[j]||f==Q[j])){ ok=1; ff=f; } }
      t_pp1[k]+=tp; if(ok) ok_pp1[k]++; printf(" %7.1f %c%4s", 1e6*tp, ok?'+':'-', ok?(ff==P[j]?"p":"q"):"  "); }
    printf("\n"); fflush(stdout);
  }
  printf("\nSamenvatting (20 getallen):\n");
  printf("  rho:    geslaagd %d/20, gemiddeld %.1f us, %.0f iteraties (%.2f sqrt p), %.1f ns/iteratie\n", ok_rho, 1e6*t_rho/ok_rho, (double)it_rho/ok_rho, (double)it_rho/ok_rho/sqrt(1.1e7), 1e9*t_rho/it_rho);
  printf("  SQUFOF (met wachtrij): geslaagd %d/20, gemiddeld %.1f us, %.0f iteraties (%.2f n^(1/4)), %.1f ns/iteratie\n", ok_sq, 1e6*t_sq/ok_sq, (double)it_sq/ok_sq, (double)it_sq/ok_sq/pow(1.2e15,0.25), 1e9*t_sq/it_sq);
  printf("  SQUFOF (zonder wachtrij, ronde 19.4-versie): geslaagd %d/20, gemiddeld %.1f us, %.0f iteraties (%.2f n^(1/4)), %.1f ns/iteratie\n", ok_ss, 1e6*t_ss/ok_ss, (double)it_ss/ok_ss, (double)it_ss/ok_ss/pow(1.2e15,0.25), 1e9*t_ss/it_ss);
  double tr=t_rho/ok_rho;
  for(int k=0;k<3;k++){ double tm=t_pm1[k]/20; double pf=ok_pm1[k]/20.0; printf("  p-1 B1=%-6llu: geslaagd %2d/20 (Dickman-verwachting p: rho(%.2f), q: rho(%.2f)), gemiddeld %.1f us (%ld mulmods), verwacht met rho-terugval %.1f us (rho alleen %.1f)\n", (unsigned long long)B1s[k], ok_pm1[k], log(1.1e7)/log((double)B1s[k]), log(1.5e8)/log((double)B1s[k]), 1e6*tm, mu_pm1[k]/20, 1e6*(tm+(1-pf)*tr), 1e6*tr); }
  for(int k=0;k<3;k++){ double tm=t_pp1[k]/20; double pf=ok_pp1[k]/20.0; printf("  p+1 B1=%-6llu: geslaagd %2d/20 (3 zaden), gemiddeld %.1f us, verwacht met rho-terugval %.1f us\n", (unsigned long long)B1s[k], ok_pp1[k], 1e6*tm, 1e6*(tm+(1-pf)*tr)); }
  printf("  SQUFOF met rho-terugval: %.1f us\n", 1e6*(t_sq/20 + (1-ok_sq/20.0)*tr));
  printf("\nTheorie: rho ~ sqrt(pi p/2) iteraties (Brent-overhead ~2-4x), SQUFOF ~ 1.8 n^(1/4) iteraties (Gower-Wagstaff), p-1 slaagt als p-1 of q-1 B1-glad is (Dickman rho(u)), p+1 idem voor p+1 bij juist Jacobi-symbool (kans 1/2 per zaad).\n");
  return 0;
}
