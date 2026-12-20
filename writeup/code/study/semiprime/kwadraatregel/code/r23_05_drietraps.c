/* Ronde 23, idee 5: drietraps-portefeuille in regime D (p ~ 1e7..2.6e7, q ~ 10 p) en regime B (q/p = 100 en 1e4), 64-bit Montgomery.
   Trappen: p-1 (stage 1, B1), p+1 (Williams, Lucas-ladder, B1), ECM (Montgomery/Suyama, stage 1 + stage 2 met B2 = 50 B1, 1-2 krommen),
   terugval: twee verweven rho-ketens (22.5). Per getal worden alle trappen apart gemeten (tijd, slaagt ja/nee); daarna wordt voor elke
   deelverzameling en volgorde de verwachte tijd tot de eerste treffer berekend (empirisch over de getallen) en vergeleken met Dickman.
   Bekende methoden (Pollard 1974, Williams 1982, Lenstra 1987, Brent 1980); nieuw is de meting van de optimale volgorde.
   gcc -O2 -o code/r23_05_drietraps code/r23_05_drietraps.c -lm */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
typedef uint64_t u64; typedef unsigned __int128 u128;
static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static u64 mulmod(u64 a,u64 b,u64 m){ return (u64)((u128)a*b%m); }
static u64 powmod(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static int isprime(u64 n){ if(n<2) return 0; static const u64 B[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%B[i]==0) return n==B[i]; } u64 d=n-1; int s=0; while(!(d&1)){ d>>=1; s++; }
  for(int i=0;i<12;i++){ u64 x=powmod(B[i],d,n); if(x==1||x==n-1) continue; int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} } if(!ok) return 0; } return 1; }
static u64 nextprime(u64 n){ n|=1; while(!isprime(n)) n+=2; return n; }
static u64 gcd(u64 a,u64 b){ while(b){ u64 t=a%b; a=b; b=t; } return a; }
static u64 N, Ninv, R1;
static inline u64 mmul(u64 a,u64 b){ u128 t=(u128)a*b; u64 m=(u64)t*Ninv; u128 mN=(u128)m*N; u64 lo=(u64)t; u64 c=(lo+(u64)mN)<lo; u64 r=(u64)(t>>64)+(u64)(mN>>64)+c; return r>=N? r-N : r; }
static inline u64 madd(u64 a,u64 b){ u64 s=a+b; if(s>=N||s<a) s-=N; return s; }
static inline u64 msub(u64 a,u64 b){ return a>=b? a-b : a+(N-b); }
static u64 to_mont(u64 x){ return (u64)((((u128)(x%N))<<64)%N); }
static u64 from_mont(u64 x){ return mmul(x,1); }
static void mont_init(u64 n){ N=n; u64 inv=1; for(int i=0;i<7;i++) inv*=2-N*inv; Ninv=(u64)0-inv; R1=((u128)1<<64)%N; }
static unsigned char *sv; static void zeef(int n){ sv=calloc(n+1,1); for(int i=2;i<=n;i++) sv[i]=1; for(int i=2;(long)i*i<=n;i++) if(sv[i]) for(int j=i*i;j<=n;j+=i) sv[j]=0; }
static u64 rng_s=0x9E3779B97F4A7C15ULL; static u64 rnd(){ rng_s^=rng_s<<13; rng_s^=rng_s>>7; rng_s^=rng_s<<17; return rng_s; }
/* ---- rho: twee verweven ketens (22.5) ---- */
static long rho2(u64 n, u64 *fac){
  mont_init(n); u64 c1=to_mont(1), c2=to_mont(3); const int m=128;
  u64 y1=to_mont(2), y2=to_mont(5), x1=y1, x2=y2, q1=R1, q2=R1, ys1=y1, ys2=y2; long r=1, it=0;
  for(;;){ x1=y1; x2=y2;
    for(long i=0;i<r;i++){ y1=madd(mmul(y1,y1),c1); y2=madd(mmul(y2,y2),c2); }
    long k=0;
    while(k<r){ ys1=y1; ys2=y2; long lim=(m<r-k)?m:(r-k);
      for(long i=0;i<lim;i++){ y1=madd(mmul(y1,y1),c1); y2=madd(mmul(y2,y2),c2); q1=mmul(q1, x1>y1?x1-y1:y1-x1); q2=mmul(q2, x2>y2?x2-y2:y2-x2); }
      it+=lim; k+=m;
      u64 g1=gcd(from_mont(q1),n), g2=gcd(from_mont(q2),n);
      if(g1>1&&g1<n){ *fac=g1; return it; } if(g2>1&&g2<n){ *fac=g2; return it; }
      if(g1==n){ u64 g=1; do{ ys1=madd(mmul(ys1,ys1),c1); g=gcd(from_mont(x1>ys1?x1-ys1:ys1-x1),n); it++; } while(g==1); if(g<n){ *fac=g; return it; } q1=R1; }
      if(g2==n){ u64 g=1; do{ ys2=madd(mmul(ys2,ys2),c2); g=gcd(from_mont(x2>ys2?x2-ys2:ys2-x2),n); it++; } while(g==1); if(g<n){ *fac=g; return it; } q2=R1; }
    }
    r*=2; if(it>4000000000L) return -1; }
}
/* ---- p-1 stage 1 ---- */
static int pm1(u64 n, u64 B1, u64 *fac){
  mont_init(n); u64 a=to_mont(3);
  for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; u64 r=R1, base=a, e=pe; while(e){ if(e&1) r=mmul(r,base); base=mmul(base,base); e>>=1; } a=r; }
  u64 g=gcd(from_mont(msub(a,R1)),n); if(g>1&&g<n){ *fac=g; return 1; } return 0;
}
/* ---- p+1 (Williams): Lucas V_k(P), V_0 = 2, V_1 = P; ladder: (V_k, V_{k+1}) -> V_{2k} = V_k^2 - 2, V_{2k+1} = V_k V_{k+1} - P ---- */
static void lucas_mul(u64 *V, u64 P, u64 e){
  /* V = V_e(P) uit V = V_1 = P: ladder over de bits van e */
  u64 two=to_mont(2); u64 v0=*V, v1=msub(mmul(*V,*V),two);   /* (V_1, V_2) */
  int top=63; while(!((e>>top)&1)) top--;
  for(int i=top-1;i>=0;i--){
    if((e>>i)&1){ v0=msub(mmul(v0,v1),P); v1=msub(mmul(v1,v1),two); }
    else { v1=msub(mmul(v0,v1),P); v0=msub(mmul(v0,v0),two); }
  }
  *V=v0;
}
static int pp1(u64 n, u64 B1, u64 *fac, u64 seed){
  mont_init(n); u64 P=to_mont(seed); u64 V=P; u64 two=to_mont(2);
  for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; /* V <- V_pe(V) met P-waarde = huidige V */
    u64 Pcur=V; lucas_mul(&V,Pcur,pe); }
  u64 g=gcd(from_mont(msub(V,two)),n); if(g>1&&g<n){ *fac=g; return 1; } return 0;
}
/* ---- ECM 64-bit (Montgomery-kromme, Suyama), stage 1 + standaard stage 2 ---- */
static u64 A24n, A24d;
static void xdbl(u64 x, u64 z, u64 *x2, u64 *z2){
  u64 s=madd(x,z), d=msub(x,z); u64 s2=mmul(s,s), d2=mmul(d,d); u64 t=msub(s2,d2);
  *x2=mmul(mmul(A24d,s2),d2); *z2=mmul(t, madd(mmul(A24d,d2), mmul(A24n,t)));
}
static void xadd(u64 x1,u64 z1,u64 x2,u64 z2,u64 xd,u64 zd,u64 *x3,u64 *z3){
  u64 u=mmul(msub(x1,z1),madd(x2,z2)), v=mmul(madd(x1,z1),msub(x2,z2)); u64 s=madd(u,v), d=msub(u,v);
  *x3=mmul(zd,mmul(s,s)); *z3=mmul(xd,mmul(d,d));
}
static void ladder(u64 x,u64 z,u64 k,u64 *xo,u64 *zo){
  if(k==1){ *xo=x; *zo=z; return; }
  u64 x1=x,z1=z,x2,z2; xdbl(x,z,&x2,&z2); int top=63; while(!((k>>top)&1)) top--;
  for(int i=top-1;i>=0;i--){ if((k>>i)&1){ xadd(x1,z1,x2,z2,x,z,&x1,&z1); xdbl(x2,z2,&x2,&z2); } else { xadd(x1,z1,x2,z2,x,z,&x2,&z2); xdbl(x1,z1,&x1,&z1); } }
  *xo=x1; *zo=z1;
}
static int ecm_curve(u64 n, u64 B1, u64 B2, u64 *fac, int D, u64 sigma){
  u64 s=to_mont(sigma);
  u64 u=msub(mmul(s,s),to_mont(5)), v=mmul(to_mont(4),s);
  u64 x=mmul(mmul(u,u),u), z=mmul(mmul(v,v),v);
  u64 vmu=msub(v,u), t=mmul(mmul(vmu,vmu),vmu); A24n=mmul(t, madd(mmul(to_mont(3),u),v)); A24d=mmul(to_mont(16), mmul(mmul(mmul(u,u),u),v));
  for(u64 l=2;l<=B1;l++){ if(!sv[l]) continue; u64 pe=l; while(pe*l<=B1) pe*=l; ladder(x,z,pe,&x,&z); }
  u64 g=gcd(from_mont(z),n); if(g==n) return -1; if(g>1){ *fac=g; return 1; }
  static u64 bx[256], bz[256]; static int bj[256]; int nb=0;
  for(int j=1;j<D;j+=2){ int jj=j, dd=D; while(dd){ int tt=jj%dd; jj=dd; dd=tt; } if(jj==1){ ladder(x,z,j,&bx[nb],&bz[nb]); bj[nb]=j; nb++; } }
  u64 xD,zD; ladder(x,z,D,&xD,&zD);
  u64 k0=B1/D; if(k0<2) k0=2;
  u64 xk,zk,xkm,zkm; ladder(x,z,(k0-1)*D,&xkm,&zkm); ladder(x,z,k0*D,&xk,&zk);
  u64 acc=R1;
  for(u64 k=k0; k*D<=B2+D; k++){
    for(int i=0;i<nb;i++){ u64 a=k*D+bj[i], b=k*D-bj[i]; if((a<=B2 && a>B1 && sv[a]) || (b<=B2 && b>B1 && sv[b])) acc=mmul(acc, msub(mmul(xk,bz[i]), mmul(bx[i],zk))); }
    u64 xn,zn; xadd(xk,zk,xD,zD,xkm,zkm,&xn,&zn); xkm=xk; zkm=zk; xk=xn; zk=zn;
  }
  g=gcd(from_mont(acc),n); if(g==n) return -1; if(g>1){ *fac=g; return 1; } return 0;
}
static int ecm(u64 n, u64 B1, int curves, u64 *fac, u64 seed){
  mont_init(n); for(int c=0;c<curves;c++){ int r=ecm_curve(n,B1,50*B1,fac,210,6+(seed*7919+c*104729)%4000000000ULL); if(r==1) return 1; } return 0;
}
/* Dickman */
#define DH 0.001
static double *drho; static int dn;
static void dickman_init(double umax){ dn=(int)(umax/DH)+2; drho=malloc(sizeof(double)*dn); for(int i=0;i<dn;i++){ double u=i*DH; if(u<=1) drho[i]=1; else if(u<=2) drho[i]=1-log(u); else { int i0=i-(int)(1/DH); double s=0; for(int j=i0;j<i;j++) s+=0.5*(drho[j]+drho[j+1])*DH; drho[i]=s/u; } } }
static double dickman(double u){ if(u<=1) return 1; int i=(int)(u/DH); if(i>=dn-1) return 0; return drho[i]; }
/* ---- trappen ---- */
#define K 200
#define NST 13
static const char *stname[NST]={"p-1 B1=300","p-1 B1=700","p-1 B1=1500","p+1 B1=300","p+1 B1=700","p+1 B1=1500","ECM B1=50 1k","ECM B1=100 1k","ECM B1=300 1k","ECM B1=50 2k","ECM B1=100 2k","ECM B1=300 2k","rho (2 ketens)"};
static int stfam[NST]={0,0,0,1,1,1,2,2,2,2,2,2,3};   /* familie: hooguit een per familie in een portefeuille */
static double tm[K][NST]; static int ok[K][NST];
static u64 P[K], Qv[K], Nn[K];
static void run_stage(int s, int i){
  u64 fac=0; int r=0; double best=1e9;
  for(int rep=0;rep<2;rep++){ fac=0; double t0=now();
    switch(stfam[s]){
      case 0: r=pm1(Nn[i], s==0?300:(s==1?700:1500), &fac); break;
      case 1: r=pp1(Nn[i], s==3?300:(s==4?700:1500), &fac, 7+i); break;
      case 2: { int b=(s-6)%3; int c=(s-6)/3+1; r=ecm(Nn[i], b==0?50:(b==1?100:300), c, &fac, 11+i); break; }
      case 3: r= rho2(Nn[i], &fac)>0; break; }
    double t=now()-t0; if(t<best) best=t; }
  tm[i][s]=best; ok[i][s]= r && (fac==P[i]||fac==Qv[i]);
}
/* verwachte tijd van een volgorde (lijst van trappen, rho impliciet als laatste) */
static double expected(const int *seq, int len){
  double tot=0;
  for(int i=0;i<K;i++){ double t=0; int done=0;
    for(int k=0;k<len && !done;k++){ t+=tm[i][seq[k]]; if(ok[i][seq[k]]) done=1; }
    if(!done) t+=tm[i][12];
    tot+=t; }
  return tot/K;
}
int main(){
  zeef(200000); dickman_init(16);
  double ratios[3]={10,100,10000}; const char *rn[3]={"regime D (q/p = 10)","regime B (q/p = 100)","regime B (q/p = 1e4)"};
  printf("# Ronde 23 idee 5: drietraps-portefeuille; %d getallen per regime, p priem in [1e7, 2.6e7], q = nextprime(r p (1+jitter)); 64-bit Montgomery, 1 kern naast de nice-10 RSA-100-run\n", K);
  printf("# elke trap apart gemeten (beste van 2), daarna verwachte tijd per volgorde = gemiddelde over de getallen van de cumulatieve tijd tot de eerste treffer, rho (twee verweven ketens) altijd als laatste\n");
  for(int reg=0;reg<3;reg++){
    rng_s=0x9E3779B97F4A7C15ULL+reg;
    for(int i=0;i<K;i++){ u64 p=nextprime(10000000ULL + rnd()%16000000ULL); double jit=1+0.3*(double)(rnd()%1000)/1000.0; u64 q=nextprime((u64)(ratios[reg]*p*jit)); P[i]=p; Qv[i]=q; Nn[i]=p*q; }
    printf("\n=== %s: n van %.2e tot %.2e\n", rn[reg], (double)Nn[0], (double)Nn[K-1]);
    for(int s=0;s<NST;s++) for(int i=0;i<K;i++) run_stage(s,i);
    printf("%-16s %8s %8s %10s %10s\n","trap","ok/200","us gem.","P gemeten","P Dickman");
    for(int s=0;s<NST;s++){ int c=0; double t=0, pd=0;
      for(int i=0;i<K;i++){ c+=ok[i][s]; t+=tm[i][s];
        u64 B1 = stfam[s]<=1 ? ((s%3)==0?300:((s%3)==1?700:1500)) : (stfam[s]==2 ? (((s-6)%3)==0?50:(((s-6)%3)==1?100:300)) : 0);
        if(stfam[s]<=1){ double up=log((double)P[i])/log((double)B1), uq=log((double)Qv[i])/log((double)B1); pd+=1-(1-dickman(up))*(1-dickman(uq)); }
        else if(stfam[s]==2){ int cv=(s-6)/3+1; double B2=50.0*B1; /* grove schatting: orde ~ p/12 glad tot B1 met een priem tot B2: rho(u1) + (rho(u2)-rho(u1)) */
          double u1=log((double)P[i]/12)/log((double)B1), u2=log((double)P[i]/12)/log(B2); double pc=dickman(u2); double pq=dickman(log((double)Qv[i]/12)/log(B2)); double one=1-(1-pc)*(1-pq); pd+=1-pow(1-one,cv); }
        else pd+=1; }
      printf("%-16s %5d/200 %8.2f %10.3f %10.3f\n", stname[s], c, 1e6*t/K, (double)c/K, pd/K); }
    /* alle portefeuilles: kies per familie 0 of 1 trap, alle volgordes */
    double best=1e9; int bseq[3], blen=0; double rho_only=expected(NULL,0);
    double bestlen[4]={rho_only,1e9,1e9,1e9}; int bl1[1],bl2[2],bl3[3];
    int fams[3][6]={{0,1,2,-1,-1,-1},{3,4,5,-1,-1,-1},{6,7,8,9,10,11}};
    int cnt[3]={3,3,6};
    for(int a=-1;a<cnt[0];a++) for(int b=-1;b<cnt[1];b++) for(int c=-1;c<cnt[2];c++){
      int chosen[3]; int len=0; if(a>=0) chosen[len++]=fams[0][a]; if(b>=0) chosen[len++]=fams[1][b]; if(c>=0) chosen[len++]=fams[2][c];
      if(len==0) continue;
      /* permutaties */
      int perm[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}}; int np = len==1?1:(len==2?2:6);
      for(int pi=0;pi<np;pi++){ int seq[3]; int okp=1; for(int k=0;k<len;k++){ int idx=perm[pi][k]; if(idx>=len){ okp=0; break; } seq[k]=chosen[idx]; } if(!okp) continue;
        /* bij len==2 alleen de twee echte permutaties */
        if(len==2 && pi>=2) break;
        double e=expected(seq,len);
        if(e<best){ best=e; blen=len; memcpy(bseq,seq,sizeof(int)*len); }
        if(e<bestlen[len]){ bestlen[len]=e; if(len==1) bl1[0]=seq[0]; if(len==2){bl2[0]=seq[0];bl2[1]=seq[1];} if(len==3){bl3[0]=seq[0];bl3[1]=seq[1];bl3[2]=seq[2];} }
      }
    }
    printf("rho alleen: %.2f us\n", 1e6*rho_only);
    printf("beste 1 trap + rho: %s -> %.2f us (factor %.2f)\n", stname[bl1[0]], 1e6*bestlen[1], rho_only/bestlen[1]);
    printf("beste 2 trappen + rho: %s, %s -> %.2f us (factor %.2f)\n", stname[bl2[0]], stname[bl2[1]], 1e6*bestlen[2], rho_only/bestlen[2]);
    printf("beste 3 trappen + rho: %s, %s, %s -> %.2f us (factor %.2f)\n", stname[bl3[0]], stname[bl3[1]], stname[bl3[2]], 1e6*bestlen[3], rho_only/bestlen[3]);
    printf("OPTIMUM: "); for(int k=0;k<blen;k++) printf("%s%s", stname[bseq[k]], k<blen-1?" -> ":""); printf(" -> rho: %.2f us (factor %.2f t.o.v. rho alleen)\n", 1e6*best, rho_only/best);
    /* referentie 22.5: p-1 (700) -> rho */
    int s22[1]={1}; printf("referentie 22.5 (p-1 B1=700 -> rho): %.2f us\n", 1e6*expected(s22,1));
    /* overlap: hoeveel getallen worden door meer dan een trap gevonden */
    int both=0, any=0; for(int i=0;i<K;i++){ int c=ok[i][1]+ok[i][4]+ok[i][7]; if(c>=2) both++; if(c>=1) any++; }
    printf("overlap: p-1(700), p+1(700), ECM(100,1k): minstens een slaagt bij %d/200, twee of meer bij %d/200\n", any, both);
  }
  return 0;
}
