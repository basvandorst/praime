/* triple.c: class-resolved connected three-point term in F_q[t], q = 3, and its share of the four-point residual.
   Own code (not fqr.c). Monic f of degree n indexed by the lower n digits (base q); shifts g, g2 of degree < n.
   Bitsets B_g[u] = ind[u + g] (digitwise addition). For every pair (g, g2):
     A3(g,g2) = #{u : u, u+g, u+g2 irreducible},  HL3 = I^3/N^2 S3(g,g2),
     e3(g,g2) = A3/HL3 - 1 - eps(g) - eps(g2) - eps(g2-g)        (connected triple term),
     P4(g,g2) = #{u : u, u+g, u+g2, u+g+g2 irreducible}, HL4 = I^4/N^3 S4(g,g2).
   Per g (all g2 not in {0, g, 2g}):
     nd(g) = sum P4, hl(g) = sum HL4, lin(g) = sum HL4 (2 eps(g) + 2 eps(g2) + eps(g+g2) + eps(g2-g)),
     rho(g) = nd - hl - lin  (fqr.c's row rho, before summing the two associates),
     rho3(g) = sum HL4 [e3(g,g2) + e3(g,g+g2) + e3(g2,g+g2) + e3(g2-g,g2)]  (the four triples of the parallelogram),
     pin(g) = sum_{g2} HL3 e3  (triple pinning: should be ~ 0 for each g).
   Singular series: irreducibles P of degree < n by divisibility masks per degree; degrees >= n in closed form.
   Usage: triple q n out_g.txt out_cells.txt [maxg]  (maxg: only g < maxg get the per-g sums; cells always full). */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef uint32_t u32;
static int q, n; static u64 N, pw[32];
static unsigned char *ind;            /* irreducible indicator of monic degree n */
static int *irrd[32]; static int nirr[32];   /* irreducibles of degree d as digit-index */
static int W;                         /* words per bitset */
static u64 *B;                        /* B + g*W */
static int *addt;                     /* digitwise addition table? too big for n=9: compute on the fly */
static inline u64 padd(u64 a, u64 b){ u64 r=0; for(int k=0;k<n;k++){ int s=(int)(a%q)+(int)(b%q); if(s>=q) s-=q; r+=(u64)s*pw[k]; a/=q; b/=q; } return r; }
static inline u64 psub(u64 a, u64 b){ u64 r=0; for(int k=0;k<n;k++){ int s=(int)(a%q)-(int)(b%q); if(s<0) s+=q; r+=(u64)s*pw[k]; a/=q; b/=q; } return r; }
static int degof(u64 g){ int d=-1; while(g){ d++; g/=q; } return d; }
/* multiply digit arrays */
static void pmul(const int *a,int da,const int *b,int db,int *c){ for(int i=0;i<=da+db;i++) c[i]=0; for(int i=0;i<=da;i++) for(int j=0;j<=db;j++) c[i+j]=(c[i+j]+a[i]*b[j])%q; }
static u64 idx_of(const int *c,int len){ u64 r=0; for(int k=0;k<len;k++) r+=(u64)c[k]*pw[k]; return r; }
static void digits(u64 x,int d,int *o){ for(int k=0;k<d;k++){ o[k]=x%q; x/=q; } }
/* mark all monic multiples of P (deg d) of degree D in comp[] (size q^D, index = lower D digits) */
static void mark_multiples(int pidx,int d,int D,unsigned char *comp){
  int P[32],H[32],C[64]; digits(pidx,d,P); P[d]=1; int m=D-d;
  for(u64 h=0;h<pw[m];h++){ digits(h,m,H); H[m]=1; pmul(P,d,H,m,C); comp[idx_of(C,D)]=1; }
}
/* divisibility masks: for each degree d < n, for each g, bit j set iff P_{d,j} | g */
static int wd[32]; static u64 *msk[32];
static void build_masks(void){
  for(int d=1;d<n;d++){ wd[d]=(nirr[d]+63)/64; msk[d]=calloc(N*wd[d],8);
    int P[32],H[32],C[64];
    for(int j=0;j<nirr[d];j++){ digits(irrd[d][j],d,P); P[d]=1; int m=n-d;   /* multiples of degree < n: cofactor degree <= n-1-d */
      for(u64 h=0;h<pw[m];h++){ digits(h,m,H); pmul(P,d,H,m-1,C); u64 g=idx_of(C,n); msk[d][g*wd[d]+j/64]|=1ull<<(j%64); } } }
}
static double L2[32][3],L3[32][4],L4[32][5]; static double tail2,tail3,tail4;
static long double pi_q(int d){ long double s=0; for(int e=1;e<=d;e++){ if(d%e) continue; int m=d/e,x=m,mu=1; for(int p=2;p*p<=x;p++){ if(x%p) continue; x/=p; if(x%p==0){mu=0;break;} mu=-mu; } if(mu&&x>1) mu=-mu; s+=mu*powl(q,e); } return s/d; }
static void build_logs(void){
  for(int d=1;d<n;d++){ double P=pow(q,d); for(int nu=1;nu<=4;nu++){ double v=nu<P?log1p(-nu/P):-1e300; if(nu<=2) L2[d][nu]=v-2*log1p(-1/P); if(nu<=3) L3[d][nu]=v-3*log1p(-1/P); L4[d][nu]=v-4*log1p(-1/P); } }
  /* tails nu = k: log[(1-k/P)/(1-1/P)^k] = sum_{j>=2} (k - k^j)/(j P^j); the j = 1 terms cancel exactly (no rounding) */
  tail2=tail3=tail4=0; for(int d=n;d<=40;d++){ double P=pow(q,d); double c=(double)pi_q(d); double t[5];
    for(int k=2;k<=4;k++){ double v=0,Pj=P; for(int j=2;j<=6;j++){ Pj*=P; v+=(k-pow(k,j))/(j*Pj); } t[k]=v; }
    tail2+=c*t[2]; tail3+=c*t[3]; tail4+=c*t[4]; }
}
static inline int popw(const u64 *a,int w){ int s=0; for(int i=0;i<w;i++) s+=__builtin_popcountll(a[i]); return s; }
/* S2(g) */
static double logS2(u64 g){ double s=tail2; for(int d=1;d<n;d++){ int c=popw(msk[d]+g*wd[d],wd[d]); s+=c*L2[d][1]+(nirr[d]-c)*L2[d][2]; } return s; }
/* S3 of {0,g,g2}: a=P|g, b=P|g2, c=P|(g-g2) */
static double logS3(u64 g,u64 g2,u64 gm){ double s=tail3; for(int d=1;d<n;d++){ const u64 *A=msk[d]+g*wd[d],*Bm=msk[d]+g2*wd[d],*C=msk[d]+gm*wd[d]; int nab=0,na=0,nb=0,nc=0;
    for(int i=0;i<wd[d];i++){ u64 ab=A[i]&Bm[i]; nab+=__builtin_popcountll(ab); na+=__builtin_popcountll(A[i]&~ab); nb+=__builtin_popcountll(Bm[i]&~ab); nc+=__builtin_popcountll(C[i]&~ab); }
    s+=nab*L3[d][1]+(na+nb+nc)*L3[d][2]+(nirr[d]-nab-na-nb-nc)*L3[d][3]; } return s; }
/* S4 of {0,g,g2,g+g2}: a=P|g, b=P|g2, c=P|(g-g2), e=P|(g+g2); a&b -> 1 residue; a or b alone -> 2; c or e alone -> 3; none -> 4 */
static double logS4(u64 g,u64 g2,u64 gm,u64 gp){ double s=tail4; for(int d=1;d<n;d++){ const u64 *A=msk[d]+g*wd[d],*Bm=msk[d]+g2*wd[d],*C=msk[d]+gm*wd[d],*E=msk[d]+gp*wd[d]; int nab=0,n2=0,n3=0;
    for(int i=0;i<wd[d];i++){ u64 ab=A[i]&Bm[i]; nab+=__builtin_popcountll(ab); n2+=__builtin_popcountll((A[i]|Bm[i])&~ab); n3+=__builtin_popcountll((C[i]|E[i])&~ab); }
    s+=nab*L4[d][1]+n2*L4[d][2]+n3*L4[d][3]+(nirr[d]-nab-n2-n3)*L4[d][4]; } return s; }
static int klin(u64 g){ int dg[32]; digits(g,n,dg); int k=0; for(int c=0;c<q;c++){ int v=0; for(int j=n-1;j>=0;j--) v=(v*c+dg[j])%q; if(v==0) k++; } return k; }
static int cls27(u64 g){ int dg[32]; digits(g,n,dg); int r=0; for(int c=0;c<q;c++){ int v=0; for(int j=n-1;j>=0;j--) v=(v*c+dg[j])%q; r=r*q+v; } return r; }
int main(int argc,char **argv){
  q=atoi(argv[1]); n=atoi(argv[2]); const char *outg=argv[3],*outc=argv[4]; u64 maxg=argc>5?strtoull(argv[5],0,10):0;
  pw[0]=1; for(int k=1;k<32;k++) pw[k]=pw[k-1]*q; N=pw[n];
  /* irreducibles by degree (sieve of multiples) */
  for(int d=1;d<=n;d++){ unsigned char *comp=calloc(pw[d],1); for(int i=1;i<=d/2;i++) for(int j=0;j<nirr[i];j++) mark_multiples(irrd[i][j],i,d,comp);
    if(d<n){ int c=0; for(u64 u=0;u<pw[d];u++) c+=!comp[u]; irrd[d]=malloc(c*sizeof(int)); nirr[d]=0; for(u64 u=0;u<pw[d];u++) if(!comp[u]) irrd[d][nirr[d]++]=(int)u; free(comp); }
    else { ind=comp; for(u64 u=0;u<N;u++) ind[u]=!ind[u]; } }
  u64 I=0; for(u64 u=0;u<N;u++) I+=ind[u];
  fprintf(stderr,"q=%d n=%d N=%llu I=%llu\n",q,n,(unsigned long long)N,(unsigned long long)I);
  build_masks(); build_logs();
  for(int d=1;d<n;d++){ long long tot=0; for(u64 g=0;g<N;g++) tot+=popw(msk[d]+g*wd[d],wd[d]); fprintf(stderr,"deg %d: %d primes, marked multiples %lld (expected %lld)\n",d,nirr[d],tot,(long long)nirr[d]*(long long)pw[n-d]); }
  /* bitsets B_g */
  W=(int)((N+63)/64); B=calloc((size_t)N*W,8);
  for(u64 g=0;g<N;g++){ u64 *b=B+g*W; for(u64 u=0;u<N;u++){ u64 v=padd(u,g); if(ind[v]) b[u/64]|=1ull<<(u%64); } }
  fprintf(stderr,"bitsets done\n");
  double base=(double)I*I/N, c3=(double)I*I*I/((double)N*N), c4=(double)I*I*I*I/((double)N*N*N);
  /* pair level */
  double *S2=malloc(N*8),*eps=malloc(N*8); long double sumE=0;
  for(u64 g=1;g<N;g++){ S2[g]=exp(logS2(g)); u64 tmp[400]; for(int i=0;i<W;i++) tmp[i]=B[i]&B[g*W+i]; int A=popw(tmp,W); eps[g]=A/(base*S2[g])-1; sumE+=A-base*S2[g]; }
  { long double sA=0,sS=0; for(u64 g=1;g<N;g++){ sS+=S2[g]; sA+=(eps[g]+1)*base*S2[g]; } fprintf(stderr,"pair level: sum A = %.1Lf (I(I-1) = %llu), sum S2 = %.4Lf (N-n-q/(q-1) = %.4f), sum E / base = %.5Lf (X31: q/(q-1))\n",sA,(unsigned long long)(I*(I-1)),sS,(double)N-n-(double)q/(q-1),sumE/base); }
  /* cells 27x27 and per-g sums */
  static double cN[729],cA3[729],cH3[729],cHe[729]; static long long cCnt[729];
  int *c27=malloc(N*sizeof(int)),*kl=malloc(N*sizeof(int)); for(u64 g=0;g<N;g++){ c27[g]=cls27(g); kl[g]=klin(g); }
  /* e3 table needed for rho3: store e3 for all pairs (N^2 doubles: n=7 38 MB; n=9 too big -> recompute on the fly) */
  int store=(N<=3000); float *E3=store?malloc((size_t)N*N*4):0;
  FILE *fg=fopen(outg,"w"); fprintf(fg,"# g klin S2 eps nd hl lin rho rho3 pin\n");
  u64 tmp3[400],tmp4[400];
  u64 glim=maxg?maxg:N;
  /* pass 1: e3 for all pairs (cells), store if possible */
  for(u64 g=1;g<N;g++){ for(u64 g2=1;g2<N;g2++){ if(g2==g) continue; u64 gm=psub(g2,g); for(int i=0;i<W;i++) tmp3[i]=B[i]&B[g*W+i]&B[g2*W+i]; int A3=popw(tmp3,W);
      double H3=c3*exp(logS3(g,g2,gm)); double e3=H3>0?A3/H3-1-eps[g]-eps[g2]-eps[gm]:0; if(H3==0&&A3) fprintf(stderr,"S3=0 but A3=%d at g=%llu g2=%llu\n",A3,(unsigned long long)g,(unsigned long long)g2); if(store) E3[g*N+g2]=(float)e3;
      int cell=c27[g]*27+c27[g2]; cCnt[cell]++; cA3[cell]+=A3; cH3[cell]+=H3; cHe[cell]+=H3*e3; cN[cell]+=H3*(1+eps[g]+eps[g2]+eps[gm]); } }
  FILE *fc=fopen(outc,"w"); fprintf(fc,"# cell_g cell_g2 count sumA3 sumHL3 sumHL3_super sumHL3_e3\n");
  for(int c=0;c<729;c++) fprintf(fc,"%d %d %lld %.6f %.6f %.6f %.8f\n",c/27,c%27,cCnt[c],cA3[c],cH3[c],cN[c],cHe[c]); fclose(fc);
  fprintf(stderr,"cells done\n");
  /* pass 2: per g */
  for(u64 g=1;g<glim;g++){ double nd=0,hl=0,lin=0,rho3=0,pin=0; u64 g2g=padd(g,g);
    for(u64 g2=1;g2<N;g2++){ if(g2==g||g2==g2g) continue; u64 gm=psub(g2,g), gp=padd(g,g2);
      for(int i=0;i<W;i++){ tmp3[i]=B[i]&B[g*W+i]&B[g2*W+i]; tmp4[i]=tmp3[i]&B[gp*W+i]; } int P4=popw(tmp4,W);
      double H4=c4*exp(logS4(g,g2,gm,gp)); nd+=P4; hl+=H4; lin+=H4*(2*eps[g]+2*eps[g2]+eps[gp]+eps[gm]);
      double e_a,e_b,e_c,e_d;
      if(store){ e_a=E3[g*N+g2]; e_b=E3[g*N+gp]; e_c=E3[g2*N+gp]; e_d=E3[gm*N+g2]; }
      else { double H; int A3=popw(tmp3,W); H=c3*exp(logS3(g,g2,gm)); e_a=H>0?A3/H-1-eps[g]-eps[g2]-eps[gm]:0;
        /* e3(g,gp): triple {0,g,g+g2}: differences g, gp, gp-g=g2 */
        for(int i=0;i<W;i++) tmp4[i]=B[i]&B[g*W+i]&B[gp*W+i]; H=c3*exp(logS3(g,gp,g2)); e_b=H>0?popw(tmp4,W)/H-1-eps[g]-eps[gp]-eps[g2]:0;
        for(int i=0;i<W;i++) tmp4[i]=B[i]&B[g2*W+i]&B[gp*W+i]; H=c3*exp(logS3(g2,gp,g)); e_c=H>0?popw(tmp4,W)/H-1-eps[g2]-eps[gp]-eps[g]:0;
        for(int i=0;i<W;i++) tmp4[i]=B[i]&B[gm*W+i]&B[g2*W+i]; H=c3*exp(logS3(gm,g2,g)); e_d=H>0?popw(tmp4,W)/H-1-eps[gm]-eps[g2]-eps[g]:0; }
      rho3+=H4*(e_a+e_b+e_c+e_d); pin+=(store?E3[g*N+g2]:e_a)*c3*exp(logS3(g,g2,gm)); }
    fprintf(fg,"%llu %d %.8g %.8g %.1f %.6f %.6f %.6f %.6f %.6f\n",(unsigned long long)g,kl[g],S2[g],eps[g],nd,hl,lin,nd-hl-lin,rho3,pin); }
  fclose(fg); fprintf(stderr,"done\n"); return 0;
}
