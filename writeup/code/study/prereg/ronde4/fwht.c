#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef uint64_t u64;
typedef int32_t i32;

static u64 *irrlist[33]; static u64 nirr[33];
static int degree(u64 a){ return a? 63-__builtin_clzll(a) : -1; }
static int divides(u64 g, u64 f){ int dg=degree(g); while(f&&degree(f)>=dg) f^=g<<(degree(f)-dg); return f==0; }
static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d; irrlist[d]=malloc(cap*sizeof(u64)); nirr[d]=0;
    for(u64 low=0; low<cap; low++){ u64 f=(1ull<<d)|low; int ok=1;
      for(int e=1;e<=d/2&&ok;e++) for(u64 i=0;i<nirr[e];i++) if(divides(irrlist[e][i],f)){ok=0;break;}
      if(ok) irrlist[d][nirr[d]++]=f; } }
}

static i32 *F; static u64 N;

static void sieve_into(int n){
  u64 mask=(1ull<<n)-1;
  for(u64 i=0;i<N;i++) F[i]=1;
  for(int d=1; d<=n/2; d++){
    int k=n-d;
    for(u64 a=0;a<nirr[d];a++){
      u64 gb=irrlist[d][a]; u64 idx=(gb<<k)&mask; u64 cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){ F[idx]=0; if(s+1<cnt){ int i=__builtin_ctzll(s+1); idx^=(gb<<i)&mask; } }
    }
  }
}

static void fwht(void){
  for(u64 len=1; len<N; len<<=1)
    for(u64 i=0;i<N;i+=len<<1)
      for(u64 j=i;j<i+len;j++){ i32 x=F[j], y=F[j+len]; F[j]=x+y; F[j+len]=x-y; }
}

static u64 basis[64]; static int nb=0;
static void add_basis(u64 v){
  for(int i=63;i>=0;i--){ if(!((v>>i)&1)) continue; if(basis[i]){ v^=basis[i]; } else { basis[i]=v; nb++; return; } }
}
static int in_span(u64 v){
  for(int i=63;i>=0;i--){ if(!((v>>i)&1)) continue; if(!basis[i]) return 0; v^=basis[i]; }
  return v==0;
}

static void nullspace_of(u64 P, int n, u64 *out, int *nout){
  int d=degree(P), rows=n-d; u64 mask=(1ull<<n)-1;
  u64 R[64]; int nr=0;
  for(int j=0;j<rows;j++) R[nr++]=(P<<j)&mask;
  int pivrow[64]; for(int i=0;i<64;i++) pivrow[i]=-1;
  int used=0;
  for(int c=n-1;c>=0;c--){
    int sel=-1;
    for(int r=used;r<nr;r++) if((R[r]>>c)&1){ sel=r; break; }
    if(sel<0) continue;
    u64 t=R[sel]; R[sel]=R[used]; R[used]=t;
    for(int r=0;r<nr;r++) if(r!=used && ((R[r]>>c)&1)) R[r]^=R[used];
    pivrow[c]=used; used++;
  }
  *nout=0;
  for(int c=0;c<n;c++){
    if(pivrow[c]>=0) continue;
    u64 a=1ull<<c;
    for(int p=0;p<n;p++) if(pivrow[p]>=0 && ((R[pivrow[p]]>>c)&1)) a|=1ull<<p;
    for(int j=0;j<rows;j++){ u64 row=(P<<j)&mask; if(__builtin_parityll(row&a)){ fprintf(stderr,"nullspace check failed\n"); exit(1);} }
    out[(*nout)++]=a;
  }
}

int main(int argc, char**argv){
  int n=atoi(argv[1]); int D=argc>2?atoi(argv[2]):3;
  N=1ull<<n;
  build_small(n/2>14?14:n/2);
  F=malloc(N*sizeof(i32));
  sieve_into(n);
  u64 I=0; for(u64 i=0;i<N;i++) I+=F[i];
  fwht();
  printf("n %d  I(n) %llu  Shat(0) %d\n",n,(unsigned long long)I,F[0]);

  u64 tmp[1<<14]; int nt;
  for(int d=1; d<=D; d++) for(u64 i=0;i<nirr[d];i++){
    nullspace_of(irrlist[d][i], n, tmp, &nt);
    for(int j=0;j<nt;j++) add_basis(tmp[j]);
  }
  printf("bragg basis dim %d\n",nb);

  long double s2=0,s4=0, d2=0,d4=0, d1=0,d3=0; u64 ndiff=0,nbragg=0;
  long double bragg4=0;
  for(u64 a=1;a<N;a++){
    long double v=F[a]; long double v2=v*v;
    s2+=v2; s4+=v2*v2;
    if(in_span(a)){ nbragg++; bragg4+=v2*v2; }
    else { ndiff++; d1+=v; d2+=v2; d3+=v2*v; d4+=v2*v2; }
  }
  long double pars=(long double)I-(long double)I*I/(long double)N;
  printf("C1 parseval: mean uhat^2 (a!=0) = %.6Lf   predicted %.6Lf   rel.err %.3Le\n",
         s2/(N-1), pars*N/(N-1), fabsl(s2/(N-1)-pars*N/(N-1))/(pars));
  long double m2=d2/ndiff, m4=d4/ndiff;
  printf("C2 diffuse (D=%d, %llu bragg, %llu diffuse): mean^2 %.1Lf  kappa = m4/m2^2 = %.4Lf\n",
         D,(unsigned long long)nbragg,(unsigned long long)ndiff,m2,m4/(m2*m2));
  long double sk=(d3/ndiff)/powl(m2,1.5L), ku=m4/(m2*m2)-3;
  printf("   shape: mean %.4Lf  skew %.4Lf  excess kurt %.4Lf\n", d1/ndiff, sk, ku);
  long double base=(long double)I*I/(long double)N;
  printf("C3 identity: Var_h(A-base) all a = %.4Lf * base ;  diffuse only = %.4Lf * base ; bragg = %.4Lf\n",
         (s4/((long double)N*N))/base, (d4/((long double)N*N))/base, (bragg4/((long double)N*N))/base);

  {
    long double thr=10.0L*sqrtl((long double)I);
    u64 above=0, above_in=0, in_above=0; long double maxout=0; u64 argmaxout=0;
    for(u64 a=1;a<N;a++){
      long double v=fabsl((long double)F[a]); int sp=in_span(a);
      if(v>thr){ above++; if(sp) above_in++; }
      if(sp && v>thr) in_above++;
      if(!sp && v>maxout){ maxout=v; argmaxout=a; }
    }
    printf("C4 set: |uhat| > 10 sqrt(I) : %llu frequencies, %llu of them in the degree<=3 group (group has %llu)\n",
      (unsigned long long)above,(unsigned long long)above_in,(unsigned long long)((1ull<<nb)-1));
    printf("   group members above threshold: %llu ; largest outside the group: |uhat|/I = %.6Lf at a=%llu (= 1/%.2Lf)\n",
      (unsigned long long)in_above, maxout/(long double)I,(unsigned long long)argmaxout,(long double)I/maxout);
    long double s=0; u64 c=0;
    for(u64 a=1;a<N;a++){ long double v=fabsl((long double)F[a]); if(v<=thr){ s+=v*v; c++; } }
    printf("   below threshold: %llu frequencies, mean uhat^2 / I = %.4Lf, kappa_below = ", (unsigned long long)c, (s/c)/(long double)I);
    long double s4=0; for(u64 a=1;a<N;a++){ long double v=fabsl((long double)F[a]); if(v<=thr) s4+=v*v*v*v; }
    printf("%.4Lf\n", (s4/c)/((s/c)*(s/c)));
    printf("   Var_h from below-threshold only = %.4Lf * base\n", (s4/((long double)N*N))/((long double)I*I/(long double)N));
  }
  printf("C4 top peaks (|uhat|/I):\n");
  for(int k=0;k<24;k++){
    u64 best=0; long double bv=-1;
    static unsigned char *used=NULL; if(!used) used=calloc(N,1);
    for(u64 a=1;a<N;a++){ if(used[a]) continue; long double v=fabsl((long double)F[a]); if(v>bv){bv=v;best=a;} }
    used[best]=1;
    printf("   a=%-10llu |uhat|/I = %.6Lf   %s\n",(unsigned long long)best,bv/(long double)I,
           in_span(best)?"bragg":"DIFFUSE");
  }
  return 0;
}
