#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef int64_t i64;
typedef uint64_t u64;
typedef uint32_t u32;
static int q;
static u64 P, W[16], WI[16];
static i64 pw[48];
static i64 *irr[48]; static i64 nirr[48];

static unsigned char *sieve_deg(int n){
  i64 size=pw[n]; unsigned char *mark=calloc(size,1);
  int prod[64], m[64], g[64];
  for(int d=1; d<=n/2; d++){
    int k=n-d;
    for(i64 a=0;a<nirr[d];a++){
      i64 v=irr[d][a]; for(int j=0;j<d;j++){ g[j]=v%q; v/=q; } g[d]=1;
      memset(prod,0,sizeof prod); memset(m,0,sizeof m);
      i64 idx=0;
      for(int j=0;j<=d;j++){ prod[j+k]=g[j]; if(j+k<n) idx+=g[j]*pw[j+k]; }
      i64 cnt=pw[k];
      for(i64 s=0;s<cnt;s++){
        mark[idx]=1;
        int i=0;
        while(i<k){
          for(int j=0;j<=d;j++){ int pos=i+j; int o=prod[pos]; int nv=o+g[j]; if(nv>=q) nv-=q; prod[pos]=nv; if(pos<n) idx+=(i64)(nv-o)*pw[pos]; }
          if(++m[i]==q){ m[i]=0; i++; } else break;
        }
      }
    }
  }
  return mark;
}

static void build_lists(int maxd){
  for(int d=1; d<=maxd; d++){
    unsigned char *mk=sieve_deg(d);
    i64 c=0; for(i64 i=0;i<pw[d];i++) if(!mk[i]) c++;
    irr[d]=malloc((c?c:1)*sizeof(i64)); nirr[d]=0;
    for(i64 i=0;i<pw[d];i++) if(!mk[i]) irr[d][nirr[d]++]=i;
    free(mk);
  }
}

static void ntt(u32 *F, int n, u64 *w){
  i64 N=pw[n];
  u64 x[16], y[16];
  for(int j=0;j<n;j++){
    i64 s=pw[j], blk=q*s;
    for(i64 b=0;b<N;b+=blk) for(i64 i=b;i<b+s;i++){
      for(int r=0;r<q;r++) x[r]=F[i+r*s];
      for(int t=0;t<q;t++){ u64 acc=0; for(int r=0;r<q;r++) acc+=x[r]*w[(r*t)%q]%P; y[t]=acc%P; }
      for(int t=0;t<q;t++) F[i+t*s]=(u32)y[t];
    }
  }
}

static u64 powmod(u64 a, u64 e){ u64 r=1; a%=P; while(e){ if(e&1) r=r*a%P; a=a*a%P; e>>=1; } return r; }

int main(int argc, char **argv){
  q=atoi(argv[1]); int n=atoi(argv[2]); double S0=atof(argv[3]); P=strtoull(argv[4],0,10); u64 w=strtoull(argv[5],0,10);
  for(int k=0;k<q;k++){ W[k]=powmod(w,k); WI[k]=powmod(w,(q-k)%q); }
  pw[0]=1; for(int i=1;i<48;i++) pw[i]=pw[i-1]*q;
  int inv[16]; for(int c=1;c<q;c++) for(int e=1;e<q;e++) if(c*e%q==1) inv[c]=e;
  build_lists(n-1);
  i64 N=pw[n];
  unsigned char *mk=sieve_deg(n);
  u32 *F=malloc(N*sizeof(u32));
  i64 I=0;
  for(i64 i=0;i<N;i++){ F[i]=mk[i]?0:1; I+=F[i]; }
  free(mk);
  ntt(F,n,W);
  {
    int dig[48]; memset(dig,0,sizeof dig);
    i64 ng=0;
    for(i64 i=0;i<N;i++){
      if(i>0){
        int j=0;
        while(1){
          if(dig[j]<q-1){ if(dig[j]==0) ng+=(q-1)*pw[j]; else ng-=pw[j]; dig[j]++; break; }
          dig[j]=0; ng-=pw[j]; j++;
        }
      }
      if(ng<i) continue;
      u64 g=(u64)F[i]*F[ng]%P;
      F[i]=(u32)g; F[ng]=(u32)g;
    }
  }
  ntt(F,n,WI);
  u64 iv=powmod(powmod(q,n),P-2);
  for(i64 i=0;i<N;i++) F[i]=(u32)((u64)F[i]*iv%P);
  i64 NM=(N-1)/(q-1);
  double *S=malloc(NM*sizeof(double));
  for(i64 i=0;i<NM;i++) S[i]=1.0;
  for(int d=1; d<n; d++){
    double fac=1.0+1.0/(pw[d]-2.0);
    int g[64], prod[64], m[64];
    for(i64 a=0;a<nirr[d];a++){
      i64 v=irr[d][a]; for(int j=0;j<d;j++){ g[j]=v%q; v/=q; } g[d]=1;
      for(int k=0;k+d<n;k++){
        int D=k+d; i64 off=(pw[D]-1)/(q-1);
        memset(prod,0,sizeof prod); memset(m,0,sizeof m);
        i64 idx=0;
        for(int j=0;j<=d;j++){ prod[j+k]=g[j]; if(j+k<D) idx+=g[j]*pw[j+k]; }
        i64 cnt=pw[k];
        for(i64 s=0;s<cnt;s++){
          S[off+idx]*=fac;
          int i=0;
          while(i<k){
            for(int j=0;j<=d;j++){ int pos=i+j; int o=prod[pos]; int nv=o+g[j]; if(nv>=q) nv-=q; prod[pos]=nv; if(pos<D) idx+=(i64)(nv-o)*pw[pos]; }
            if(++m[i]==q){ m[i]=0; i++; } else break;
          }
        }
      }
    }
  }
  double base=(double)I*(double)I/(double)N;
  u64 sumA=0; long double sS=0, sS2=0, sSA=0, sE=0, sE2=0;
  i64 asym=0;
  {
    int dig[48]; memset(dig,0,sizeof dig);
    i64 ng=0;
    for(i64 i=0;i<N;i++){
      if(i>0){
        int j=0;
        while(1){
          if(dig[j]<q-1){ if(dig[j]==0) ng+=(q-1)*pw[j]; else ng-=pw[j]; dig[j]++; break; }
          dig[j]=0; ng-=pw[j]; j++;
        }
      }
      if(i==0) continue;
      if(F[i]!=F[ng]) asym++;
      int D=n-1; while(dig[D]==0) D--;
      int ci=inv[dig[D]]; i64 low=0;
      for(int t=0;t<D;t++) low+=(i64)((dig[t]*ci)%q)*pw[t];
      double A=F[i], Sh=S0*S[(pw[D]-1)/(q-1)+low], E=A-Sh*base;
      sumA+=F[i]; sS+=Sh; sS2+=Sh*Sh; sSA+=Sh*A; sE+=E; sE2+=(long double)E*E;
    }
  }
  double nadm=(double)(N-1);
  double kappa=(double)(sE2/(nadm*base));
  double kSE=(double)(-2.0L*(sSA-base*sS2)/nadm);
  printf("q %d n %d I %lld base %.10e\n", q, n, (long long)I, base);
  printf("check sumA %llu I(I-1) %lld diff %lld asym_pairs %lld sumE/base %.6Lf q/(q-1) %.6f\n", (unsigned long long)sumA, (long long)(I*(I-1)), (long long)((i64)sumA-I*(I-1)), (long long)asym, sE/base, q/(q-1.0));
  printf("RESULT q %d n %d kappa %.10f SEterm %.10f n(kappa-1/2) %.6f\n", q, n, kappa, kSE, n*(kappa-0.5));
  return 0;
}
