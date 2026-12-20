#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef int64_t i64;
typedef uint64_t u64;
typedef uint32_t u32;
static const u64 P = 3221225473ull;
static const u64 W1 = 1610563584ull;
static const u64 W2 = 1610661888ull;
static i64 pw[40];
static i64 *irr[40]; static i64 nirr[40];

static unsigned char *sieve_deg(int n){
  i64 size=pw[n]; unsigned char *mark=calloc(size,1);
  int prod[64], m[64], g[64];
  for(int d=1; d<=n/2; d++){
    int k=n-d;
    for(i64 a=0;a<nirr[d];a++){
      i64 v=irr[d][a]; for(int j=0;j<d;j++){ g[j]=v%3; v/=3; } g[d]=1;
      memset(prod,0,sizeof prod); memset(m,0,sizeof m);
      i64 idx=0;
      for(int j=0;j<=d;j++){ prod[j+k]=g[j]; if(j+k<n) idx+=g[j]*pw[j+k]; }
      i64 cnt=pw[k];
      for(i64 s=0;s<cnt;s++){
        mark[idx]=1;
        int i=0;
        while(i<k){
          for(int j=0;j<=d;j++){ int pos=i+j; int o=prod[pos]; int nv=o+g[j]; if(nv>=3) nv-=3; prod[pos]=nv; if(pos<n) idx+=(i64)(nv-o)*pw[pos]; }
          if(++m[i]==3){ m[i]=0; i++; } else break;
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

static void ntt(u32 *F, int n, u64 w1, u64 w2){
  i64 N=pw[n];
  for(int j=0;j<n;j++){
    i64 s=pw[j], blk=3*s;
    for(i64 b=0;b<N;b+=blk) for(i64 i=b;i<b+s;i++){
      u64 x0=F[i], x1=F[i+s], x2=F[i+2*s];
      u64 a1=x1*w1%P, a2=x2*w2%P, b1=x1*w2%P, b2=x2*w1%P;
      F[i]=(u32)((x0+x1+x2)%P);
      F[i+s]=(u32)((x0+a1+a2)%P);
      F[i+2*s]=(u32)((x0+b1+b2)%P);
    }
  }
}

static u64 powmod(u64 a, u64 e){ u64 r=1; a%=P; while(e){ if(e&1) r=r*a%P; a=a*a%P; e>>=1; } return r; }

int main(int argc, char **argv){
  int n=atoi(argv[1]);
  double S0=atof(argv[2]);
  pw[0]=1; for(int i=1;i<40;i++) pw[i]=pw[i-1]*3;
  build_lists(n-1);
  i64 N=pw[n];
  unsigned char *mk=sieve_deg(n);
  u32 *F=malloc(N*sizeof(u32));
  i64 I=0;
  for(i64 i=0;i<N;i++){ F[i]=mk[i]?0:1; I+=F[i]; }
  free(mk);
  i64 Iform=0;
  for(int e=1;e<=n;e++) if(n%e==0){ int mu=1, m=e, ok=1; for(int p=2;p*p<=m;p++) if(m%p==0){ m/=p; if(m%p==0){ok=0;break;} mu=-mu; } if(!ok) continue; if(m>1) mu=-mu; Iform+=mu*pw[n/e]; }
  Iform/=n;
  ntt(F,n,W1,W2);
  u64 cube=0;
  for(i64 i=0;i<N;i++){ u64 a=F[i]; cube=(cube+a*a%P*a)%P; }
  {
    int dig[40]; memset(dig,0,sizeof dig);
    i64 ng=0;
    for(i64 i=0;i<N;i++){
      if(i>0){
        int j=0;
        while(1){
          if(dig[j]==0){ dig[j]=1; ng+=2*pw[j]; break; }
          if(dig[j]==1){ dig[j]=2; ng-=pw[j]; break; }
          dig[j]=0; ng-=pw[j]; j++;
        }
      }
      if(ng<i) continue;
      u64 a=F[i], b=F[ng];
      u64 g=a*b%P;
      F[i]=(u32)g; F[ng]=(u32)g;
    }
  }
  ntt(F,n,W2,W1);
  u64 inv=powmod(powmod(3,n),P-2);
  for(i64 i=0;i<N;i++) F[i]=(u32)((u64)F[i]*inv%P);
  i64 NM=(N-1)/2;
  double *S=malloc(NM*sizeof(double));
  for(i64 i=0;i<NM;i++) S[i]=1.0;
  for(int d=1; d<n; d++){
    double fac=1.0+1.0/(pw[d]-2.0);
    int g[64], prod[64], m[64];
    for(i64 a=0;a<nirr[d];a++){
      i64 v=irr[d][a]; for(int j=0;j<d;j++){ g[j]=v%3; v/=3; } g[d]=1;
      for(int k=0;k+d<n;k++){
        int D=k+d; i64 off=(pw[D]-1)/2;
        memset(prod,0,sizeof prod); memset(m,0,sizeof m);
        i64 idx=0;
        for(int j=0;j<=d;j++){ prod[j+k]=g[j]; if(j+k<D) idx+=g[j]*pw[j+k]; }
        i64 cnt=pw[k];
        for(i64 s=0;s<cnt;s++){
          S[off+idx]*=fac;
          int i=0;
          while(i<k){
            for(int j=0;j<=d;j++){ int pos=i+j; int o=prod[pos]; int nv=o+g[j]; if(nv>=3) nv-=3; prod[pos]=nv; if(pos<D) idx+=(i64)(nv-o)*pw[pos]; }
            if(++m[i]==3){ m[i]=0; i++; } else break;
          }
        }
      }
    }
  }
  double base=(double)I*(double)I/(double)N;
  u64 sumA=0; unsigned __int128 sA2x=0; long double sA2=0, sS=0, sS2=0, sSA=0, sE=0, sE2=0;
  i64 asym=0;
  {
    int dig[40]; memset(dig,0,sizeof dig);
    i64 ng=0;
    for(i64 i=0;i<N;i++){
      if(i>0){
        int j=0;
        while(1){
          if(dig[j]==0){ dig[j]=1; ng+=2*pw[j]; break; }
          if(dig[j]==1){ dig[j]=2; ng-=pw[j]; break; }
          dig[j]=0; ng-=pw[j]; j++;
        }
      }
      if(i==0) continue;
      if(F[i]!=F[ng]) asym++;
      int D=n-1; while(i<pw[D]) D--;
      i64 low = (i/pw[D]==1) ? (i%pw[D]) : (ng%pw[D]);
      double A=F[i], Sh=S0*S[(pw[D]-1)/2+low], E=A-Sh*base;
      sumA+=F[i]; sA2+=A*A; sA2x+=(unsigned __int128)F[i]*F[i]; sS+=Sh; sS2+=Sh*Sh; sSA+=Sh*A; sE+=E; sE2+=(long double)E*E;
    }
  }
  double nadm=(double)(N-1);
  double kappa=(double)(sE2/(nadm*base));
  double kSE=(double)(-2.0L*(sSA-base*sS2)/nadm);
  double ksr=(double)((long double)N*(sSA/(base*sS2)-1.0L));
  printf("n %d I %lld Iformula %lld A0 %u base %.10e nadm %.0f\n", n, (long long)I, (long long)Iform, F[0], base, nadm);
  printf("check sumA %llu I(I-1) %lld diff %lld asym_pairs %lld\n", (unsigned long long)sumA, (long long)(I*(I-1)), (long long)((i64)sumA-I*(I-1)), (long long)asym);
  printf("sumS %.10Lf q^n-q^n/I-1.5 %.10f sumE/base %.10Lf\n", sS, (double)N-(double)N/I-1.5, sE/base);
  printf("sumA2 %.6Le sumS2 %.10Le sumSA %.10Le\n", sA2, sS2, sSA);
  if(argc>3){ int lim=atoi(argv[3]); for(int h=1;h<lim;h++) printf("T %d %u\n", h, F[h]); }
  { u64 hi=(u64)(sA2x/1000000000000000000ull), lo=(u64)(sA2x%1000000000000000000ull);
    u64 c3=cube*inv%P;
    printf("EXACT n %d sumA2_hi %llu sumA2_lo %llu cube_mod_p %llu p %llu\n", n, (unsigned long long)hi, (unsigned long long)lo, (unsigned long long)c3, (unsigned long long)P); }
  printf("RESULT n %d kappa %.10f SEterm %.10f kappa_sr %.6f n(kappa-1/2) %.6f\n", n, kappa, kSE, ksr, n*(kappa-0.5));
  return 0;
}
