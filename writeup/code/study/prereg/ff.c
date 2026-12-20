// E1-E3: monic polynomials over F_q (q prime). Index = sum_{i<n} c_i q^i (leading 1 implicit).
// usage: ff q n twin <h_index_of_shift>   -> count f with f, f+h both irreducible (deg h < n)
//        ff q n var                       -> variance of Lambda sums over intervals deg(f-A)<=h, all h
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef int64_t i64;
static int q;
static i64 pw[64];
// irreducible lists per degree, stored as coefficient arrays (length d, leading 1 implicit)
static int *irr[64]; static i64 nirr[64];
static unsigned char* sieve_deg(int n){ // returns mark[] of size q^n, 1 = reducible
  i64 size=pw[n]; unsigned char*mark=calloc(size,1);
  int prod[64], m[64], g[64];
  for(int d=1; d<=n/2; d++){
    int k=n-d;
    for(i64 a=0;a<nirr[d];a++){
      memcpy(g,irr[d]+a*d,sizeof(int)*d); g[d]=1;
      memset(prod,0,sizeof prod); memset(m,0,sizeof m);
      i64 idx=0;
      for(int j=0;j<=d;j++){ prod[j+k]=g[j]; if(j+k<n) idx+=g[j]*pw[j+k]; }
      if(q==2){
        i64 gb=0; for(int j=0;j<=d;j++) if(g[j]) gb|=(i64)1<<j;
        i64 mask=pw[n]-1; idx=(gb<<k)&mask; i64 cnt=pw[k];
        // gray code over m: product idx ^= gb<<i
        for(i64 s=0;s<cnt;s++){ mark[idx]=1; if(s+1<cnt){ int i=__builtin_ctzll(s+1); idx^=(gb<<i)&mask; } }
        continue;
      }
      i64 cnt=pw[k];
      for(i64 s=0;s<cnt;s++){
        mark[idx]=1;
        int i=0;
        while(i<k){
          for(int j=0;j<=d;j++){ int pos=i+j; int o=prod[pos]; int nv=o+g[j]; if(nv>=q) nv-=q; prod[pos]=nv; idx+=(i64)(nv-o)*pw[pos]; }
          if(++m[i]==q){ m[i]=0; i++; } else break;
        }
      }
    }
  }
  return mark;
}
static void build(int n){
  for(int d=1; d<=n; d++){
    unsigned char*mk=sieve_deg(d);
    i64 c=0; for(i64 x=0;x<pw[d];x++) if(!mk[x]) c++;
    nirr[d]=c;
    if(d<=n/2){ irr[d]=malloc(sizeof(int)*d*(c?c:1)); i64 t=0;
      for(i64 x=0;x<pw[d];x++) if(!mk[x]){ i64 y=x; for(int j=0;j<d;j++){ irr[d][t*d+j]=y%q; y/=q; } t++; } }
    if(d<n) free(mk); else { // keep top
      if(d==n){ /* return through global */ }
      free(mk);
    }
  }
}
int main(int argc,char**argv){
  q=atoi(argv[1]); int n=atoi(argv[2]);
  pw[0]=1; for(int i=1;i<64;i++) pw[i]=pw[i-1]*q;
  build(n-1>0?n/2:1);
  // irr lists needed up to n/2
  for(int d=1; d<=n/2; d++) if(!irr[d]){ unsigned char*mk=sieve_deg(d); i64 c=0; for(i64 x=0;x<pw[d];x++) if(!mk[x]) c++; nirr[d]=c; irr[d]=malloc(sizeof(int)*d*(c?c:1)); i64 t=0; for(i64 x=0;x<pw[d];x++) if(!mk[x]){ i64 y=x; for(int j=0;j<d;j++){ irr[d][t*d+j]=y%q; y/=q; } t++; } free(mk);} 
  unsigned char*mark=sieve_deg(n);
  i64 I=0; for(i64 x=0;x<pw[n];x++) if(!mark[x]) I++;
  if(!strcmp(argv[3],"twin")){
    // shift h given as coefficient string low->high, e.g. "011" = t + t^2
    const char*hs=argv[4]; int hl=strlen(hs); i64 A=0;
    for(i64 x=0;x<pw[n];x++){ if(mark[x]) continue;
      i64 y=x, z=0; for(int j=0;j<n;j++){ int c=y%q; y/=q; if(j<hl) c=(c+(hs[j]-'0'))%q; z+=c*pw[j]; }
      if(!mark[z]) A++; }
    printf("q=%d n=%d irreducible=%lld twins=%lld\n",q,n,(long long)I,(long long)A);
  } else {
    // Lambda: n for irreducible, d for P^(n/d)
    unsigned char*Lam=calloc(pw[n],1);
    for(i64 x=0;x<pw[n];x++) if(!mark[x]) Lam[x]=n;
    for(int d=1; d<n; d++){ if(n%d) continue; int e=n/d;
      // need irreducibles of degree d (d<=n/2 since d|n, d<n)
      for(i64 a=0;a<nirr[d];a++){ int P[64]={0}, R[64]={0}, T[64]; int rd=0; R[0]=1;
        for(int j=0;j<d;j++) P[j]=irr[d][a*d+j]; P[d]=1;
        for(int r=0;r<e;r++){ memset(T,0,sizeof T); for(int i=0;i<=rd;i++) for(int j=0;j<=d;j++) T[i+j]=(T[i+j]+R[i]*P[j])%q; rd+=d; memcpy(R,T,sizeof T); }
        i64 idx=0; for(int j=0;j<n;j++) idx+=R[j]*pw[j]; Lam[idx]=d; } }
    for(int h=0; h<=n-2; h++){ i64 B=pw[h+1], nb=pw[n]/B; double s=0,s2=0;
      for(i64 b=0;b<nb;b++){ i64 t=0; for(i64 x=b*B;x<(b+1)*B;x++) t+=Lam[x]; s+=t; s2+=(double)t*t; }
      double mean=s/nb, var=s2/nb-mean*mean; double kr=(double)B*(n-h-2);
      printf("q=%d n=%d h=%d mean=%.3f var=%.3f KR=%.3f ratio=%.4f poisson_ratio=%.4f\n",q,n,h,mean,var,kr,kr>0?var/kr:0,var/((double)B*n)); }
  }
}
