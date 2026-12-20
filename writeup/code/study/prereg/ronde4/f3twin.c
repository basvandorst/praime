#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef int64_t i64;
static int q=3;
static i64 pw[32];
static int *irr[32]; static i64 nirr[32];

static unsigned char* sieve_deg(int n){
  i64 size=pw[n]; unsigned char*mark=calloc(size,1);
  int prod[40], m[40], g[40];
  for(int d=1; d<=n/2; d++){
    int k=n-d;
    for(i64 a=0;a<nirr[d];a++){
      memcpy(g,irr[d]+a*d,sizeof(int)*d); g[d]=1;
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
    unsigned char*mk=sieve_deg(d);
    irr[d]=malloc(pw[d]*d*sizeof(int)); nirr[d]=0;
    for(i64 i=0;i<pw[d];i++) if(!mk[i]){
      i64 v=i; for(int j=0;j<d;j++){ irr[d][nirr[d]*d+j]=v%q; v/=q; }
      nirr[d]++;
    }
    free(mk);
  }
}

int main(int argc,char**argv){
  int n=atoi(argv[1]); int hdeg=argc>2?atoi(argv[2]):5;
  pw[0]=1; for(int i=1;i<32;i++) pw[i]=pw[i-1]*q;
  build_lists(n/2);
  unsigned char*mk=sieve_deg(n);
  i64 size=pw[n], ni=0;
  for(i64 i=0;i<size;i++) if(!mk[i]) ni++;
  printf("q 3 n %d irreducible %lld\n",n,(long long)ni);
  i64 blk=pw[hdeg+1];
  int *perm=malloc(blk*sizeof(int));
  for(i64 h=1; h<blk; h++){
    for(i64 r=0;r<blk;r++){
      i64 rr=r, hh=h, out=0, p=1;
      for(int j=0;j<=hdeg;j++){ int a=rr%q, b=hh%q; rr/=q; hh/=q; out+=((a+b)%q)*p; p*=q; }
      perm[r]=(int)out;
    }
    i64 c=0;
    for(i64 base=0; base<size; base+=blk){
      const unsigned char*B=mk+base;
      for(i64 r=0;r<blk;r++) if(!B[r] && !B[perm[r]]) c++;
    }
    printf("T %lld %lld\n",(long long)h,(long long)c);
  }
  return 0;
}
