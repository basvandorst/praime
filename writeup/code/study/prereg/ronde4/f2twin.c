#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;

static u64 *irrlist[33]; static u64 nirr[33];

static int degree(u64 a){ return a? 63-__builtin_clzll(a) : -1; }

static u64 clmul(u64 a, u64 b){
  u64 r=0;
  while(b){ int i=__builtin_ctzll(b); r^=a<<i; b&=b-1; }
  return r;
}

static int divides(u64 g, u64 f){
  int dg=degree(g);
  while(degree(f)>=dg){ f^=g<<(degree(f)-dg); }
  return f==0;
}

static void build_small(int maxd){
  for(int d=1; d<=maxd; d++){
    u64 cap=1ull<<d; irrlist[d]=malloc(cap*sizeof(u64)); nirr[d]=0;
    for(u64 low=0; low<cap; low++){
      u64 f=(1ull<<d)|low;
      int ok=1;
      for(int e=1; e<=d/2 && ok; e++)
        for(u64 i=0;i<nirr[e];i++) if(divides(irrlist[e][i],f)){ ok=0; break; }
      if(ok) irrlist[d][nirr[d]++]=f;
    }
  }
}

static u64 *B; static u64 nwords;

static void sieve(int n){
  nwords=(n>=6)? (1ull<<(n-6)) : 1;
  B=malloc(nwords*8);
  memset(B,0xff,nwords*8);
  u64 mask=(n>=64)?~0ull:((1ull<<n)-1);
  for(int d=1; d<=n/2; d++){
    int k=n-d;
    for(u64 a=0;a<nirr[d];a++){
      u64 gb=irrlist[d][a];
      u64 idx=(gb<<k)&mask;
      u64 cnt=1ull<<k;
      for(u64 s=0;s<cnt;s++){
        B[idx>>6] &= ~(1ull<<(idx&63));
        if(s+1<cnt){ int i=__builtin_ctzll(s+1); idx^=(gb<<i)&mask; }
      }
    }
  }
}

static const u64 SW[6]={0x5555555555555555ull,0x3333333333333333ull,0x0F0F0F0F0F0F0F0Full,
                        0x00FF00FF00FF00FFull,0x0000FFFF0000FFFFull,0x00000000FFFFFFFFull};

static inline u64 xorperm(u64 x, int lo){
  while(lo){ int j=__builtin_ctz(lo); int s=1<<j; u64 m=SW[j];
    x=((x&m)<<s)|((x>>s)&m); lo&=lo-1; }
  return x;
}

static u64 twins(u64 h){
  u64 hi=h>>6; int lo=(int)(h&63), tot=0;
  u64 c=0;
  if(nwords==1) return __builtin_popcountll(B[0]&xorperm(B[0],lo));
  for(u64 w=0; w<nwords; w++) c+=__builtin_popcountll(B[w]&xorperm(B[w^hi],lo));
  (void)tot; return c;
}

int main(int argc, char**argv){
  int n=atoi(argv[1]); int maxdegh=atoi(argv[2]);
  build_small(n/2>16?16:n/2);
  if(n/2>16){ fprintf(stderr,"n too large for small-list builder\n"); return 1; }
  sieve(n);
  u64 ni=0; for(u64 w=0;w<nwords;w++) ni+=__builtin_popcountll(B[w]);
  printf("n %d irreducible %llu\n",n,(unsigned long long)ni);
  u64 base=0b110;
  if(argc>4 && argv[3][0]=='d'){
    int k=atoi(argv[4]); u64 cnt=argc>5?strtoull(argv[5],0,10):1023; u64 seed=argc>6?strtoull(argv[6],0,10):12345;
    u64 st=seed*6364136223846793005ull+1442695040888963407ull;
    u64 seen=0;
    while(seen<cnt){
      st=st*6364136223846793005ull+1442695040888963407ull;
      u64 g=(st>>17)&((1ull<<(k-1))-1);
      u64 h=clmul(base,g|(1ull<<(k-2)));
      if(degree(h)!=k || degree(h)>=n) continue;
      printf("T %llu %llu\n",(unsigned long long)h,(unsigned long long)twins(h));
      seen++;
    }
    fflush(stdout); return 0;
  }
  int maxg=maxdegh-2;
  for(u64 g=1; g < (1ull<<(maxg+1)); g++){
    u64 h=clmul(base,g);
    if(degree(h)>maxdegh || degree(h)>=n) continue;
    printf("T %llu %llu\n",(unsigned long long)h,(unsigned long long)twins(h));
  }
  if(argc>3 && argv[3][0]=='x'){
    for(u64 h=1; h<64; h++){
      u64 r=clmul(base,0);(void)r;
      if((h&1)==0 && __builtin_parityll(h)==0) continue;
      printf("X %llu %llu\n",(unsigned long long)h,(unsigned long long)twins(h));
    }
  }
  fflush(stdout);
  return 0;
}
