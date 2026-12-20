// Round 2 prime walk to X: races mod 3/4/8, consecutive-residue pairs mod 10/3/7/12,
// quadruplets, record gaps, gap histogram. Segmented odd-only byte sieve.
// gcc -O3 -march=native -o walk walk.c -lm ; ./walk 1e10
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
typedef uint64_t u64;
static int MODS[4]={10,3,7,12};
static u64 pairs[4][12][12];      // pairs[m][a][b], a = class of p_n, b = class of p_{n+1}
static u64 gh[1001];              // gap histogram
static u64 c4[4],c3[3],c8[8];
static double L1=0,L8=0;          // log-density integrals
static int lead1=0; static u64 lead1_runs=0;
static u64 cl_start[200],cl_end[200]; static int ncl=0;
static u64 mod3_bad=0,mod3_first=0;
static u64 quad=0; static u64 win[4]; static int nw=0;
static u64 maxgap=0; static int nrec=0;
static u64 cps[20]; static int ncp=0,icp=0;
static u64 prev=0;

static void checkpoint(u64 x){
  printf("CP %llu\n",(unsigned long long)x);
  for(int m=0;m<4;m++){int q=MODS[m];printf("PAIRS %d",q);for(int a=0;a<q;a++)for(int b=0;b<q;b++)if(pairs[m][a][b])printf(" %d,%d:%llu",a,b,(unsigned long long)pairs[m][a][b]);printf("\n");}
  printf("GAPS");for(int g=1;g<=100;g++)if(gh[g])printf(" %d:%llu",g,(unsigned long long)gh[g]);printf("\n");
  printf("QUAD %llu\n",(unsigned long long)quad);
  printf("RACE4 c1=%llu c3=%llu L1=%.6f\n",(unsigned long long)c4[1],(unsigned long long)c4[3],L1);
  fflush(stdout);
}

static inline void prime(u64 p){
  // pairs / gaps attributed to first element prev; checkpoint when prev passes a checkpoint
  if(prev){
    while(icp<ncp && prev>cps[icp]){checkpoint(cps[icp]);icp++;}
    u64 g=p-prev; if(g<=1000)gh[g]++;
    if(prev>5) for(int m=0;m<4;m++){int q=MODS[m];int a=prev%q,b=p%q;pairs[m][a][b]++;}
    if(g>maxgap){maxgap=g;nrec++;printf("REC %llu %llu\n",(unsigned long long)g,(unsigned long long)prev);}
    double w=log((double)p/(double)prev);
    if(c4[3]>c4[1])L1+=w;
    if(prev>=100){ if(c8[1]<c8[3]&&c8[1]<c8[5]&&c8[1]<c8[7])L8+=w; }
  }
  // counts
  if(p>2){c4[p%4]++;c8[p%8]++;}
  if(p>3){c3[p%3]++; if(c3[1]>c3[2]){if(!mod3_bad)mod3_first=p;mod3_bad++;}}
  if(p>=6309280600ULL&&p<=6309280800ULL)fprintf(stderr,"DBG %llu mod4=%d c1-c3=%lld\n",(unsigned long long)p,(int)(p%4),(long long)c4[1]-(long long)c4[3]);
  int now=c4[1]>c4[3];
  if(now&&!lead1){lead1_runs++; if(ncl==0||p>cl_end[ncl-1]*3/2){if(ncl<200){cl_start[ncl]=p;cl_end[ncl]=p;ncl++;}}}
  if(now&&ncl)cl_end[ncl-1]=p;
  lead1=now;
  // quadruplets: sliding window of 4 consecutive primes
  if(nw<4)win[nw++]=p;else{win[0]=win[1];win[1]=win[2];win[2]=win[3];win[3]=p;}
  if(nw==4&&win[1]==win[0]+2&&win[2]==win[0]+6&&win[3]==win[0]+8)quad++;
  prev=p;
}

int main(int argc,char**argv){
  u64 X=(u64)atof(argv[1]);
  for(u64 c=10000;c<=X;c*=10)cps[ncp++]=c;
  u64 R=(u64)sqrt((double)X)+2;
  char*sm=calloc(R+1,1);int*bp=malloc(sizeof(int)*(R/2+10));int nb=0;
  for(u64 i=2;i<=R;i++)if(!sm[i]){if(i>2)bp[nb++]=i;for(u64 j=i*i;j<=R;j+=i)sm[j]=1;}
  prime(2);
  const u64 S=1<<19; // odd numbers per segment
  unsigned char*seg=malloc(S);u64*nxt=malloc(sizeof(u64)*nb);
  for(int i=0;i<nb;i++){u64 p=bp[i];nxt[i]=(p*p-1)/2;} // index of odd p*p: value=2k+1
  for(u64 lo=0;2*lo+1<=X;lo+=S){ // segment covers odd values 2k+1, k in [lo,lo+S)
    memset(seg,0,S);
    for(int i=0;i<nb;i++){u64 p=bp[i],k=nxt[i];if(k>=lo+S)continue;for(;k<lo+S;k+=p)seg[k-lo]=1;nxt[i]=k;}
    for(u64 k=0;k<S;k++){u64 v=2*(lo+k)+1;if(v>X)break;if(v<3)continue;if(!seg[k])prime(v);}
  }
  while(icp<ncp){checkpoint(cps[icp]);icp++;}
  double lnX=log((double)X);
  printf("R1 delta=%.6f runs=%llu clusters:",L1/(lnX-log(2.0)),(unsigned long long)lead1_runs);
  for(int i=0;i<ncl;i++)printf(" [%llu..%llu]",(unsigned long long)cl_start[i],(unsigned long long)cl_end[i]);printf("\n");
  printf("R2 mod3_bad=%llu first=%llu mod8_delta=%.6f\n",(unsigned long long)mod3_bad,(unsigned long long)mod3_first,L8/(lnX-log(100.0)));
  printf("R8 records=%d maxgap=%llu\n",nrec,(unsigned long long)maxgap);
  return 0;
}
