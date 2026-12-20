#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
typedef unsigned long long u64; typedef unsigned __int128 u128;
#define MAXP 40000
static int primes[5000], np;
static double EXP; static u64 best; static int bestlen; static u64 bestset[200], cur[200]; static int curlen;
static long long nodes; static clock_t t0; static double tlim; static int timeout_flag;
typedef struct { u64 p[64]; int e[64]; int n; } St;
static void addfac(St*s,u64 x,int sign){
  for(int i=0;i<np && (u64)primes[i]*primes[i]<=x;i++){ u64 q=primes[i]; if(x%q)continue; int c=0; while(x%q==0){x/=q;c++;}
    int k; for(k=0;k<s->n&&s->p[k]!=q;k++); if(k==s->n){s->p[k]=q;s->e[k]=0;s->n++;} s->e[k]+=sign*c; }
  if(x>1){ int k; for(k=0;k<s->n&&s->p[k]!=x;k++); if(k==s->n){s->p[k]=x;s->e[k]=0;s->n++;} s->e[k]+=sign; }
  int w=0; for(int k=0;k<s->n;k++) if(s->e[k]!=0){ s->p[w]=s->p[k]; s->e[w]=s->e[k]; w++; } s->n=w;
}
static int smooth_ok(u64 x,double qb){ /* return 1 if all prime factors of x are <= qb */
  for(int i=0;i<np && (double)primes[i]<=qb && (u64)primes[i]*primes[i]<=x;i++){ while(x%primes[i]==0) x/=primes[i]; }
  return (double)x<=qb;
}
static void dfs(St*s,u64 cost){
  nodes++;
  if((nodes&0xffff)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim){timeout_flag=1;} }
  if(timeout_flag) return;
  if(s->n==0){ if(cost<best){best=cost;bestlen=curlen;memcpy(bestset,cur,sizeof(u64)*curlen);} return; }
  double T=1; u64 P=0; int sign=0; for(int k=0;k<s->n;k++){ T*=pow((double)s->p[k],s->e[k]); if(s->p[k]>P){P=s->p[k];sign=s->e[k]>0?1:-1;} }
  if(T<1.0) return;
  double lbT=pow(T,EXP);
  if((double)cost*lbT>=(double)best) return;
  double amax=(double)best/((double)cost*lbT);
  for(u64 j=1;;j++){
    u64 a = sign>0 ? j*P-1 : j*P;
    if(a<2) continue;
    if((double)a>=amax) break;
    double Tn=T*(double)a/(double)(a+1);
    double lbc=(double)cost*(double)a*pow(Tn,EXP);
    if(lbc>=(double)best) continue;
    double qb=(double)best/lbc; /* allowed largest forced factor */
    u64 other = sign>0 ? j : j; /* the j part enters on the other side */
    if(!smooth_ok(a,3.3*qb+2.0) || !smooth_ok(other,3.3*qb+2.0)) continue;
    St c=*s; addfac(&c,a,+1); addfac(&c,a+1,-1);
    cur[curlen++]=a; dfs(&c,cost*a); curlen--;
    if(timeout_flag) return;
  }
}
int main(int argc,char**argv){
  u64 K=strtoull(argv[1],0,10); best=strtoull(argv[2],0,10)+1; tlim=atof(argv[3]);
  EXP=log(2.0)/log(1.5);
  char*sv=calloc(MAXP,1); for(int i=2;i<MAXP;i++){ if(!sv[i]){primes[np++]=i; for(int j=2*i;j<MAXP;j+=i)sv[j]=1;} }
  St s; s.n=0; addfac(&s,K,+1); t0=clock(); curlen=0;
  dfs(&s,1);
  printf("K=%llu best=%llu (init bound %llu) nodes=%lld timeout=%d t=%.1fs\n",K,best,strtoull(argv[2],0,10),nodes,timeout_flag,(double)(clock()-t0)/CLOCKS_PER_SEC);
  if(bestlen){ printf("  factors:"); for(int i=0;i<bestlen;i++)printf(" %llu",bestset[i]); printf("\n"); }
}
