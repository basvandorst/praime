#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128; typedef uint64_t u64;
static u64 mulm(u64 a,u64 b,u64 m){return (u128)a*b%m;}
static u64 powm(u64 a,u64 e,u64 m){u64 r=1;a%=m;while(e){if(e&1)r=mulm(r,a,m);a=mulm(a,a,m);e>>=1;}return r;}
static int isp(u64 n){if(n<2)return 0;static const u64 sp[]={2,3,5,7,11,13,17,19,23,29,31,37};
 for(int i=0;i<12;i++){if(n%sp[i]==0)return n==sp[i];}
 u64 d=n-1;int s=0;while(!(d&1)){d>>=1;s++;}
 for(int i=0;i<12;i++){u64 x=powm(sp[i],d,n);if(x==1||x==n-1)continue;int ok=0;for(int r=1;r<s;r++){x=mulm(x,x,n);if(x==n-1){ok=1;break;}}if(!ok)return 0;}return 1;}
int n,K,skip1=0,shard=-1; int d[32]; int order[32]; int nparts; int pk[64],pj[64]; int done_at[64];
int comp_list[32][64], comp_cnt[32]; long long sols=0, maxsols;
int lastpos(int k,int j){int p=j;while(p+k<n)p+=k;return p;}
static int checkpart(int k,int j){u64 v=0;for(int p=j;p<n;p+=k)v=v*10+d[p];return isp(v);}
void rec(int idx){
 if(idx==n){sols++;for(int i=0;i<n;i++)putchar('0'+d[i]);putchar('\n');fflush(stdout);if(sols>=maxsols)exit(0);return;}
 int pos=order[idx]; int hi=9;
 int lo=(pos<K)?1:0;
 if(idx==0&&shard>=0){lo=shard;hi=shard;} for(int v=lo;v<=hi;v++){
  d[pos]=v;
  int lp=0; for(int k=1;k<=K;k++){int j=pos%k; if(lastpos(k,j)==pos && j!=pos){ if(!(v&1)||v==5){lp=1;break;} } else if(j==pos && lastpos(k,j)==pos){ if(!(v==2||v==3||v==5||v==7)){lp=1;break;} } }
  if(lp)continue;
  int ok=1; for(int c=0;c<comp_cnt[idx];c++){int q=comp_list[idx][c];if(skip1&&pk[q]==1)continue;if(!checkpart(pk[q],pj[q])){ok=0;break;}}
  if(ok)rec(idx+1);
 }
}
int main(int argc,char**argv){n=atoi(argv[1]);K=atoi(argv[2]);maxsols=argc>3?atoll(argv[3]):1000000;skip1=argc>4?atoi(argv[4]):0;shard=argc>5?atoi(argv[5]):-1;
 nparts=0;for(int k=1;k<=K;k++)for(int j=0;j<k;j++){pk[nparts]=k;pj[nparts]=j;nparts++;}
 int assigned[32]={0}; int pdone[64]={0};
 for(int idx=0;idx<n;idx++){int best=-1,bs=-1;
  for(int p=0;p<n;p++){if(assigned[p])continue;int s=0;
   for(int q=0;q<nparts;q++){if(pdone[q])continue;int all=1,inc=0;for(int t=pj[q];t<n;t+=pk[q]){if(t==p)inc=1;else if(!assigned[t])all=0;}if(inc&&all)s+=100;else if(inc)s+=1;}
   if(s>bs){bs=s;best=p;}}
  order[idx]=best;assigned[best]=1;comp_cnt[idx]=0;
  for(int q=0;q<nparts;q++){if(pdone[q])continue;int all=1;for(int t=pj[q];t<n;t+=pk[q])if(!assigned[t])all=0;if(all){pdone[q]=1;comp_list[idx][comp_cnt[idx]++]=q;}}
 }
 rec(0);fprintf(stderr,"n=%d K=%d sols=%lld\n",n,K,sols);return 0;}
