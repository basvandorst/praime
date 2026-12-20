#include <stdio.h>
#include <string.h>
#define N 16
int seq[2*N]; char E[]="1011111213514168410515114912813361473169261527"; long cnt=0,below=0,nodes=0;
char s[64];
void rec(int pos,int len){
  nodes++;
  if(pos==2*N){ cnt++; if(strcmp(s,E)<0){below++; puts(s);} return; }
  if(seq[pos]){ int l=sprintf(s+len,"%d",seq[pos]); int c=strncmp(s,E,len+l); if(c>0){s[len]=0;return;} rec(pos+1,len+l); s[len]=0; return; }
  for(int k=1;k<=N;k++){
    static int used[N+1]; if(used[k]) continue; int j=pos+k+1; if(j>=2*N||seq[j]) continue;
    int l=sprintf(s+len,"%d",k); if(strncmp(s,E,len+l)>0){s[len]=0;continue;}
    used[k]=1; seq[pos]=seq[j]=k; rec(pos+1,len+l); seq[pos]=seq[j]=0; used[k]=0; s[len]=0;
  }
}
int main(){ rec(0,0); fprintf(stderr,"complete %ld below %ld nodes %ld\n",cnt,below,nodes); return 0; }
