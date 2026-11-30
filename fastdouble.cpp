// Complete realization of every graphical degree sequence above the degree-square threshold.
// With the earlier rows fixed, identical undecided vertices may be permuted.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cassert>
#include <vector>
using namespace std;
#include "partial_double.hpp"
int m,required,dmin,dmax,d[26],n,rem[26],adj[26];
long long inputs=0,outputs=0;bool only;
bool graphical(int from){
 int tmp[26],count=0,sum=0;
 for(int i=from;i<n;i++){if(rem[i]<0||rem[i]>=n-from)return false;tmp[count++]=rem[i];sum+=rem[i];}
 if(sum%2)return false;sort(tmp,tmp+count,greater<int>());
 int h=0;for(int i=1;i<=count;i++){h+=tmp[i-1];if(i<count&&tmp[i]==tmp[i-1])continue;int rhs=i*(i-1);for(int j=i;j<count;j++)rhs+=min(tmp[j],i);if(h>rhs)return false;}
 return true;
}
void emit(){
 outputs++;if(only)return;
 char s[80]={};s[0]=n+63;int bit=0;
 for(int j=1;j<n;j++)for(int i=0;i<j;i++,bit++)if((adj[j]>>i)&1)s[1+bit/6]|=(1<<(5-bit%6));
 for(int i=1;i<=(bit+5)/6;i++)s[i]+=63;puts(s);
}
void rows(int i);
void neigh(int i,int j,int left,int available,int pre[26]){
 if(left==0){if(graphical(i+1)&&projection_step(i,n,adj,rem))rows(i+1);return;}
 if(available<left)return;
 if(j==n)return;
 if(rem[j]==0){neigh(i,j+1,left,available,pre);return;}
 // An earlier interchangeable neighbor is chosen before this one.
 if(pre[j]<0||((adj[i]>>pre[j])&1)){
  adj[i]|=1<<j;adj[j]|=1<<i;rem[j]--;
  neigh(i,j+1,left-1,available-1,pre);
  rem[j]++;adj[i]^=1<<j;adj[j]^=1<<i;
 }
 neigh(i,j+1,left,available-1,pre);
}
void rows(int i){
 while(i<n&&rem[i]==0){if(!projection_step(i,n,adj,rem))return;i++;}
 if(i==n){emit();return;}
 int pre[26],num=0;fill(pre,pre+26,-1);
 for(int j=i+1;j<n;j++)if(rem[j]){
  num++;
  for(int k=i+1;k<j;k++)if(d[j]==d[k]&&adj[j]==adj[k])pre[j]=k;
 }
 neigh(i,i+1,rem[i],num,pre);
}
void seq(int len,int left,int cap,int square){
 if(!left){
  if(square<required)return;
  n=len;for(int i=0;i<n;i++)rem[i]=d[i];
  if(!graphical(0))return;
  requiredScore=scoreReq[d[0]][square];sumCubes=0;
  for(int j=0;j<n;j++)sumCubes+=d[j]*d[j]*d[j];
  if(sumCubes<requiredScore)return;
  edgeTriangleBudget=(globalTripleBudget-blocksize*m+square)/4;
  if(globalTripleBudget<blocksize*m-square)return;
  inputs++;if(only)return;fill(adj,adj+26,0);rows(0);return;
 }
 if(len==blocksize||left>(blocksize-len)*cap)return;
 int k=left/cap,r=left%cap;if(square+k*cap*cap+r*r<required)return;
 int minval=(left+blocksize-1-len)/(blocksize-len);
 if(!len)minval=max(minval,dmin);
 for(int v=min(cap,left);v>=max(1,minval);v--){d[len]=v;seq(len+1,left-v,v,square+v*v);}
}
int main(int argc,char**argv){
 m=atoi(argv[1]);required=atoi(argv[2]);dmin=argc>3?atoi(argv[3]):1;dmax=argc>4?atoi(argv[4]):25;only=false;blocksize=atoi(argv[5]);target=atoll(argv[6]);globalTripleBudget=argc>7?atoi(argv[7]):1000000;pref[0]=SC;
 for(auto& row:scoreReq)for(int& z:row)z=-100000000;
 if(argc>8){FILE* thresholds=fopen(argv[8],"r");assert(thresholds);
  int delta,square,score;while(fscanf(thresholds,"%d %d %d",&delta,&square,&score)==3){
   assert(delta>=0&&delta<26&&square>=0&&square<2600);scoreReq[delta][square]=score;
  }fclose(thresholds);
 }
 seq(0,2*m,dmax,0);fprintf(stderr,"edges %d cutoff %d delta %d..%d: %lld seq; %lld emitted\n",m,required,dmin,dmax,inputs,outputs);
}
