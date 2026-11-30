// Rigorous Schur-prefix bound with integer outward intervals at scale 10^8.
// The full s-vertex sign block must exceed target/10^8 times 16^s.
#include <cstdint>
#include <cmath>
using i64=long long;using i128=__int128_t;
constexpr i64 SC=100000000;
struct Gap{i64 l,h;};
Gap projected[27][26][26]; i64 pref[27],target;int blocksize;
extern int d[26];
int globalTripleBudget,edgeTriangleBudget,closedTriangles[27],closedCost[27];
int scoreReq[26][2600],sumCubes,requiredScore;
i64 ceildiv(i128 a,i64 b){return a>=0?(a+b-1)/b:a/b;}
i64 floordiv(i128 a,i64 b){return a>=0?a/b:-ceildiv(-a,b);}
i64 sqfloor(i64 x){i64 y=(i64)std::sqrt((double)x);while((i128)(y+1)*(y+1)<=x)++y;while((i128)y*y>x)--y;return y;}
Gap addterm(Gap orig,Gap a,Gap b,Gap denominator){
 i64 prod[4]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
 i64 lo=*std::min_element(prod,prod+4),hi=*std::max_element(prod,prod+4);
 return {std::max(-2*SC,orig.l+floordiv(lo,lo<0?denominator.l:denominator.h)),
         std::min(2*SC,orig.h+ceildiv(hi,hi>0?denominator.l:denominator.h))};
}
// Minimum possible final triangle count after rows through i have become fixed.
// A future edge costs one triangle for every current common neighbor. Independently
// take the prescribed cheapest remaining neighbors per vertex and halve the sum.
bool triangle_completion_ok(int i,int n,const int* adj,const int* rem){
 int newClosed=closedTriangles[i],newCost=closedCost[i],past=(1<<i)-1;
 for(int j=i+1;j<n;++j)if((adj[i]>>j)&1){
  newClosed+=__builtin_popcount(adj[i]&adj[j]&past);
  newCost+=(d[i]-d[j])*(d[i]-d[j]);
 }
 closedCost[i+1]=newCost;
 closedTriangles[i+1]=newClosed;
 if(newClosed>edgeTriangleBudget)return false;
 int cost=0,mixed=0;
 for(int j=i+1;j<n;++j)if(rem[j]){
  int hist[26]={},need=rem[j],weight[26],num=0;
  for(int k=i+1;k<n;++k)if(k!=j&&rem[k]){
   int common=__builtin_popcount(adj[j]&adj[k]);++hist[common];
   weight[num++]=(d[j]-d[k])*(d[j]-d[k])+2*blocksize*common;
  }
  if(num<need)return false;
  if(need<num)std::nth_element(weight,weight+need,weight+num);
  for(int k=0;k<need;k++)mixed+=weight[k];
  if(2*(sumCubes-newCost-2*blocksize*newClosed-requiredScore)<mixed)return false;
  for(int w=0;w<=i+1&&need;w++){
   int choose=std::min(need,hist[w]);need-=choose;cost+=choose*w;
  }
  if(need||cost>2*(edgeTriangleBudget-newClosed))return false;
 }
 return true;
}
// Condition once more on the known constant-vector channel of the residual.
// All row sums of the unknown sign block are already determined by residual degrees.
bool residual_constant_bound(int start,int n,const int* rem,Gap (&w)[26][26],
                             i64 prefactor,i128 offdiagonal){
 int r=blocksize-start,k=r-1;
 if(k<1)return true;
 Gap sum[26];i64 sumlo=0,sumhi=0,trlo=0,trhi=0;int dmax=0,edges=0;
 i128 diag2lo=0;
 for(int j=start;j<blocksize;j++){
  int deg=j<n?rem[j]:0;dmax=std::max(dmax,deg);edges+=deg;
  i64 lo=(16+r-2*deg)*SC,hi=lo;
  for(int t=start;t<blocksize;t++){
   Gap a=w[std::min(j,t)][std::max(j,t)];lo-=a.h;hi-=a.l;
  }
  sum[j]={lo,hi};sumlo+=lo;sumhi+=hi;
  i64 d0=17*SC-w[j][j].h,d1=17*SC-w[j][j].l;
  trlo+=d0;trhi+=d1;diag2lo+=(i128)d0*d0;
 }
 i64 glo=floordiv(sumlo,r),ghi=ceildiv(sumhi,r);
 if(ghi<=0)return false;
 i128 clo=0,chi=0;
 for(int j=start;j<blocksize;j++){
  i64 l=sum[j].l-ghi,h=sum[j].h-glo;
  i64 near=std::max({0LL,l,-h}),far=std::max(std::abs(l),std::abs(h));
  clo+=(i128)near*near;chi+=(i128)far*far;
 }
 clo/=r;chi=(chi+r-1)/r;
 i64 maxeig=16*SC+2*std::min((i64)dmax*SC,sqfloor((int64_t)(edges/2)*100000000LL)*10000+10000);
 i64 gtop=ghi-(i64)(clo/maxeig);
 if(gtop<=0)return false;
 i64 trperphi=trhi-glo,mu=ceildiv(trperphi,k);
 if(mu<=0)return false;
 i128 v=offdiagonal+diag2lo-(i128)ghi*ghi-2*chi-
        ((i128)trperphi*trperphi+k-1)/k;
 i64 sr=k>1&&v>0?sqfloor((i64)(v/(k*(k-1)))):0;
 if(sr>=mu)return false;
 i64 b=ceildiv((i128)prefactor*gtop,16*SC);
 for(int j=1;j<k;j++)b=ceildiv((i128)b*(mu-sr),16*SC);
 b=ceildiv((i128)b*(mu+(k-1)*sr),16*SC);
 return b>=target;
}
bool projection_step(int i,int n,const int* adj,const int* rem){
 // Prefix rows 0..i already decided. Fixed excess-order zero vertices are ordinary isolates.
 if(!triangle_completion_ok(i,n,adj,rem))return false;
 int j0=i+1,r=blocksize-j0;auto& old=projected[i];auto& dest=projected[i+1];
 Gap di={std::max(15*SC,17*SC-old[i][i].h),17*SC-old[i][i].l};
 if(di.h<di.l)return false;
 pref[i+1]=ceildiv((i128)pref[i]*di.h,16*SC);
 Gap z[26];
 for(int j=j0;j<blocksize;++j){
  int a=j<n&&((adj[i]>>j)&1)?-1:1;
  z[j]={a*SC-old[i][j].h,a*SC-old[i][j].l};
 }
 i64 tracehi=0; i128 vnum=0;
 i64 rowplus[26]={},cost[26][26];int counts[26]={};
 for(int j=j0;j<blocksize;++j)for(int k=j;k<blocksize;++k){
  Gap w=addterm(old[j][k],z[j],z[k],di);
  if(k==j)w.l=std::max(0LL,w.l);
  if(w.h<w.l)return false;
  dest[j][k]=w;
  if(k==j){tracehi+=17*SC-w.l;continue;}
  i64 plus=std::max({0LL,SC-w.h,w.l-SC});
  i64 minus=std::max({0LL,-SC-w.h,w.l+SC});
  i64 pp=plus*plus;
  rowplus[j]+=pp;rowplus[k]+=pp;
  if(j<n&&k<n&&rem[j]&&rem[k]){
   i64 delta=minus*minus-pp;
   cost[j][counts[j]++]=delta;cost[k][counts[k]++]=delta;
  }
 }
 for(int j=j0;j<blocksize;j++){
  i64 value=rowplus[j];int needed=j<n?rem[j]:0;
  if(needed>counts[j])return false;
  if(needed>0){
   if(needed<counts[j])std::nth_element(cost[j],cost[j]+needed,cost[j]+counts[j]);
   for(int k=0;k<needed;k++)value+=cost[j][k];
  }
  vnum+=value;
 }
 if(!r)return pref[i+1]>=target;
 i64 mu=ceildiv(tracehi,r);
 i64 sr=r==1?0:sqfloor((i64)(vnum/(r*(r-1))));
 if(mu<=sr)return false;
 i64 b=pref[i+1];for(int h=1;h<r;h++)b=ceildiv((i128)b*(mu-sr),16*SC);
 b=ceildiv((i128)b*(mu+(r-1)*sr),16*SC);
 return b>=target&&residual_constant_bound(j0,n,rem,dest,pref[i+1],vnum);
}
