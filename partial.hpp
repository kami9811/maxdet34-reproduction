// Rigorous Schur-prefix bound with integer outward intervals at scale 10^8.
// The full s-vertex sign block must exceed target/10^8 times 16^s.
#include <cstdint>
#include <cmath>
using i64=long long;using i128=__int128_t;
constexpr i64 SC=100000000;
struct Gap{i64 l,h;};
Gap projected[27][26][26]; i64 pref[27],target;int blocksize;
i64 ceildiv(i128 a,i64 b){return a>=0?(a+b-1)/b:a/b;}
i64 floordiv(i128 a,i64 b){return a>=0?a/b:-ceildiv(-a,b);}
i64 sqfloor(i64 x){i64 y=(i64)std::sqrt((double)x);while((i128)(y+1)*(y+1)<=x)++y;while((i128)y*y>x)--y;return y;}
Gap addterm(Gap orig,Gap a,Gap b,Gap denominator){
 i64 prod[4]={a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h};
 i64 lo=*std::min_element(prod,prod+4),hi=*std::max_element(prod,prod+4);
 return {std::max(-2*SC,orig.l+floordiv(lo,lo<0?denominator.l:denominator.h)),
         std::min(2*SC,orig.h+ceildiv(hi,hi>0?denominator.l:denominator.h))};
}
bool projection_step(int i,int n,const int* adj,const int* rem){
 // Prefix rows 0..i already decided. Fixed excess-order zero vertices are ordinary isolates.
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
 for(int j=j0;j<blocksize;++j)for(int k=j;k<blocksize;++k){
  Gap w=addterm(old[j][k],z[j],z[k],di);
  if(k==j)w.l=std::max(0LL,w.l);
  if(w.h<w.l)return false;
  dest[j][k]=w;
  if(k==j){tracehi+=17*SC-w.l;continue;}
  i64 plus=std::max({0LL,SC-w.h,w.l-SC});
  i64 minus=std::max({0LL,-SC-w.h,w.l+SC});
  // Only if both vertices need more edges can their final mutual sign be negative.
  i64 minres=(j<n&&k<n&&rem[j]>0&&rem[k]>0)?std::min(plus,minus):plus;
  vnum+=(i128)2*minres*minres;
 }
 if(!r)return pref[i+1]>=target;
 i64 mu=ceildiv(tracehi,r);
 i64 sr=r==1?0:sqfloor((i64)(vnum/(r*(r-1))));
 if(mu<=sr)return false;
 i64 b=pref[i+1];for(int h=1;h<r;h++)b=ceildiv((i128)b*(mu-sr),16*SC);
 b=ceildiv((i128)b*(mu+(r-1)*sr),16*SC);
 return b>=target;
}
