// Independent pure-combinatorial census. Every negative triple has three vertices.
// Removing a largest-incidence vertex cannot increase the negative triple density.
#include "nauty.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
constexpr int S=26;
using Mask=uint32_t;using A=array<Mask,S>;using Key=string;
int pop(Mask x){return __builtin_popcount(x);}
int comb(int n){return n*(n-1)*(n-2)/6;}
int ts[S]={0,0,0,0,0,0,0,0,0,1,29,52,74,94,113,131,146,159,167,171,169,158,139,109,64,4};
Key binarykey(const A&a,int n){
 Key s((n*(n-1)/2+7)/8,0);int ix=0;
 for(int j=1;j<n;j++)for(int i=0;i<j;i++,ix++)if(a[j]&(1U<<i))s[ix>>3]|=1<<(ix&7);return s;
}
A decode(const Key&k,int n){
 A a{};int ix=0;for(int j=1;j<n;j++)for(int i=0;i<j;i++,ix++)if(((unsigned char)k[ix>>3]>>(ix&7))&1){a[i]|=1U<<j;a[j]|=1U<<i;}
 return a;
}
Key canon(const A&a,int n,const int*inc){
 // Switching at all edges from a pivot makes the pivot an isolate. Minimize
 // its negative triangle count, then the sorted degrees in its switched graph.
 // Each pivot graph uses an ordinary uncolored nauty canonical form.
 int nt=n-1,m=1;int mi=*min_element(inc,inc+n);
 vector<int> piv;vector<int> top;
 Mask all=(1U<<n)-1;
 for(int w=0;w<n;w++)if(inc[w]==mi){
   vector<int>d;for(int i=0;i<n;i++)if(i!=w){
     int ds=pop((a[i]^a[w])&(all^(1U<<i)));if(a[w]&(1U<<i))ds=n-1-ds;d.push_back(ds);
   }
   sort(d.begin(),d.end());if(piv.empty()||top<d){piv={w};top=d;}else if(top==d)piv.push_back(w);
 }
 Key best;
 for(int vi=0;vi<(int)piv.size();vi++){
  int w=piv[vi];bool same=false;for(int h=0;h<vi;h++){
    int j=piv[h];Mask other=all^(1U<<j)^(1U<<w);
    Mask diff=(a[j]^a[w])&other;
    if(diff==0||diff==other){same=true;break;} // ordinary or switched twin transposition
  }
  if(same)continue;
  graph g[S]{},cg[S]{};int lab[S],ptn[S],orb[S],pos[S],j=0;
  for(int i=0;i<n;i++)if(i!=w)pos[i]=j++;
  for(int y=1;y<n;y++)if(y!=w)for(int x=0;x<y;x++)if(x!=w&&(((a[y]>>x)^(a[y]>>w)^(a[x]>>w))&1))ADDONEEDGE(g,pos[x],pos[y],m);
  static DEFAULTOPTIONS_GRAPH(op);op.getcanon=TRUE;statsblk st;densenauty(g,lab,ptn,orb,&op,&st,m,nt,cg);
  A out{};for(int y=1;y<nt;y++)for(int x=0;x<y;x++)if(ISELEMENT(cg+y,x)){out[y+1]|=1U<<(x+1);out[x+1]|=1U<<(y+1);}
  auto s=binarykey(out,n);if(best.empty()||s<best)best=s;
 }
 return best;
}
struct Add{
 A a;int inc[S]{},deg[S]{},now=0,e=0,n,cap,pmax;
 Mask all;vector<vector<int>> twins;unordered_set<Key>&out;
 long long& raw;
 Add(const Key&key,int nn,int c,unordered_set<Key>&z,long long &rs):a(decode(key,nn)),n(nn),cap(c),out(z),raw(rs){
  all=(1U<<n)-1;
  for(int i=0;i<n;i++){
    deg[i]=pop(a[i]);e+=deg[i];
    for(int j=0;j<i;j++)for(int k=0;k<j;k++)if((((a[i]>>j)^(a[j]>>k)^(a[k]>>i))&1)){now++;inc[i]++;inc[j]++;inc[k]++;}
    bool ok=false;for(auto&g:twins){
     int h=g[0];if(((a[i]^a[h])&(all^(1U<<i)^(1U<<h)))==0){g.push_back(i);ok=true;break;}
    }
    if(!ok)twins.push_back({i});
  }
  e/=2;pmax=n/2;
  while(pmax>0&&pmax*(n-pmax)>cap-now+e)pmax--;
 }
 void subset(int ix,int p,int cut,Mask mask){
  if(ix<(int)twins.size()){
   auto&g=twins[ix];subset(ix+1,p,cut,mask);
   for(int i:g){if(++p>pmax)break;cut+=deg[i]-2*pop(mask&a[i]);mask|=1U<<i;subset(ix+1,p,cut,mask);}
   return;
  }
  // At half weight a mask and its complement describe the same extension;
  // retain both, as within a twin group both can have the same chosen prefix.
  int N=e+p*(n-p)-2*cut;if(now+N>cap)return;
  int ni[S]{};for(int i=0;i<n;i++){
    int d=pop((a[i]^mask)&(all^(1U<<i)));if((mask>>i)&1)d=n-1-d;
    ni[i]=inc[i]+d;if(ni[i]>N)return;
  }
  ni[n]=N;raw++;A b=a;b[n]=mask;for(int i=0;i<n;i++)if(mask&(1U<<i))b[i]|=1U<<n;
  out.insert(canon(b,n+1,ni));
 }
};
int main(int argc,char**argv){
 assert(argc>3);int lo=atoi(argv[1]),hi=atoi(argv[2]);string dir=argv[3];
 if(argc>4){assert(argc==21);for(int n=9;n<=25;n++)assert(ts[n]==stoi(argv[n-5]));}
 unordered_set<Key> current{Key(1,0)}; // order two
 for(int k=3;k<=hi;k++){
  int cap=0;for(int s=max(lo,k);s<=hi;s++)cap=max(cap,ts[s]*comb(k)/comb(s));
  unordered_set<Key> next;long long raw=0;
  for(auto& key:current){Add v(key,k-1,cap,next,raw);v.subset(0,0,0,0);}
  cerr<<"k "<<k<<" max negative triples "<<cap<<" raw "<<raw<<" classes "<<next.size()<<"\n";
  if(k>=lo){
    ofstream f(dir+"/k"+to_string(k)+".bin",ios::binary);
    for(auto&key:next){
     A a=decode(key,k);int t=0;for(int i=0;i<k;i++)for(int j=0;j<i;j++)for(int h=0;h<j;h++)t+=((a[i]>>j)^(a[j]>>h)^(a[h]>>i))&1;
     if(t<=ts[k])f.write(key.data(),key.size());
    }
  }
  current.swap(next);
 }
}
