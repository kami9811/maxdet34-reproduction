// Exact determinant modulo 2^64 or 2^128. The Hadamard row bound makes the
// signed representative unique in the range used for each order.
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
using namespace std;
using U128=__uint128_t;using I128=__int128_t;
template<class U>U det2(int n,const string&bits){
 U a[26][26],result=1;bool neg=false;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  if(!i)a[i][j]=j?1:17;
  else if(!j)a[i][j]=U(-8);
  else if(i==j)a[i][j]=8;
  else{int p=max(i,j)*(max(i,j)-1)/2+min(i,j);a[i][j]=((unsigned char)bits[p>>3]>>(p&7))&1?U(-1):0;}
 }
 for(int i=0;i<n;i++){
  int p=i;while(true){
   for(p=i;p<n;p++)if(a[p][i]&1)break;
   if(p<n)break;
   bool nonzero=false;for(int j=i;j<n;j++){a[j][i]>>=1;nonzero|=a[j][i]!=0;}
   result<<=1;if(!nonzero||!result)return 0;
  }
  if(i!=p){for(int j=i;j<n;j++)swap(a[i][j],a[p][j]);neg=!neg;}
  U x=a[i][i],v=1;for(int j=1;j<8*(int)sizeof(U);j*=2)v*=2-x*v;
  assert(x*v==1);result*=x;
  for(int j=i+1;j<n;j++)if(a[j][i]){U h=a[j][i]*v;for(int k=i+1;k<n;k++)a[j][k]-=h*a[i][k];}
 }
 return neg?U(0)-result:result;
}
string decimal(U128 u){if(!u)return "0";string s;while(u){s=char('0'+u%10)+s;u/=10;}return s;}
int main(int argc,char**argv){
 int n=stoi(argv[1]);int bytes=(n*(n-1)/2+7)/8;ifstream f(argv[2],ios::binary);assert(f);
 ofstream out(argv[3]);string s(bytes,0);long long num=0,good=0;U128 threshold=U128(1024)<<(3*(n-1));
 while(f.read(s.data(),bytes)){
  num++;U128 u=n<=19?static_cast<U128>(static_cast<I128>(static_cast<int64_t>(det2<uint64_t>(n,s)))):det2<U128>(n,s);
  if((u>>100)||u*(50-n)<threshold)continue;
  good++;out<<"["<<decimal(u<<(n-1))<<",[";bool first=true;for(int j=1;j<n;j++)for(int i=0;i<j;i++){
   int p=j*(j-1)/2+i;if(((unsigned char)s[p>>3]>>(p&7))&1){if(!first)out<<",";first=false;out<<"["<<i<<","<<j<<",-1]";}
  }out<<"]]\n";
 }
 assert(f.eof()&&f.gcount()==0);cout<<n<<" under-triangle-budget "<<num<<" determinant-qualified "<<good<<"\n";
}
