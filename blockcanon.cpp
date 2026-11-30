// Canonical signed complete graph using nauty on its sign double cover and coordinate pairs.
#include "nauty.h"
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <sstream>
#include <tuple>
#include <vector>
#include <unordered_map>
using namespace std;using Edge=tuple<int,int,int>;
string canon(int s,const vector<Edge>&E){
 int mag[35][35];for(int i=0;i<s;i++)for(int j=0;j<s;j++)mag[i][j]=1;
 int extra=0;for(auto [i,j,z]:E){mag[i][j]=mag[j][i]=z;extra+=(abs(z)>1);}
 int n=3*s+extra,m=SETWORDSNEEDED(n);vector<graph>g(n*m),cg(n*m);vector<int>color(n),lab(n),pt(n),orb(n),pos(n);int next=3*s;
 for(int i=0;i<s;i++){int u=2*s+i;color[u]=1;ADDONEEDGE(g.data(),i,u,m);ADDONEEDGE(g.data(),i+s,u,m);}
 for(int i=0;i<s;i++)for(int j=0;j<i;j++){
  int z=mag[i][j];int v=z>0?j:s+j,u=z>0?s+j:j;
  if(z){ADDONEEDGE(g.data(),i,v,m);ADDONEEDGE(g.data(),s+i,u,m);}
  if(abs(z)>1){int k=next++;color[k]=1+abs(z);ADDONEEDGE(g.data(),k,2*s+i,m);ADDONEEDGE(g.data(),k,2*s+j,m);}
 }
 iota(lab.begin(),lab.end(),0);stable_sort(lab.begin(),lab.end(),[&](int a,int b){return color[a]<color[b];});
 for(int i=0;i+1<n;i++)pt[i]=color[lab[i]]==color[lab[i+1]];
 static DEFAULTOPTIONS_GRAPH(opt);opt.getcanon=TRUE;opt.defaultptn=FALSE;statsblk stat;
 densenauty(g.data(),lab.data(),pt.data(),orb.data(),&opt,&stat,m,n,cg.data());
 for(int i=0;i<n;i++)pos[lab[i]]=i;
 string key;
 for(int i=0;i<s;i++)for(int j=0;j<i;j++){int a=lab[2*s+i]-2*s,b=lab[2*s+j]-2*s;const int flip=(pos[a]<pos[a+s])^(pos[b]<pos[b+s]);key.push_back(char(64+(flip?-1:1)*mag[a][b]));}
 return key;
}
int main(int argc,char**argv){
 int s=stoi(argv[1]);string x;unordered_map<string,int>best;
 while(getline(cin,x)){istringstream is(x);int k;is>>k;int i,j,z;vector<Edge>ed;while(is>>i>>j>>z)ed.push_back({i,j,z});string key=canon(s,ed);if(argc>2){cout<<key<<'\n';continue;}auto f=best.emplace(key,k);if(f.second)cout<<k<<'\n';}
}
