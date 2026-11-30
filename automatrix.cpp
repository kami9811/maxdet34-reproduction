#include "nauty.h"
#include <iostream>
#include <vector>
#include <numeric>
using namespace std;
void gen(int count,int *a,int *orb,int no,int s,int n){
 cout<<"G";for(int i=0;i<136;i++)cout<<" "<<a[i];cout<<"\n";
}
int main(){
 constexpr int n=34,N=6*n,M=SETWORDSNEEDED(N);vector<graph>g(N*M);
 for(int i=0;i<n;i++)for(int s=0;s<2;s++){ADDONEEDGE(g.data(),i+s*n,4*n+i,M);ADDONEEDGE(g.data(),2*n+i+s*n,5*n+i,M);}
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){int z;cin>>z;if(z!=1&&z!=-1)return 3;
   for(int s=0;s<2;s++)ADDONEEDGE(g.data(),s*n+i,2*n+((s^(z<0))*n)+j,M);}
 int lab[N],pt[N],orb[N];iota(lab,lab+N,0);fill(pt,pt+N,1);
 for(int k:{2*n,4*n,5*n,6*n})pt[k-1]=0;
 static DEFAULTOPTIONS_GRAPH(op);op.defaultptn=FALSE;op.userautomproc=gen;statsblk st;
 densenauty(g.data(),lab,pt,orb,&op,&st,M,N,nullptr);cerr<<st.grpsize1<<" e"<<st.grpsize2<<" generators "<<st.numgenerators<<"\n";
}
