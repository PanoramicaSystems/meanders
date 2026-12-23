// Oriented exhaustive verifier. Never selects extensions or optimizes a table.
// Compile with g++ -O3 -std=c++17 -fopenmp. Do not define NDEBUG.
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <vector>
#include <array>
#include <limits>
using namespace std;
using I=long long;
int d,H[16384],R[16384],base[15];
vector<int> V[2];
struct Counters{
 I best[2]={1LL<<60,-(1LL<<60)}, count[2]={}, extensions=0;
 void add(int t,I x,I n){
   if(t?x>best[t]:x<best[t]){best[t]=x;count[t]=0;}
   if(x==best[t])count[t]+=n;
 }
};
int rankid(int a,int b){
 assert(H[a]==H[b]);
 int i=R[a],j=R[b]; if(i>j)swap(i,j);
 return base[H[a]]+j*(j+1)/2+i;
}
struct Walk{
 int mate[36],stack[36],top=0;
 // The visible labels from far to near on each bank are consecutive,
 // except when a new push appends a fresh tip. Use spare boundary labels
 // at the slit for these two new tips. The original tips are -2 and +2
 // relative to center. Blank endpoints have label -1.
 int project(int left,int right){
   int x=0,y=0;
   for(int i=0;i<d;i++){
     int l=left-d+1+i,r=right+d-1-i;
     if(mate[l]>l && mate[l]<right+d)x|=1<<i;
     if(mate[r]>=left-d+1 && mate[r]<r)y|=1<<i;
   }
   return rankid(x,y);
 }
 void leaf(Counters &c){
    int a=d,b=d+3;
    int id=project(a,b);
    int pay=(mate[a]==b)?(1<<24):0;
    I sum[2]={pay,pay};
    for(int da:{-1,1})for(int db:{-1,1}){
       int p=da==1?a+1:mate[a];
       int q=db==1?b-1:mate[b];
       int sp=(p<0?-1:mate[p]),sq=(q<0?-1:mate[q]);
       if(p>=0)mate[p]=q;
       if(q>=0)mate[q]=p;
       int nxt=project(a+da,b-db);
       for(int t=0;t<2;t++)sum[t]+=V[t][nxt];
       if(p>=0)mate[p]=sp;
       if(q>=0)mate[q]=sq;
    }
    for(int t=0;t<2;t++)c.add(t,sum[t]-4LL*V[t][id],1);
    c.extensions++;
 }
 void gen(int k,vector<pair<Walk,int>> *split,Counters &c){
    if(split&&k==8){split->emplace_back(*this,k);return;}
    if(k==2*d+2){assert(!top);leaf(c);return;}
    int a=k+(k>d?2:0);
    // A blank is allowed exactly at zero. Otherwise closing is forced on a down step.
    if(top){
      int p=stack[--top];mate[p]=a;mate[a]=p;
      gen(k+1,split,c);stack[top++]=p;
    }else{mate[a]=-1;gen(k+1,split,c);}
    if(top+1<=2*d+1-k){stack[top++]=a;gen(k+1,split,c);--top;}
 }
};
int main(int argc,char **argv){
 assert(argc==2); d=atoi(argv[1]);assert(d>=4&&d<=14);
 int n[15]={},total=0;
 // Terminal height is the maximum suffix sum (including the empty suffix).
 for(int x=0;x<(1<<d);x++){
   int h=0,s=0;for(int i=d-1;i>=0;i--){s+=2*((x>>i)&1)-1;h=max(h,s);}
   H[x]=h;R[x]=n[h]++;
 }
 for(int i=0;i<=d;i++){base[i]=total;total+=n[i]*(n[i]+1)/2;}
 for(int t=0;t<2;t++){
    char name[64];snprintf(name,sizeof name,"depth%d-%s.bin",d,t?"hi":"lo");
    FILE *f=fopen(name,"rb");assert(f);V[t].resize(total);
    for(int &v:V[t]){
      unsigned x=0;
      for(int i=0;i<4;i++){int b=fgetc(f);assert(b>=0);x|=unsigned(b)<<(8*i);}
      I a=x<(1u<<31)?I(x):I(x)-(1LL<<32);assert(abs(a)<(1LL<<30));v=a;
    }
    assert(fgetc(f)==EOF);fclose(f);
 }
 vector<pair<Walk,int>> work;Counters c; Walk root{};
 fill(root.mate,root.mate+36,-1);root.gen(0,&work,c);
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<(int)work.size();i++){
    Counters r;work[i].first.gen(work[i].second,nullptr,r);
    #pragma omp critical
    {c.extensions+=r.extensions;for(int j=0;j<2;j++)c.add(j,r.best[j],r.count[j]);}
 }
 I m=1;for(int i=1;i<=d+1;i++)m=m*(d+1+i)/i;
 assert(c.extensions==m);
 printf("%d %d %lld %lld %lld %lld %lld\n",d,total,c.extensions,c.best[0],c.best[1],c.count[0],c.count[1]);
}
