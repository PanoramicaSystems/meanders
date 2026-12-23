// Independent exhaustive check using union-find, no state merging during a word.
// Build with g++ -O3 -std=c++17. 64-bit counters use k<=12.
#include <array>
#include <string>
#include <cassert>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <unordered_map>
using namespace std;
using U=unsigned long long;
struct DSU{
 int p[96];
 int root(int i){while(p[i]!=i)i=p[i];return i;}
 int connect(int i,int j){
   int a=root(i),b=root(j);p[a]=b;return a==b;
 }
};
struct Stats{U n=0,s=0,q=0;};
int main(int argc,char **argv){
 const int k=argc==2?atoi(argv[1]):12;
 assert(k>=1&&k<=12);
 // Old stubs 0..2k-1, physical vertices 2k..3k-1, new stubs 3k onward.
 unordered_map<string,Stats> hist;
 for(unsigned w=0;w<(1u<<(2*k));w++){
   DSU D;for(int i=0;i<7*k;i++)D.p[i]=i;
   int stack[2][26],len[2]={k,k},cycles=0;
   for(int d=0;d<2;d++)for(int i=0;i<k;i++)stack[d][i]=d*k+i;
   for(int j=0;j<k;j++)for(int d=0;d<2;d++){
     if((w>>(2*j+d))&1)stack[d][len[d]++]=2*k+j;
     else cycles+=D.connect(2*k+j,stack[d][--len[d]]);
   }
   int last=3*k;
   for(int d=0;d<2;d++)for(int i=0;i<len[d];i++)D.connect(last++,stack[d][i]);
   // Canonical components in fixed label order. Binary strings retain length.
   char seen[96]={};char label=0; string code;code.reserve(96);
   code.push_back(char(len[0]));
   auto visit=[&](int i){
     int a=D.root(i);if(!seen[a])seen[a]=++label;code.push_back(seen[a]);
   };
   for(int i=0;i<2*k;i++)visit(i);
   for(int i=3*k;i<last;i++)visit(i);
   auto &s=hist[code]; s.n++;s.s+=cycles;s.q+=cycles*cycles;
 }
 U total=0;
 for(auto kv:hist){auto s=kv.second;total+=(__uint128_t(s.q*s.n-s.s*s.s)*1000000)/s.n;}
 printf("k=%d signatures=%zu lower_numerator=%llu denominator=%llu\n",k,hist.size(),total,1000000ULL*k*(1ULL<<(2*k)));
}
