// Reconstruct a finite potential from scratch. C++17 with OpenMP, arithmetic floor via explicit function.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>
using namespace std;
using I=long long;
constexpr int S=1<<24;
int d,ht[32768],rk[32768],base_[16];
vector<int> words[16];
struct Row { int to[4]; };
struct State {int x,y,start,count,reward;};
vector<State> states;
vector<Row> rows;
int indexof(int x,int y){
 assert(ht[x]==ht[y]);int a=rk[x],b=rk[y];if(a>b)swap(a,b);
 return base_[ht[x]]+b*(b+1)/2+a;
}
using Pairing=array<int,34>;
void join(Pairing &p,int i,int j){if(i>=0&&j>=0){p[i]=j;p[j]=i;}}
void decode(int x,int side,Pairing &p,vector<int> &st){
 for(int i=0;i<d;i++){
 int a=side?2*d-i:i+1;
 if(x>>i&1)st.push_back(a);
 else if(!st.empty()){join(p,a,st.back());st.pop_back();}
 }}
// Old tips d and d+1. Fresh tips 2d+2,2d+3. Outer ports 0,2d+1.
int moveports(Pairing p,int u){
 int a=u&1,b=u>>1;
 int l=a?2*d+2:p[d],r=b?2*d+3:p[d+1];
 if(!a&&l>=0)p[l]=p[d]=-1;
 if(!b&&r>=0)p[r]=p[d+1]=-1;
 if(b||l!=d+1)join(p,l,r);
 auto at=[&](int i){
 if(i==2*d+2)return d;
 if(i==2*d+3)return d+1;
 return i<=d?i+1-2*a:i-1+2*b;};
 int x=0,y=0;
 for(int i=0;i<=2*d+3;i++)if(p[i]>i){
 int j=at(i),k=at(p[i]);if(j>k)swap(j,k);
 if(j<1||k>2*d)continue;
 if(j<=d)x|=1<<(j-1);
 if(k>d)y|=1<<(2*d-k);
 }
 return indexof(x,y);
}
void init(){
 for(int x=0;x<(1<<d);x++){
 int h=0;for(int j=0;j<d;j++)h=max(0,h+((x>>j&1)?1:-1));
 ht[x]=h;rk[x]=words[h].size();words[h].push_back(x);}
 int total=0;
 for(int h=0;h<=d;h++){
 base_[h]=states.size();
 for(int y:words[h])for(int x:words[h]){if(x>y)break;
 int blanks=2*d+2*h-2*(__builtin_popcount(x)+__builtin_popcount(y));
 int k=blanks?4:2;
 states.push_back({x,y,total,k,0});total+=k;}}
 rows.resize(total);
 #pragma omp parallel for
 for(int i=0;i<(int)states.size();i++){
 auto &s=states[i];Pairing p;p.fill(-1);vector<int> l,r;
 decode(s.x,0,p,l);decode(s.y,1,p,r);
 for(int j=0;j<(int)l.size();j++)join(p,l[j],r[j]);
 s.reward=(p[d]==d+1)*S;
 int f=1,g=2*d;while(f<=2*d&&p[f]>=0)f++;while(g&&p[g]>=0)g--;
 assert((s.count==2)==(g==0));
 for(int e=0;e<s.count;e++){
 auto q=p;if(!g){if(e)join(q,0,2*d+1);}
 else {if(e&1)join(q,0,f);if(e&2)join(q,g,2*d+1);}
 for(int u=0;u<4;u++)rows[s.start+e].to[u]=moveports(q,u);
 }}
 printf("d=%d states=%zu rows=%zu\n",d,states.size(),rows.size());
}
I floorq(I x,I q){return x/q-(x%q<0);}
void solve(bool upper,int steps){
 int n=states.size();vector<int> v(n),a(n);
 for(int j=0;j<=steps;j++){
 I best=upper?-(1LL<<50):1LL<<50,num=0,ext=0;
 #pragma omp parallel
 {
 I my=upper?-(1LL<<50):1LL<<50,c=0,m=0;
 #pragma omp for schedule(static)
 for(int i=0;i<n;i++){
 auto &s=states[i];I val=upper?-(1LL<<50):1LL<<50;
 for(int t=s.start;t<s.start+s.count;t++){
 auto z=rows[t].to;I b=I(s.reward)+v[z[0]]+v[z[1]]+v[z[2]]+v[z[3]];
 val=upper?max(val,b):min(val,b);
 if(j==steps){I h=b-4LL*v[i];int mult=1+(s.x!=s.y);m+=mult;
 if(upper?h>my:h<my){my=h;c=0;}if(h==my)c+=mult;}
 }
 a[i]=floorq(val,4);
 }
 #pragma omp critical
 {if(upper?my>best:my<best){best=my;num=0;}if(my==best)num+=c;ext+=m;}
 }
 if(j==steps){
 printf("%s %d extremum %lld attained %lld extensions %lld divisor %d elapsed %.3f\n",upper?"hi":"lo",j,best,num,ext,2*S,omp_get_wtime());break;}
 int w=(d!=7&&j>50&&j%40==0&&j+40<steps)?80:1;I offset=a[0];
 #pragma omp parallel for
 for(int i=0;i<n;i++){
 I b=a[i]-offset;if(j%5==4)b=floorq(b+v[i],2);else b=v[i]+w*(b-v[i]);
 assert(abs(b)<(1LL<<30));v[i]=b;}
 if(j%100==99)printf("%s %d %.3f\n",upper?"hi":"lo",j+1,omp_get_wtime());
 }
 char name[64];snprintf(name,sizeof name,"depth%d-%s.bin",d,upper?"hi":"lo");
 FILE *file=fopen(name,"wb");assert(file);size_t count=fwrite(v.data(),4,n,file);assert(count==v.size());fclose(file);
}
int main(int argc,char **argv){
 setbuf(stdout,nullptr);assert(argc==4);d=atoi(argv[1]);assert(d>=1&&d<=14);
 printf("start %.3f\n",omp_get_wtime());init();solve(false,atoi(argv[2]));solve(true,atoi(argv[3]));
}
