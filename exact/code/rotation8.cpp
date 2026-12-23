// Independent check of the entire closed polynomial at 8 sites.
// Compile with c++ -std=c++17 -O3 rotation8.cpp -o rotation8
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <utility>
#include <vector>

namespace {
constexpr int N=8;
using Counts=std::array<std::int64_t,N+1>;
std::array<Counts,N+1> result{};
Counts current{};
std::array<int,4*N> mate{};
std::int64_t tested=0;
int next_slot(int d){return (d&~3)|((d+1)&3);}

void tally(){
    ++tested;
    // Accept only connected rotations of Euler characteristic two.
    unsigned int visited=1;
    unsigned int frontier=1;
    while(frontier){
        int v=__builtin_ctz(frontier);
        frontier&=frontier-1;
        unsigned int nb=0;
        for(int d=4*v;d<4*v+4;++d) nb|=1u<<(mate[d]/4);
        frontier|=nb&~visited;
        visited|=nb;
    }
    if(visited!=(1u<<N)-1) return;
    std::uint32_t unseen=~std::uint32_t{0};
    int faces=0;
    while(unseen){
        int a=__builtin_ctz(unseen),d=a;
        ++faces;
        do {
            unseen^=1u<<d;
            d=next_slot(mate[d]);
        } while(d!=a);
    }
    if(faces!=N+2) return;
    // The permutation crossing a blue edge then the vertex has two
    // directed tours for every unoriented blue circuit, loops included.
    unseen=0xAAAAAAAAu;
    int tours=0;
    while(unseen){
        int a=__builtin_ctz(unseen),d=a;
        ++tours;
        do {
            unseen^=1u<<d;
            d=mate[d]^2;
        } while(d!=a);
    }
    assert(tours%2==0);
    ++current[tours/2];
}

void blue(std::uint32_t remaining){
    if(!remaining){tally();return;}
    int a=__builtin_ctz(remaining);
    remaining&=remaining-1;
    for(auto choices=remaining;choices;choices&=choices-1){
        int b=__builtin_ctz(choices);
        mate[a]=b;
        mate[b]=a;
        blue(remaining^(1u<<b));
    }
}

void partitions(int n,int lo,std::vector<int>& lengths){
    if(n){
        for(int k=lo;k<=n;++k){
            lengths.push_back(k);
            partitions(n-k,k,lengths);
            lengths.pop_back();
        }
        return;
    }
    std::map<int,int> multiplicity;
    std::int64_t symmetry=1;
    int start=0;
    for(int k:lengths){
        if(start) symmetry*=2*k*(++multiplicity[k]);
        for(int j=0;j<k;++j){
            int a=4*(start+j), b=4*(start+(j+1)%k)+2;
            mate[a]=b;
            mate[b]=a;
        }
        start+=k;
    }
    current.fill(0);
    blue(0xAAAAAAAAu);
    for(int j=1;j<=N;++j){
        assert(current[j]%symmetry==0);
        result[lengths.size()][j]+=current[j]/symmetry;
    }
}
}

int main(){
    for(int k=1;k<=N;++k){
        std::vector<int> lengths{k};
        partitions(N-k,1,lengths);
    }
    std::cerr<<"rotation candidates "<<tested<<"\n";
    for(int i=1;i<=N;++i) for(int j=1;j<=N;++j)
        if(result[i][j]) std::cout<<i<<' '<<j<<' '<<result[i][j]<<'\n';
}
