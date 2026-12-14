#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <chrono>
using Key = unsigned long long;
using U = unsigned;
#ifndef CHIPS
#define CHIPS 15
#endif
constexpr int N=CHIPS;
constexpr Key ONES=0x1111111111111111ULL;
constexpr Key ALL=ONES>>(4*(16-(N>16?16:N)));
#ifndef FRONT_CAP
#define FRONT_CAP 1500000000
#endif
constexpr U CAP=FRONT_CAP;
constexpr U LIMIT=1u<<31;
constexpr U MAXOUT=100000;
struct Stats {
    U count, fixed, error, outputs;
    Key total, edges, hist[137];
};
struct Line {char s[N+5];};
#define CUDA(x) do{auto err=(x);if(err!=cudaSuccess){fprintf(stderr,"%s: %s\n",#x,cudaGetErrorString(err));return 1;}}while(0)

__device__ __forceinline__ U hashkey(Key a){
    a^=a>>30; a*=0xbf58476d1ce4e5b9ULL;
    a^=a>>27; a*=0x94d049bb133111ebULL;
    return U(a^(a>>31));
}
__device__ __forceinline__ void put(Key* tab,U mask,Key k, Stats* stats){
    U p=hashkey(k)&mask;
    for(int r=0;r<1024;r++,p=(p+1)&mask){
        Key old=atomicCAS(tab+p,0ULL,k);
        if(!old||old==k)return;
    }
    atomicOr(&stats->error,1u);
}
