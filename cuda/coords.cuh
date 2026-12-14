#define CHIPS 17
#include "storage.cuh"

// store all labels except 9 in order, 0 means the left endpoint for small
// labels and the right endpoint for large ones, by HMP Lemma 12
__device__ __forceinline__ Key flip(Key a){
    Key t=__brevll(a);
    t=((t&0x5555555555555555ULL)<<1)|((t>>1)&0x5555555555555555ULL);
    t=((t&0x3333333333333333ULL)<<2)|((t>>2)&0x3333333333333333ULL);
    constexpr Key hi=0x8888888888888888ULL;
    return (hi-(t&~hi))^(t&hi)^hi;
}
__device__ __forceinline__ U coord(Key a,int j){
    U x=(a>>(4*j))&15;
    return x||j<8?x:16;
}
__device__ __forceinline__ U center(Key a){
    U t=136;
    #pragma unroll
    for(int i=0;i<16;i++)t-=coord(a,i);
    return t;
}
__device__ __forceinline__ U get(Key a,U mid,int j){
    return j==8?mid:coord(a,j-(j>8));
}
