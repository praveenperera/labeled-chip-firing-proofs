#include "storage.cuh"
constexpr U SIZE=1u<<22;
__device__ constexpr U binom(int n,int k){
    U a=1;
    for(int j=1;j<=k;j++)a=a*(n-j+1)/j;
    return a;
}
__device__ constexpr U power3(int n){U a=1;for(int i=0;i<n;i++)a*=3;return a;}
template<int K> __device__ constexpr U denom(){
    U a=1;
    for(int s=0;s<=K;s++){
        U b=binom(K,s)*binom(K+s,K)*power3(K-s);
        U x=a,y=b;while(y){U t=x%y;x=y;y=t;}
        a*=b/x;
    }
    return a;
}
__device__ U select_bits(U available,int k,U rank){
    U chosen=0;
    while(k){
        int n=__popc(available);
        U low=available&-available;
        available^=low;
        U size=binom(n-1,k-1);
        if(rank<size){chosen|=low;k--;}else rank-=size;
    }
    return chosen;
}
__device__ U take(U& group){U v=__ffs(group);group&=group-1;return v;}
__device__ U bit(U label){return 1u<<(label-1);}
struct Entry{Key key,mass;};
struct Info{U cells[2][4];Key total,standard,mode,minStd,maxOther;U count,other,bad;};
template<int K> __global__ void sample_space(Entry*tab,Info*stats){
    __shared__ U x[K],y[K],z;
    if(!threadIdx.x){
        U free=(1u<<(3*K))-1;
        U a=select_bits(free,K,blockIdx.x/binom(2*K,K));free^=a;
        U b=select_bits(free,K,blockIdx.x%binom(2*K,K));z=free^b;
        for(int i=0;i<K;i++){x[i]=take(a);y[i]=take(b);}
    }
    __syncthreads();
    U orientations=2;
    for(int i=0;i<K;i++){
        if(x[i]>y[i])return;
        if(i&&y[i-1]<x[i])orientations*=2;
    }
    for(int s=0;s<=K;s++){
        U triples=power3(K-s),choices=binom(K+s,K);
        U width=binom(K,s)*choices*triples;
        for(U at=threadIdx.x;at<width;at+=blockDim.x){
            U code=at%triples;
            U early=select_bits((1u<<K)-1,s,at/(triples*choices));
            U center=z;
            for(int i=0;i<K;i++)if(early&(1u<<i))center|=bit(min(x[i],y[i]));
            U third=select_bits(center,K,(at/triples)%choices);
            center^=third;
            U one[K],two[K],three[K];
            for(int i=0;i<K;i++){
                U a=x[i],b=y[i],c=take(third);
                if(early&(1u<<i)){one[i]=c;two[i]=max(a,b);}
                else{
                    U omit=code%3;code/=3;
                    one[i]=omit==0?a:omit==1?b:c;
                    U lo=omit==0?b:a,hi=omit==2?b:c;
                    center|=bit(min(lo,hi));
                    two[i]=max(lo,hi);
                }
            }
            U fifth=0,sixth=0;
            for(int i=0;i<K;i++){
                U d=take(center),v=max(d,one[i]);
                fifth|=bit(min(d,one[i]));
                three[i]=max(v,two[i]);
                two[i]=min(v,two[i]);
            }
            for(int i=0;i<K;i++){
                U e=take(fifth);
                sixth|=bit(min(e,two[i]));
                two[i]=max(two[i],e);
            }
            Key key=0;
            if constexpr(K<=5){
                for(int i=0;i<K;i++)key=(key<<12)|(take(sixth)<<8)|(two[i]<<4)|three[i];
            }else{
                key=sixth;
                for(int i=0;i<K;i++)key=(key<<5)|two[i];
            }
            if constexpr(K==3){
                if(key==0x145237689ULL)atomicAdd(&stats->cells[0][s],orientations);
                if(key==0x147258369ULL)atomicAdd(&stats->cells[1][s],orientations);
            }
            U p=hashkey(key)&(SIZE-1);
            bool done=false;
            for(int j=0;j<1024;j++,p=(p+1)&(SIZE-1)){
                Key old=atomicCAS(&tab[p].key,0ULL,key);
                if(!old||old==key){atomicAdd(&tab[p].mass,Key(denom<K>()/width)*orientations);done=true;break;}
            }
            if(!done)atomicOr(&stats->bad,1u);
        }
    }
}
template<int K> __device__ bool is_standard(Key key){
    if constexpr(K<=5){
        for(int i=1;i<K;i++,key>>=12)if(((key>>4)&15)<((key>>16)&15))return false;
    }else{
        for(int i=1;i<K;i++,key>>=5)if((key&31)<((key>>5)&31))return false;
    }
    return true;
}
template<int K> __global__ void totals(const Entry*tab,Info*st){
    Entry e=tab[blockIdx.x*blockDim.x+threadIdx.x];if(!e.key)return;
    atomicAdd(&st->total,e.mass);atomicAdd(&st->count,1u);
    atomicMax(&st->mode,e.mass);
    if(is_standard<K>(e.key)){
        atomicAdd(&st->standard,e.mass);atomicMin(&st->minStd,e.mass);
    }else{
        atomicAdd(&st->other,1u);atomicMax(&st->maxOther,e.mass);
    }
}
template<int K> __global__ void output(const Entry*tab,Info*st){
    Entry e=tab[blockIdx.x*blockDim.x+threadIdx.x];
    if(!blockIdx.x&&!threadIdx.x){
        constexpr Key full=Key(binom(3*K,K))*binom(2*K,K)*(K+1)*denom<K>();
        printf("k=%d total=%llu sample_mass=%llu standard=%llu configurations=%u nonstandard=%u errors=%u\n",K,st->total,full,st->standard,st->count,st->other,st->bad);
        if constexpr(K==3)for(int s=0;s<=3;s++)printf("s=%d non=%u std=%u\n",s,st->cells[0][s],st->cells[1][s]);
        if(st->total!=full)atomicOr(&st->bad,2u);
    }
    if(!e.key)return;
    bool sym=is_standard<K>(e.key);
    if(e.mass==st->mode||(sym&&e.mass==st->minStd)||(!sym&&e.mass==st->maxOther)){
        printf("k=%d table=%llx mass=%llu standard=%u mode=%u\n",K,e.key,e.mass,U(sym),U(e.mass==st->mode));
        if constexpr(K==6){
            U first=e.key>>30,last=((1u<<18)-1)^first;
            for(int i=0;i<6;i++)last^=bit((e.key>>(5*i))&31);
            for(int i=0;i<6;i++)printf("table=%llx row=%d entries=%u,%u,%u\n",e.key,i+1,take(first),U(e.key>>(5*(5-i)))&31,take(last));
        }
    }
}
template<int K> static int run_star(Entry*tab,Info*st){
    CUDA(cudaMemset(tab,0,SIZE*sizeof(Entry)));CUDA(cudaMemset(st,0,sizeof(Info)));
    CUDA(cudaMemset(&st->minStd,255,sizeof(Key)));
    sample_space<K><<<binom(3*K,K)*binom(2*K,K),256>>>(tab,st);
    totals<K><<<SIZE/256,256>>>(tab,st);
    output<K><<<SIZE/256,256>>>(tab,st);
    U bad;CUDA(cudaMemcpy(&bad,&st->bad,sizeof(U),cudaMemcpyDeviceToHost));return bad?2:0;
}
extern "C" int run_gpu(){
    Entry*tab;Info*st;
    CUDA(cudaMalloc(&tab,SIZE*sizeof(Entry)));CUDA(cudaMalloc(&st,sizeof(Info)));
    if(getenv("SIX")){if(run_star<3>(tab,st))return 2;return run_star<6>(tab,st);}
    if(run_star<3>(tab,st)||run_star<4>(tab,st))return 3;
    if(getenv("FIVE"))return run_star<5>(tab,st);
    return 0;
}
