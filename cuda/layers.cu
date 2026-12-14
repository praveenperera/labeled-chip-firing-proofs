#include "storage.cuh"
// reflection reverses label order and complements every occupied nibble
__device__ __forceinline__ Key flip(Key a){
    Key t=__brevll(a)>>(4*(16-N));
    t=((t&0x5555555555555555ULL)<<1)|((t>>1)&0x5555555555555555ULL);
    t=((t&0x3333333333333333ULL)<<2)|((t>>2)&0x3333333333333333ULL);
    return (N-1)*ALL-t;
}
__global__ void start(Key *front,Stats* stats){
    front[0]=(N/2)*ALL;
    stats->count=1;stats->total=1;
}
__global__ void expand(const Key *front,U n,Key *tab,U mask,Stats* stats){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx>=n)return;
    Key a=front[idx],b=flip(a);
    U degree=0;
    #pragma unroll 1
    for(int j=1;j<N;j++){
        U x=U(a>>(4*j))&15;
        Key v=a^(x*ONES);
        constexpr Key lo=0x7777777777777777ULL;
        // high bit set for each equal earlier label, without cross-field carries
        Key hits=~(((v&lo)+lo)|v|lo)&((1ULL<<(4*j))-1);
        if(hits && (x==0||x>=N-1))atomicOr(&stats->error,2u);
        while(hits){
            int i=(__ffsll(hits)-1)>>2;
            hits&=hits-1;
            Key c=a-(1ULL<<(4*i))+(1ULL<<(4*j));
            Key d=b-(1ULL<<(4*(N-1-j)))+(1ULL<<(4*(N-1-i)));
            put(tab,mask,min(c,d),stats);
            ++degree;
        }
    }
    if(!degree)atomicOr(&stats->error,4u);
    U active=__activemask();
    U weighted=degree*(a==b?1:2);
    // a full warp can reduce normally, partial warps contribute independently
    if(active==0xffffffffu) {
        U total=__reduce_add_sync(active,weighted);
        if((idx&31)==0) atomicAdd(&stats->edges,(Key)total);
    }else atomicAdd(&stats->edges,(Key)weighted);
}
#ifdef CHECKPOINTS
#define REDUCE
__device__ __forceinline__ bool dominated(Key a,const Key* tab,U mask){
    for(int j=0;j<N-1;j++){
        U x=(a>>(4*j))&15,y=(a>>(4*j+4))&15;
        if(x>=y)continue;
        Key t=a^(Key((x^y)*17)<<(4*j));
        t=min(t,flip(t));
        U p=hashkey(t)&mask;
        for(int r=0;r<1024;r++,p=(p+1)&mask){
            Key z=tab[p];if(!z)break;
            if(z==t)return true;
        }
    }
    return false;
}
#endif
#include "gather.cuh"
__global__ void finish(const Key* front,Line* lines,Stats* stats){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=stats->count)return;
    Key a=front[i];
    for(int side=0;side<2;side++){
        if(side){if(a==flip(a))return;a=flip(a);}
        U seen=0,inv=0;
        Line line;
        for(int j=0;j<N;j++){
            U x=U(a>>(4*j))&15;
            if(x>=N||((seen>>x)&1)){atomicOr(&stats->error,32u);return;}
            inv+=__popc(seen>>(x+1));seen|=1u<<x;
            line.s[4+x]="123456789abcdef"[j];
        }
        atomicAdd(&stats->hist[inv],1ULL);
        U slot=atomicAdd(&stats->outputs,1u);
        if(slot>=MAXOUT){atomicOr(&stats->error,64u);return;}
        line.s[0]='0'+inv/100;line.s[1]='0'+(inv/10)%10;line.s[2]='0'+inv%10;
        line.s[3]='\t';line.s[N+4]='\n';lines[slot]=line;
    }
}

extern "C" int run_gpu(){
    auto begin=std::chrono::steady_clock::now();
    auto secs=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();};
    Key *tab,*front;
    Stats *st,s{};
    Line *lines;
    cudaDeviceProp prop;
    CUDA(cudaGetDeviceProperties(&prop,0));
    fprintf(stderr,"device %s\n",prop.name);
    CUDA(cudaMalloc(&tab,sizeof(Key)*LIMIT));
    CUDA(cudaMalloc(&front,sizeof(Key)*CAP));
    CUDA(cudaMalloc(&st,sizeof(Stats)));
    CUDA(cudaMalloc(&lines,sizeof(Line)*MAXOUT));
    CUDA(cudaMemset(st,0,sizeof(Stats)));
    start<<<1,1>>>(front,st);
    CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
    puts("layer,orbits,fixed,total_states,total_edges,seconds");
    puts("0,1,1,1,0,0");
#ifdef CHECKPOINTS
    constexpr bool prune=true;
#else
    constexpr bool prune=false;
#endif
    for(int k=1;k<=(N==13?91:140);k++){
        U size=1u<<20;
        while(size<LIMIT && size<(prune?32ULL:4ULL)*s.count)size*=2;
        CUDA(cudaMemset(tab,0,sizeof(Key)*size));
        CUDA(cudaMemset(st,0,2*sizeof(U)));
        expand<<<(s.count+127)/128,128>>>(front,s.count,tab,size-1,st);
        CUDA(cudaGetLastError());
        gather<<<size/256,256>>>(tab,size,front,st,prune);
        CUDA(cudaGetLastError());
        sum<<<1,1>>>(st);
        CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
        if(s.error){fprintf(stderr,"stopped layer=%d flags=%u\n",k,s.error);return 2;}
        printf("%d,%u,%u,%llu,%llu,%.5f\n",k,s.count,s.fixed,s.total,s.edges,secs());fflush(stdout);
#ifdef CHECKPOINTS
        if(k>=70 && k%2==0){
            char path[128];snprintf(path,sizeof(path),"seed15-%d.bin",k);
            FILE* f=fopen(path,"wb");
            Key* buf=new Key[s.count];
            CUDA(cudaMemcpy(buf,front,s.count*sizeof(Key),cudaMemcpyDeviceToHost));
            if(!f||fwrite(buf,sizeof(Key),s.count,f)!=s.count||fclose(f))return 5;
            delete[] buf;
        }
        if(k==118)return 0;
#endif
    }
    finish<<<(s.count+127)/128,128>>>(front,lines,st);
    CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
    if(s.error){fprintf(stderr,"terminal flags=%u\n",s.error);return 2;}
    Line* output=new Line[s.outputs];
    CUDA(cudaMemcpy(output,lines,sizeof(Line)*s.outputs,cudaMemcpyDeviceToHost));
    FILE* f=fopen(N==13?"cuda13-permutations.tsv":"cuda15-permutations.tsv","wb");
    if(!f||fwrite(output,sizeof(Line),s.outputs,f)!=s.outputs||fclose(f))return 3;
    fprintf(stderr,"states=%llu edges=%llu terminals=%u seconds=%.5f\n",s.total,s.edges,s.outputs,secs());
    for(int i=0;i<=105;i++)if(s.hist[i])fprintf(stderr,"inv=%d count=%llu\n",i,s.hist[i]);
    return 0;
}
