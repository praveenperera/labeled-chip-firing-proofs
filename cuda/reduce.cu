#ifndef OUTPUT
#define OUTPUT "reduced17-permutations.tsv"
#endif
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
__device__ __forceinline__ Key swap_adj(Key a,int j,U delta){
    if(j!=8)a^=Key(delta)<<(4*(j-(j>8)));
    if(j+1!=8)a^=Key(delta)<<(4*(j+1-(j+1>8)));
    return a;
}
__device__ __forceinline__ bool dominated(Key a,const Key* tab,U mask){
    U mid=center(a);
    U x=get(a,mid,0);
    #pragma unroll 1
    for(int j=0;j<16;j++){
        U y=get(a,mid,j+1);
        if(x<y && !(x==0&&j==7) && !(y==16&&j==8)){
            Key t=swap_adj(a,j,(x^y)&15);
            t=min(t,flip(t));
            U pos=hashkey(t)&mask;
            for(int r=0;r<1024;r++,pos=(pos+1)&mask){
                Key z=tab[pos];if(!z)break;
                if(z==t)return true;
            }
        }
        x=y;
    }
    return false;
}
#define REDUCE
#include "gather.cuh"

#include "inject.cuh"
#ifdef EARLY
#include "release.cuh"
#endif
__global__ void start(Key*front,Stats*stats){
    front[0]=8*ONES;
    stats->count=1;stats->total=1;
}
__global__ void close_down(const Key* front,U n,Key*tab,U mask,Stats*st){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx>=n)return;
    Key a=front[idx];
    put(tab,mask,a,st);
    U mid=center(a),x=get(a,mid,0);
    for(int j=0;j<16;j++){
        U y=get(a,mid,j+1);
        if(x>y){
            Key t=swap_adj(a,j,(x^y)&15);
            put(tab,mask,min(t,flip(t)),st);
        }
        x=y;
    }
}
__global__ void expand(const Key* front,U n,Key*tab,U mask,Stats*st){
    U idx=blockDim.x*blockIdx.x+threadIdx.x;
    if(idx>=n)return;
    Key a=front[idx];
    U mid=center(a);
    if(mid==0||mid>=16){atomicOr(&st->error,256u);return;}
    U degree=0;
    #pragma unroll 1
    for(int j=0;j<16;j++){
        U x=U(a>>(4*j))&15;
        if(!x)continue;
        Key v=a^(x*ONES);
        constexpr Key lo=0x7777777777777777ULL;
        Key hits=~(((v&lo)+lo)|v|lo)&((1ULL<<(4*j))-1);
        Key left=x^(x-1), right=x^((x+1)&15);
        if(x==mid){
            if((j<8&&x==15)||(j>=8&&x==1))atomicOr(&st->error,512u);
            Key c=a^((j<8?left:right)<<(4*j));
            put(tab,mask,min(c,flip(c)),st);
            ++degree;
        }
        while(hits){
            int i=(__ffsll(hits)-1)>>2;
            hits&=hits-1;
            if((i>=8&&x==1)||(j<8&&x==15))atomicOr(&st->error,512u);
            Key c=a^(left<<(4*i))^(right<<(4*j));
            put(tab,mask,min(c,flip(c)),st);
            ++degree;
        }
    }
    if(!degree)atomicOr(&st->error,4u);
    U active=__activemask();
    U weighted=degree*(a==flip(a)?1:2);
    if(active==0xffffffffu){
        U total=__reduce_add_sync(active,weighted);
        if((idx&31)==0)atomicAdd(&st->edges,(Key)total);
    }else atomicAdd(&st->edges,(Key)weighted);
}
__global__ void finish(const Key* front,Line* lines,Stats* stats){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=stats->count)return;
    Key a=front[i];
    for(int side=0;side<2;side++){
        if(side){if(a==flip(a))return;a=flip(a);}
        U seen=0,inv=0;
        Line line;
        for(int j=0;j<N;j++){
            U x=j==8?center(a):coord(a,j-(j>8));
            if(x>=N||((seen>>x)&1)){atomicOr(&stats->error,32u);return;}
            inv+=__popc(seen>>(x+1));seen|=1u<<x;
            line.s[4+x]="123456789abcdefgh"[j];
        }
        atomicAdd(&stats->hist[inv],1ULL);
        U slot=atomicAdd(&stats->outputs,1u);
        if(slot>=MAXOUT){atomicOr(&stats->error,64u);return;}
        line.s[0]='0'+inv/100;line.s[1]='0'+(inv/10)%10;line.s[2]='0'+inv%10;
        line.s[3]='\t';line.s[21]='\n';lines[slot]=line;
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
#ifdef EARLY
    if(!getenv("CUT"))return 9;
    int cut=atoi(getenv("CUT"));
    if(cut<70||cut>118||cut%2)return 10;
    int first=cut+1;
    U nprev;
    Line* prev=load_rows<Line>(getenv("PREVIOUS")?getenv("PREVIOUS"):"four17-permutations.tsv",&nprev);
    if(seed_layer(tab,front,st,cut))return 11;
#elif defined(FROM13)
    U n13,n15;
    Small* a13=load_rows<Small>("cuda13-permutations.tsv",&n13);
    Input* a15=load_rows<Input>("cuda15-permutations.tsv",&n15);
    U initial=1u<<24;
    CUDA(cudaMemset(tab,0,sizeof(Key)*initial));
    inject4<<<(n13*2380+127)/128,128>>>(a13,n13,tab,initial-1,st);
    gather<<<initial/256,256>>>(tab,initial,front,st,true);
    sum<<<1,1>>>(st);
    constexpr int first=92;
#else
    start<<<1,1>>>(front,st);
    constexpr int first=1;
#endif
    CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
    puts("layer,orbits,fixed,cumulative_retained,edges,seconds");
    if(s.error)return 7;
    for(int k=first;k<=204;k++){
        U size=1u<<20;
        while(size<LIMIT && size<40ULL*s.count)size*=2;
        CUDA(cudaMemset(tab,0,sizeof(Key)*size));
        CUDA(cudaMemset(st,0,2*sizeof(U)));
        expand<<<(s.count+127)/128,128>>>(front,s.count,tab,size-1,st);
#ifdef EARLY
        if(k==204)previous<<<(nprev+127)/128,128>>>(prev,nprev,tab,size-1,st);
#endif
#ifdef FROM13
        if(k==140)inject<<<(n15*136+127)/128,128>>>(a15,n15,tab,size-1,st);
#endif
        CUDA(cudaGetLastError());
        gather<<<size/256,256>>>(tab,size,front,st,true);
        CUDA(cudaGetLastError());
        sum<<<1,1>>>(st);
        CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
        if(s.error){fprintf(stderr,"stopped layer=%d flags=%u\n",k,s.error);return 2;}
        printf("%d,%u,%u,%llu,%llu,%.5f\n",k,s.count,s.fixed,s.total,s.edges,secs());fflush(stdout);
    }
    for(int k=0;k<=136;k++){
        U before=s.count;
        U size=1u<<20;
        CUDA(cudaMemset(tab,0,sizeof(Key)*size));
        CUDA(cudaMemset(st,0,2*sizeof(U)));
        close_down<<<(s.count+127)/128,128>>>(front,s.count,tab,size-1,st);
        gather<<<size/256,256>>>(tab,size,front,st);
        CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
        if(s.error||s.count<before||k==136)return 6;
        if(s.count==before)break;
    }
    finish<<<(s.count+127)/128,128>>>(front,lines,st);
    CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
    if(s.error){fprintf(stderr,"terminal flags=%u\n",s.error);return 2;}
    Line* output=new Line[s.outputs];
    CUDA(cudaMemcpy(output,lines,sizeof(Line)*s.outputs,cudaMemcpyDeviceToHost));
    FILE* f=fopen(OUTPUT,"wb");
    if(!f||fwrite(output,sizeof(Line),s.outputs,f)!=s.outputs||fclose(f))return 3;
    fprintf(stderr,"retained=%llu edges=%llu terminals=%u seconds=%.5f\n",s.total,s.edges,s.outputs,secs());
    for(int i=0;i<=136;i++)if(s.hist[i])fprintf(stderr,"inv=%d count=%llu\n",i,s.hist[i]);
    return 0;
}
