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
#include "gather.cuh"

struct Input {char s[20];};
__global__ void inject(const Input* input,U len,Key*tab,U mask,Stats*st){
    U i=blockDim.x*blockIdx.x+threadIdx.x;
    if(i>=len*136)return;
    int rank=i%136,u=0;
    while(rank>=16-u){rank-=16-u;++u;}
    int v=rank+u+1;
    Key k=0;U seen=0;
    for(int x=1;x<=15;x++){
        int c=input[i/136].s[3+x];
        int l=c>='a'?c-'a'+9:c-'1';
        if(l<0||l>=15||(seen&(1u<<l))){atomicOr(&st->error,128u);return;}
        seen|=1u<<l;
        if(l>=u)++l;
        if(l>=v)++l;
        if(l!=8)k|=Key(x)<<(4*(l-(l>8)));
    }
    if(u!=8)k|=8ULL<<(4*(u-(u>8)));
    if(v!=8)k|=8ULL<<(4*(v-(v>8)));
    put(tab,mask,min(k,flip(k)),st);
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
    Input* host=new Input[MAXOUT];
    FILE* file=fopen("cuda15-permutations.tsv","rb");
    if(!file)return 4;
    U len=fread(host,sizeof(Input),MAXOUT,file);
    if(!len||!feof(file)||ferror(file))return 5;
    fclose(file);
    Input* input;
    CUDA(cudaMalloc(&input,sizeof(Input)*len));
    CUDA(cudaMemcpy(input,host,sizeof(Input)*len,cudaMemcpyHostToDevice));
    U initial=1u<<23;
    CUDA(cudaMemset(tab,0,sizeof(Key)*initial));
    inject<<<(len*136+127)/128,128>>>(input,len,tab,initial-1,st);
    gather<<<initial/256,256>>>(tab,initial,front,st);
    sum<<<1,1>>>(st);
    CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
    if(s.error){fprintf(stderr,"seed flags=%u\n",s.error);return 2;}
    puts("layer,orbits,fixed,total_states,total_edges,seconds");
    printf("140,%u,%u,%llu,%llu,%.5f\n",s.count,s.fixed,s.total,s.edges,secs());
    for(int k=141;k<=204;k++){
        U size=1u<<20;
        while(size<LIMIT && size<4ULL*s.count)size*=2;
        CUDA(cudaMemset(tab,0,sizeof(Key)*size));
        CUDA(cudaMemset(st,0,2*sizeof(U)));
        expand<<<(s.count+127)/128,128>>>(front,s.count,tab,size-1,st);
        CUDA(cudaGetLastError());
        gather<<<size/256,256>>>(tab,size,front,st);
        CUDA(cudaGetLastError());
        sum<<<1,1>>>(st);
        CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
        if(s.error){fprintf(stderr,"stopped layer=%d flags=%u\n",k,s.error);return 2;}
        printf("%d,%u,%u,%llu,%llu,%.5f\n",k,s.count,s.fixed,s.total,s.edges,secs());fflush(stdout);
    }
    finish<<<(s.count+127)/128,128>>>(front,lines,st);
    CUDA(cudaMemcpy(&s,st,sizeof(s),cudaMemcpyDeviceToHost));
    if(s.error){fprintf(stderr,"terminal flags=%u\n",s.error);return 2;}
    Line* output=new Line[s.outputs];
    CUDA(cudaMemcpy(output,lines,sizeof(Line)*s.outputs,cudaMemcpyDeviceToHost));
    FILE* f=fopen("cuda17-permutations.tsv","wb");
    if(!f||fwrite(output,sizeof(Line),s.outputs,f)!=s.outputs||fclose(f))return 3;
    fprintf(stderr,"states=%llu edges=%llu terminals=%u seconds=%.5f\n",s.total,s.edges,s.outputs,secs());
    for(int i=0;i<=136;i++)if(s.hist[i])fprintf(stderr,"inv=%d count=%llu\n",i,s.hist[i]);
    return 0;
}
